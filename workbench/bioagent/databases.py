"""Public metadata lookups. Never read user files or analysis state."""
from datetime import datetime, timezone
from http.client import HTTPException
import json
import xml.etree.ElementTree as ET
from urllib.parse import urlsplit
import os
import re
import threading
import time
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import build_opener, HTTPRedirectHandler, Request

LIMIT = 10
MAX_BYTES = 4 * 1024 * 1024
NCBI = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
UNIPROT = 'https://rest.uniprot.org/uniprotkb/search'
FIELDS = ('accession,id,protein_name,gene_names,organism_name,organism_id,length,'
          'reviewed,cc_function,cc_subcellular_location')
ACCESSION = r'(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})'
SOURCES = {'gene': 'NCBI Gene', 'uniprot': 'UniProtKB', 'geo': 'NCBI GEO', 'sra': 'NCBI SRA', 'pubmed': 'PubMed'}
_ncbi_lock = threading.Lock()
_last_request = 0.0
_slots = threading.BoundedSemaphore(3)


class LookupFailure(Exception):
    """A public error without upstream URLs or request contents."""


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def fetch(url, params=None, *, raw_limit=None):
    request = Request(url + ('?' + urlencode(params) if params else ''), headers={
        'Accept': '*/*' if raw_limit else 'application/json', 'User-Agent': 'BioAgent/1.0 (local workbench)'})
    try:
        with build_opener(NoRedirect()).open(request, timeout=12) as response:
            limit = raw_limit or MAX_BYTES
            raw = response.read(limit + 1)
            if len(raw) > limit:
                raise LookupFailure('结果过大，请缩小查询范围或到官网获取文件。')
            if raw_limit:
                return raw, response.headers
            data = json.loads(raw)
            if not isinstance(data, dict) or data.get('error'):
                raise LookupFailure('数据库未能完成查询，请稍后重试。')
            return data, response.headers
    except HTTPError as exc:
        if exc.code == 429:
            raise LookupFailure('数据库请求过于频繁，请稍后再试。') from exc
        if exc.code == 400:
            raise LookupFailure('数据库无法识别该查询，请使用英文名称或编号。') from exc
        raise LookupFailure('数据库服务暂时不可用，请稍后重试。') from exc
    except (OSError, HTTPException) as exc:
        raise LookupFailure('连接数据库失败或超时，请检查网络后重试。') from exc


def ncbi(endpoint, db='gene', xml=False, **params):
    global _last_request
    # Space request starts across all local tabs, including the two-step Gene lookup.
    with _ncbi_lock:
        time.sleep(max(0, _last_request + 0.36 - time.monotonic()))
        _last_request = time.monotonic()
        params.update(db=db, retmode='xml' if xml else 'json', tool='bioagent_workbench')
        if os.environ.get('BIOAGENT_NCBI_EMAIL'):
            params['email'] = os.environ['BIOAGENT_NCBI_EMAIL']
        return fetch(NCBI + endpoint + '.fcgi', params, raw_limit=MAX_BYTES if xml else None)[0]


def gene(query, taxon):
    term, mode = '(' + query + ')', '关键词'
    if re.fullmatch(r'[0-9]+', query):
        term, mode = query + '[uid]', 'Gene ID'
    elif re.fullmatch(r'[a-zA-Z][a-zA-Z0-9_.-]*', query):
        term, mode = query + '[sym]', '基因符号'
    scope = f' AND txid{taxon}[Organism:exp]' if taxon else ''
    result = ncbi('esearch', term=term + scope, retmax=LIMIT)['esearchresult']
    if mode == '基因符号' and not int(result['count']):
        mode = '关键词'
        result = ncbi('esearch', term='(' + query + ')' + scope, retmax=LIMIT)['esearchresult']
    total = int(result['count'])
    if not total:
        return 0, [], mode
    ids = result['idlist'][:LIMIT]
    if not ids or any(not re.fullmatch(r'[0-9]+', uid) for uid in ids):
        raise LookupFailure('NCBI 未返回有效的 Gene ID，请稍后重试。')
    by_id = ncbi('esummary', id=','.join(ids))['result']
    rows = []
    for uid in ids:
        item = by_id[uid]
        if item.get('error') or item['uid'] != uid:
            raise LookupFailure('NCBI 未返回完整的基因条目，请稍后重试。')
        org = item.get('organism') or {}
        rows.append(dict(id=uid, symbol=item.get('name', ''), name=item.get('description', ''),
                         organism=org.get('scientificname', ''), taxon=org.get('taxid', ''),
                         chromosome=item.get('chromosome', ''), location=item.get('maplocation', ''),
                         aliases=item.get('otheraliases', ''), status=item.get('status', ''),
                         summary=item.get('summary', ''), url='https://www.ncbi.nlm.nih.gov/gene/' + uid))
    return total, rows, mode


def protein(entry):
    accession = entry['primaryAccession']
    if not re.fullmatch(ACCESSION, accession):
        raise LookupFailure('UniProt 返回了无法识别的条目。')
    desc = entry.get('proteinDescription', {})
    names = [desc.get('recommendedName', {})] + desc.get('submissionNames', []) + desc.get('alternativeNames', [])
    name = next((n['fullName']['value'] for n in names if n.get('fullName', {}).get('value')), '')
    genes = [g['geneName']['value'] for g in entry.get('genes', []) if g.get('geneName')]
    functions, locations = [], []
    for comment in entry.get('comments', []):
        if comment.get('commentType') == 'FUNCTION':
            functions.extend(t['value'] for t in comment.get('texts', []))
        if comment.get('commentType') == 'SUBCELLULAR LOCATION':
            locations.extend(s['location']['value'] for s in comment.get('subcellularLocations', []) if 'location' in s)
    org = entry.get('organism', {})
    return dict(id=accession, entry=entry.get('uniProtkbId', ''), name=name, symbol=', '.join(genes),
                organism=org.get('scientificName', ''), taxon=org.get('taxonId', ''),
                length=entry.get('sequence', {}).get('length', ''), status=entry.get('entryType', ''),
                location='; '.join(dict.fromkeys(locations)), summary=' '.join(functions),
                url='https://www.uniprot.org/uniprotkb/' + accession + '/entry')


def uniprot(query, taxon):
    term, mode = '(' + query + ')', '关键词'
    if re.fullmatch(ACCESSION, query.upper()):
        term, mode = 'accession:' + query.upper(), 'UniProt 编号'
    elif re.fullmatch(r'[a-zA-Z][a-zA-Z0-9_.-]*', query):
        term, mode = 'gene_exact:' + query, '基因符号'
    scope = ' AND organism_id:' + taxon if taxon else ''
    def search(expression):
        return fetch(UNIPROT, dict(query=expression + scope, size=LIMIT, format='json', fields=FIELDS))
    result, headers = search(term)
    if mode == '基因符号' and result['results'] == []:
        mode = '关键词'
        result, headers = search('(' + query + ')')
    if not isinstance(result['results'], list):
        raise TypeError
    rows = [protein(item) for item in result['results'][:LIMIT]]
    count = headers.get('x-total-results')
    return int(count) if count is not None else None, rows, mode


def lookup(data):
    if set(data) - {'source', 'query', 'taxon', 'page'}:
        raise ValueError('请只提交数据库、关键词和物种。')
    source, query, taxon = data.get('source'), data.get('query'), data.get('taxon', '')
    if not isinstance(source, str) or source not in SOURCES or taxon not in ('', '9606', '10090'):
        raise ValueError('请选择有效的数据库和物种。')
    page = data.get('page',1)
    if type(page) is not int or page<1 or page>(1 if source in ('gene','uniprot') else 1000):
        raise ValueError('查询页码无效，请缩小检索范围。')
    if source in ('sra', 'geo', 'pubmed') and taxon:
        raise ValueError('请选择全部物种，在搜索词中指定物种。')
    if not isinstance(query, str) or not 1 <= len(query.strip()) <= 120 or not re.fullmatch(r"[\w .,'()+/-]+", query):
        raise ValueError('请输入 1 至 120 个字符的名称或编号，请勿使用高级检索语法。')
    if not _slots.acquire(blocking=False):
        raise LookupFailure('已有多个查询进行中，请稍后重试。')
    try:
        query = query.strip()
        if source in ('gene','uniprot'):
            total, rows, mode = (gene if source == 'gene' else uniprot)(query, taxon)
        else:
            total, rows, mode = literature_or_study(source, query, page)
        return dict(source=source, database=SOURCES[source], query=query, taxon=taxon,
                    mode=mode, total=total, page=page, records=rows, retrieved=datetime.now(timezone.utc).isoformat(timespec='seconds'))
    except (KeyError, TypeError, ValueError, AttributeError, IndexError, ET.ParseError) as exc:
        raise LookupFailure('数据库返回的格式异常，请稍后再试。') from exc
    finally:
        _slots.release()


def xml_root(data):
    if b'<!ENTITY' in data.upper():
        raise ValueError('Invalid XML')
    return ET.fromstring(data)


def content(node, path):
    value = node.find(path)
    return ' '.join(''.join(value.itertext()).split()) if value is not None else ''


def articles(ids):
    root = xml_root(ncbi('efetch', db='pubmed', xml=True, id=','.join(ids)))
    records = {}
    for record in root:
        book = record.find('BookDocument') is not None
        citation = record.find('BookDocument' if book else 'MedlineCitation')
        if citation is None:
            continue
        article = citation if book else citation.find('Article')
        uid = content(citation, 'PMID')
        if uid not in ids or article is None:
            continue
        authors = []
        for author in article.findall('AuthorList/Author'):
            name = content(author, 'CollectiveName') or (content(author, 'LastName') + ' ' + content(author, 'Initials')).strip()
            if name:
                authors.append(name)
        abstract = [' '.join(filter(None, (part.get('Label'), ''.join(part.itertext()).strip())))
                    for part in article.findall('Abstract/AbstractText')]
        date = 'Book/PubDate/' if book else 'Journal/JournalIssue/PubDate/'
        year = re.search(r'\b[12][0-9]{3}\b', content(article, date+'Year') or content(article, date+'MedlineDate') or content(article, 'ArticleDate/Year'))
        records[uid] = dict(id=uid, name=content(article,'ArticleTitle') or content(article,'Book/BookTitle'),
                            journal=content(article,'Journal/Title') or content(article,'Book/BookTitle'),
                            year=year[0] if year else '', authors=', '.join(authors),
                            doi=content(record, ".//ArticleId[@IdType='doi']"),
                            summary='\n'.join(abstract), url=f'https://pubmed.ncbi.nlm.nih.gov/{uid}/')
    return [records[uid] for uid in ids]


def geo_record(item):
    acc = item['accession']
    if not re.fullmatch(r'G(?:SE|SM|PL|DS)[0-9]+', acc):
        raise ValueError
    samples = [{'id': s['accession'], 'name': s.get('title','')} for s in item.get('samples',[]) if s.get('accession')]
    return dict(id=acc, name=item.get('title',''), organism=item.get('taxon',''),
                technology=item.get('gdstype',''), platform=item.get('gpl',''),
                published=item.get('pdat',''), project=item.get('bioproject',''),
                count=item.get('n_samples'), samples=samples, files=item.get('suppfile',''),
                summary=item.get('summary',''), url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+acc)


RUN = r'[SED]RR[0-9]+'

def sra_record(item, requested):
    def fragment(key):
        return xml_root(('<root>'+item[key]+'</root>').encode())
    exp = fragment('expxml')
    runs = []
    for run in fragment('runs').findall('Run'):
        acc = run.get('acc','')
        if re.fullmatch(RUN, acc) and (not requested or requested == acc):
            runs.append(dict(id=acc, spots=int(run.get('total_spots') or 0),
                             bases=int(run.get('total_bases') or 0)))
    if requested and not runs:
        raise LookupFailure('NCBI 未返回指定的运行编号，请在官网核对。')
    acc = exp.find('Experiment').get('acc','')
    if not re.fullmatch(r'[SED]RX[0-9]+',acc):
        raise ValueError
    organism = exp.find('Organism')
    layout = exp.find('Library_descriptor/LIBRARY_LAYOUT')
    uid = requested or acc
    return dict(id=uid, name=content(exp,'Summary/Title'), experiment=acc,
                organism=organism.get('ScientificName','') if organism is not None else '',
                project=content(exp,'Bioproject'), sample=content(exp,'Biosample'),
                platform=content(exp,'Summary/Platform'), strategy=content(exp,'Library_descriptor/LIBRARY_STRATEGY'),
                layout=layout[0].tag if layout is not None and len(layout) else '',
                runs=runs, spots=sum(r['spots'] for r in runs), bases=sum(r['bases'] for r in runs),
                url='https://www.ncbi.nlm.nih.gov/sra/'+uid)


def literature_or_study(source, query, page):
    db = 'gds' if source == 'geo' else source
    acc = query.upper()
    term, mode = query, '关键词'
    if source == 'geo':
        if re.fullmatch(r'G(?:SE|SM|PL|DS)[0-9]+',acc):
            term, mode = f'{acc}[ACCN] AND {acc[:3]}[ETYP]', 'GEO 编号'
        else:
            term, mode = f'({query}) AND gse[ETYP]', '研究系列'
    elif source == 'pubmed' and re.fullmatch(r'[0-9]+',query):
        term, mode = query+'[uid]', 'PMID'
    elif source == 'sra' and re.fullmatch(r'(?:[SED]R[RXPS]|PRJ[A-Z]+|SAM[A-Z]+)[0-9]+',acc):
        term, mode = acc, '项目或测序编号'
    result = ncbi('esearch',db=db,term=term,retmax=LIMIT,retstart=(page-1)*LIMIT)['esearchresult']
    total = int(result['count'])
    if total <= (page-1)*LIMIT:
        return total, [], mode
    ids = result['idlist'][:LIMIT]
    if not ids or any(not re.fullmatch(r'[0-9]+', uid) for uid in ids):
        raise ValueError
    if source == 'pubmed':
        return total, articles(ids), mode
    items = ncbi('esummary', db=db, id=','.join(ids))['result']
    requested = acc if re.fullmatch(RUN,acc) else ''
    rows = [geo_record(items[uid]) if source == 'geo' else sra_record(items[uid],requested) for uid in ids]
    if mode == 'GEO 编号':
        rows = [r for r in rows if r['id']==acc]
        total = len(rows)
    return total, rows, mode


MATRIX = 'GSE52778_All_Sample_FPKM_Matrix.txt.gz'

def geo_directory(acc):
    if not re.fullmatch(r'GSE[0-9]+',acc):
        raise ValueError('请选择 GEO 研究系列。')
    return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/suppl/'


def public_files(source, acc):
    if not _slots.acquire(blocking=False):
        raise LookupFailure('正在处理其他请求，请稍后重试。')
    try:
        return _files(source,acc)
    except (KeyError, TypeError, AttributeError, json.JSONDecodeError) as exc:
        raise LookupFailure('无法获取文件列表，请稍后重试。') from exc
    finally:
        _slots.release()


def _files(source, acc):
    if not isinstance(acc,str):
        raise ValueError('无效的条目编号。')
    files = []
    if source == 'geo':
        directory = geo_directory(acc)
        raw, _ = fetch(directory,raw_limit=1024*1024)
        for name, meta in re.findall(r'<a href="([a-zA-Z0-9_.-]+)">[^<]*</a>([^\n<]*)',raw.decode('utf8','replace')):
            if name.startswith(('GSE','GSM','GPL')):
                size = meta.split()[-1] if meta.split() else ''
                files.append(dict(name=name, size=size, url=directory+name))
        return dict(files=files[:100], directory=directory)
    if source != 'sra' or not re.fullmatch(RUN,acc):
        raise ValueError('请选择 SRA 运行编号。')
    result,_ = fetch('https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve',dict(acc=acc))
    for bundle in result.get('result',[]):
        if bundle.get('bundle')!=acc or bundle.get('status')!=200:
            continue
        for file in bundle.get('files',[]):
            if file.get('type')!='sra':
                continue
            for location in file.get('locations',[]):
                url=location.get('link','')
                parsed=urlsplit(url)
                if parsed.scheme=='https' and parsed.netloc in ('sra-pub-run-odp.s3.amazonaws.com','sra-download.ncbi.nlm.nih.gov','locate.ncbi.nlm.nih.gov'):
                    files.append(dict(name=acc+'.sra',size=f"{int(file.get('size',0))/1e6:,.1f} MB",url=url))
                    break
    return dict(files=files, directory='https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc='+acc)

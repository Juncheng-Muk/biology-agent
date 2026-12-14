"""Fetch optional public reference fixtures. Only named, verified files are written."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile
from urllib.request import Request, urlopen

ROOT=Path(__file__).resolve().parents[1]/'data'
ASSAYS=ROOT/'assays'
REGISTRY=json.loads((ASSAYS/'manifest.json').read_text())
PBMC_URL='https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz'
PBMC_SHA='847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(url):
    print('Downloading',url,flush=True)
    with urlopen(Request(url,headers={'User-Agent':'BioAgent/1.0'}),timeout=90) as response:
        value=response.read(80000001)
        if len(value)>80000000 or not response.url.startswith('https://'):
            raise ValueError('Unexpected response')
        return value


def put(path, expected, loader, compressed=False):
    if path.exists() and sha(gzip.decompress(path.read_bytes()) if compressed else path.read_bytes())==expected:
        return
    if path.exists():
        raise ValueError(f'{path.name} differs from the reference. Move it aside before retrying.')
    content=loader()
    if sha(content)!=expected:
        raise ValueError(f'Checksum mismatch for {path.name}')
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('xb') as dest:
        if compressed:
            with gzip.GzipFile(filename='',fileobj=dest,mode='wb',mtime=0) as z:
                z.write(content)
        else:
            dest.write(content)


def spatial():
    primary=REGISTRY['spatial']
    raw=None
    for section in [primary,*primary['additional_sections']]:
        for key,url in [('matrix_h5','matrix_source'),('positions','positions_source')]:
            put(ASSAYS/section[key],section['sha256'][key],lambda:read(section[url]))
        def layers():
            nonlocal raw
            if raw is None:
                raw=read(section['layers_source']).decode()
            f=io.StringIO()
            writer=csv.writer(f,delimiter='\t')
            writer.writerow(['barcode','layer'])
            for barcode,sample,layer in csv.reader(io.StringIO(raw),delimiter='\t'):
                if sample==section['id'].split('-')[-1]:
                    writer.writerow([barcode,layer])
            return f.getvalue().encode()
        put(ASSAYS/section['layers'],section['sha256']['layers'],layers)


def peaks():
    for kind in ('atac','chip'):
        cfg=REGISTRY[kind]
        put(ASSAYS/cfg['peaks'],cfg['sha256']['peaks'],lambda:read(cfg['source']+'@@download/'+cfg['peaks']))


def singlecell():
    cfg=REGISTRY['singlecell']
    archive=None
    for key in ('features','barcodes','matrix'):
        def member():
            nonlocal archive
            if archive is None:
                archive=read(PBMC_URL)
                if sha(archive)!=PBMC_SHA:
                    raise ValueError('PBMC archive checksum mismatch')
            with tarfile.open(fileobj=io.BytesIO(archive),mode='r:gz') as tar:
                entry=tar.extractfile('filtered_gene_bc_matrices/hg19/'+cfg[key][:-3])
                out=io.BytesIO()
                with gzip.GzipFile(filename='',fileobj=out,mode='wb',mtime=0) as z:
                    z.write(entry.read())
                return out.getvalue()
        put(ASSAYS/cfg[key],cfg['sha256'][key],member)


def protein():
    src=json.loads((ROOT/'gfp/source.json').read_text())
    put(ROOT/'gfp/amino_acid_genotypes_to_brightness.tsv.gz',src['uncompressed_sha256'],lambda:read(src['source_file']),True)
    put(ROOT/'aidd/4M2U.pdb','41a9fc4a43c7bc8d3e41fe3cf23dc9dba39618ffa08d104592d074f9b6a63ee9',
        lambda:read('https://files.rcsb.org/download/4M2U.pdb'))


if __name__=='__main__':
    jobs=dict(spatial=spatial,singlecell=singlecell,peaks=peaks,protein=protein)
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('datasets',nargs='*',metavar='spatial|singlecell|peaks|protein')
    errors=[]
    for name in parser.parse_args().datasets or jobs:
        if name not in jobs:
            parser.error('Unknown data set')
        try:
            jobs[name]()
            print('Verified',name,flush=True)
        except Exception as error:
            print('Failed',name,str(error),flush=True)
            errors.append(name)
    if errors:
        raise SystemExit('Retry with python3 scripts/fetch_data.py '+' '.join(errors))

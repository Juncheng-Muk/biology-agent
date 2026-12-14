"""Build the offline D. melanogaster BP index from the two archived GO files."""
import argparse
from collections import defaultdict
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path

RELEASE = '2025-07-22'
GAF_SHA = 'b7172d5d6ed2939e55333c02aea8dfb8302d64cea8a1035fa7a3bf3e4c9cb0cf'
OBO_SHA = 'd9a5670865816dd63dcdd49f76864d3a621990d8bcbb6b758e4cdfbfdb9f2982'
ROOT_TERM = 'GO:0008150'

def build(gaf, obo, output):
    for path, expected in [(gaf, GAF_SHA), (obo, OBO_SHA)]:
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f'Unexpected source checksum: {path}')
    names, parents, aliases = {}, {}, {}
    for stanza in obo.read_text().split('\n['):
        if not stanza.startswith('Term]\n'):
            continue
        fields = defaultdict(list)
        for line in stanza.splitlines()[1:]:
            if ': ' in line:
                key, value = line.split(': ', 1)
                fields[key].append(value)
        if fields['is_obsolete'] or fields['namespace'] != ['biological_process']:
            continue
        term = fields['id'][0]
        names[term] = fields['name'][0]
        parents[term] = {v.split()[0] for v in fields['is_a']}
        parents[term].update(v.split()[1] for v in fields['relationship'] if v.startswith('part_of '))
        for alias in fields['alt_id']:
            aliases[alias] = term

    @lru_cache(None)
    def ancestry(term):
        terms = {term}
        for parent in parents[term]:
            if parent in names:
                terms.update(ancestry(parent))
        return terms

    members, symbols = defaultdict(set), {}
    with gzip.open(gaf, 'rt') as src:
        for line in src:
            if line.startswith('!'):
                continue
            row = line.rstrip('\n').split('\t')
            if row[0] != 'FB' or not row[1].startswith('FBgn') or row[12].split('|')[0] != 'taxon:7227':
                continue
            term = aliases.get(row[4], row[4])
            if row[8] != 'P' or row[6] == 'ND' or 'NOT' in row[3].split('|') or term not in names:
                continue
            if term == ROOT_TERM:
                continue
            symbols[row[1]] = row[2]
            for inherited in ancestry(term) - {ROOT_TERM}:
                members[inherited].add(row[1])
    index = {'release': RELEASE, 'source_sha256': {'gaf': GAF_SHA, 'obo': OBO_SHA},
             'symbols': symbols, 'terms': {term: [names[term], sorted(genes)] for term, genes in members.items()}}
    raw = json.dumps(index, sort_keys=True, ensure_ascii=False, separators=(',', ':')).encode()
    output.write_bytes(gzip.compress(raw, mtime=0))
    print(f'{len(symbols)} FlyBase genes, {len(members)} BP terms; content SHA-256 {hashlib.sha256(raw).hexdigest()}')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ['gaf', 'obo', 'output']:
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    build(args.gaf, args.obo, args.output)

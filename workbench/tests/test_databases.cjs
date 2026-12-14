// Run offline with node tests/test_databases.cjs
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const catalog = fs.readFileSync(require.resolve('../web/catalog.js'), 'utf8');
const {databases, databaseURL} = vm.runInNewContext(catalog+'\n({databases, databaseURL})');
const lookup = (name, text) => databaseURL(databases.find(db=>db.name===name), text);

assert.equal(databases.length, new Set(databases.map(db=>db.name)).size);
for (const db of databases) {
  const urls=[db.home, ...(db.links || []).map(pair=>pair[1])];
  if(db.search) {
    assert.equal(lookup(db.name, '  '), null);
    for (const example of db.examples) urls.push(lookup(db.name, example));
  }
  for (const url of urls) {
    const dest = new URL(url);
    assert.equal(dest.protocol,'https:');
    assert.equal(dest.host,new URL(db.home).host);
  }
}
assert.equal(lookup('NCBI GEO',' gse18508 '),'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18508');
assert.equal(lookup('NCBI GEO','DLPFC'),'https://www.ncbi.nlm.nih.gov/gds/?term=DLPFC');
assert.equal(lookup('RCSB PDB','1crn'),'https://www.rcsb.org/structure/1CRN');
assert.equal(lookup('RCSB PDB','../1crn'), null);
assert.equal(lookup('GENCODE','MOBP'),null);
assert.equal(lookup('Ensembl','MOBP'),null);
for(const name of ['NCBI','NCBI SRA','UniProt','PubMed','NCBI GEO']) {
  const term = 'MOBP & 脑 + #?&x=1';
  const url = new URL(lookup(name,term));
  assert.deepEqual([...url.searchParams],[[name==='UniProt'?'query':'term',term]]);
  assert.equal(url.hash,'');
}

assert.deepEqual(Array.from(databases.filter(db=>db.family==='NCBI'),d=>d.tab),['Gene','GEO','SRA','PubMed']);
assert.deepEqual(Array.from(databases.filter(db=>db.api),d=>d.api),['gene','uniprot','geo','sra','pubmed']);
const script = fs.readFileSync(require.resolve('../web/databases.js'),'utf8');
const csv = vm.runInNewContext(script.split('(()=>{')[0]+'\ndatabaseCSV');
const text=csv({source:'uniprot',query:'MOBP',records:[
  {id:'P04637',name:'a,b"c',summary:'=2+5',length:393},{id:'Q13875',name:'第二条'}]});
assert.ok(text.startsWith('\uFEFF'));
assert.ok(text.includes('"a,b""c"'));
assert.ok(text.includes('"\'=2+5"'));
assert.equal(text.trim().split('\r\n').length,3);
assert.ok(text.includes('Q13875'));
for (const [source,example] of [['geo',{id:'GSE52778',samples:[{id:'GSM1'}]}],['sra',{id:'SRX1',runs:[{id:'SRR1'}]}],['pubmed',{id:'20921232',summary:'title, abstract'}]]){
  const download=csv({source,records:[example]});
  assert.ok(download.includes(example.id));
  assert.ok(!download.includes('[object Object]'));
  assert.ok(!download.includes('UniProt ID'));
}

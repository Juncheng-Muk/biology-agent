'use strict';

// Export the same normalized records the user saw, without a second API request.
function databaseCSV(result){
  const fields={database:'数据库',query:'查询词',mode:'匹配方式',retrieved:'查询时间 UTC'};
  const columns={
    geo:{id:'GEO 编号',name:'标题',organism:'物种',technology:'研究类型',platform:'平台',project:'项目',published:'日期',count:'样本数',samples:'样本编号',files:'附件类型',summary:'摘要'},
    sra:{id:'编号',name:'标题',organism:'物种',experiment:'实验',project:'项目',sample:'样本',platform:'平台',strategy:'测序策略',layout:'文库布局',runs:'运行编号',spots:'Spots',bases:'碱基数'},
    pubmed:{id:'PMID',name:'标题',authors:'作者',journal:'期刊',year:'年份',doi:'DOI',summary:'摘要'}
  };
  if(columns[result.source])Object.assign(fields,columns[result.source]);
  else{
    Object.assign(fields,{id:result.source==='gene'?'Gene ID':'UniProt ID',symbol:'基因符号',name:'名称',organism:'物种',taxon:'Taxonomy ID'});
    if(result.source==='gene')Object.assign(fields,{chromosome:'染色体',location:'染色体位置',aliases:'别名'});
    else Object.assign(fields,{entry:'条目名',length:'长度 (aa)',location:'亚细胞定位'});
    Object.assign(fields,{status:'条目状态',summary:'功能摘要'});
  }
  fields.url='官方链接';
  function cell(value){
    const text=Array.isArray(value)?value.map(r=>r.id).join('; '):String(value??'');
    const safe=/^\s*[=+@-]/.test(text)?"'"+text:text;
    return '"'+safe.replaceAll('"','""')+'"';
  }
  const lines=[Object.values(fields),...result.records.map(row=>
    Object.keys(fields).map(key=>row[key]??result[key]))];
  return '\uFEFF'+lines.map(line=>line.map(cell).join(',')).join('\r\n')+'\r\n';
}

(()=>{
  const source=$('#dbSource'), query=$('#dbQuery'), examples=$('#dbExamples'), tax=$('#dbTax');
  const form=$('#dbForm'), submit=form.querySelector('[type=submit]'), results=$('#dbResults');
  const cards=$('#dbCards'), filters=$('#dbFilters');
  const current=()=>databases.find(db=>db.name===source.value);
  const external='target="_blank" rel="noopener noreferrer" referrerpolicy="no-referrer"';
  const ncbi=databases.filter(db=>db.family==='NCBI');
  const group=document.createElement('optgroup');
  group.label='NCBI';
  for(const db of ncbi)group.append(new Option(db.source||db.name,db.name));
  source.append(group);
  for(const db of databases.filter(d=>d.search&&!d.family))source.add(new Option(db.source||db.name,db.name));

  let pending=null;
  function clearResults(){
    pending?.abort();
    pending=null;
    results.hidden=true;
    results.replaceChildren();
    submit.disabled=false;
    query.setCustomValidity('');
  }
  function updateSource(){
    clearResults();
    const db=current();
    query.placeholder=db.hint;
    query.maxLength=db.api?120:300;
    const useTax=['gene','uniprot'].includes(db.api);
    $('#dbTaxLabel').hidden=!useTax;
    $('#dbPrivacy').textContent=['geo','pubmed','sra'].includes(db.api)?'仅提交检索词。分析后，选中记录保存在本机。':'仅提交查询词和所选条件，不附带本地文件。';
    form.classList.toggle('db-inline',useTax);
    $('#dbAction').textContent=db.api?'查询':'前往官网';
    $('#dbMode').innerHTML=db.api?icon('download')+'站内查询 · 可下载 CSV 和 JSON':icon('external')+'官网将在新标签页打开';
    examples.replaceChildren('试试');
    for(const term of db.examples){
      const button=document.createElement('button');
      button.type='button';
      button.textContent=term;
      button.onclick=()=>{
        clearResults();
        query.value=term;
        query.focus();
      };
      examples.append(button);
    }
  }
  source.onchange=updateSource;
  tax.onchange=clearResults;
  query.oninput=clearResults;
  updateSource();

  function download(result,ext){
    const csv=ext==='csv';
    const blob=new Blob([csv?databaseCSV(result):JSON.stringify(result,null,2)],
      {type:csv?'text/csv;charset=utf-8':'application/json;charset=utf-8'});
    const a=document.createElement('a');
    a.href=URL.createObjectURL(blob);
    a.download=result.database.replaceAll(' ','-')+'-'+result.retrieved.replace(/[^0-9]/g,'').slice(0,14)+'.'+ext;
    document.body.append(a);
    a.click();
    a.remove();
    setTimeout(()=>URL.revokeObjectURL(a.href),30000);
  }
  function recordHTML(row, gene, index){
    const title=gene?row.symbol:row.entry;
    const facts=gene?[['染色体',row.chromosome],['位置',row.location],['别名',row.aliases],['状态',row.status]]:
      [['基因',row.symbol],['长度',row.length?row.length+' aa':''],['条目状态',row.status],['亚细胞定位',row.location]];
    return `<article class="db-record">
      <div class="db-record-head"><h3>${esc(title||row.id)}</h3><i>${esc(row.organism)}</i>
        <a href="${esc(row.url)}" ${external}>${gene?'Gene ID':'UniProt'} ${esc(row.id)} ${icon('external')}</a></div>
      <p>${esc(row.name)}</p>
      <details ${index===0?'open':''}><summary>条目详情与功能摘要</summary>
        <dl>${facts.filter(([,v])=>v).map(([k,v])=>`<dt>${k}</dt><dd>${esc(v)}</dd>`).join('')}</dl>
        <p class="db-summary">${esc(row.summary||'该条目暂无功能摘要。')}</p>
      </details></article>`;
  }
  const actions={geo:'研究与样本概览',sra:'测序运行统计',pubmed:'文献分布与主题词'};
  const matrices={GSE18508:'本地 7 样本计数质控',GSE52778:'在线 FPKM 矩阵概览（2.5 MB）'};
  const post=(path,data)=>request('databases/'+path,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(data)});
  function attachment(id,label){
    return `<div class="db-attachment"><button data-files="${esc(id)}">${icon('download')}${esc(label)}</button><div role="status"></div></div>`;
  }
  function studyHTML(row,source,index){
    let facts,links='',label,body='';
    if(source==='geo'){
      facts=[['研究类型',row.technology],['平台',row.platform],['项目',row.project],['发布日期',row.published],['样本数',row.count],['文件类型',row.files]];
      label='研究描述与样本';
      if(row.id.startsWith('GSE'))links=attachment(row.id,'查看 GEO 附件及大小');
      if(row.samples.length){
        body=`<details><summary>查看样本列表（${row.samples.length}）</summary>
          <div class="db-samples">${row.samples.map(s=>`<p>${esc(s.id)} · ${esc(s.name)}</p>`).join('')}</div></details>`;
      }
    }else if(source==='sra'){
      facts=[['实验',row.experiment],['项目',row.project],['样本',row.sample],['平台',row.platform],
        ['测序策略',row.strategy],['文库布局',row.layout],['Spots',row.spots.toLocaleString()],['碱基数',row.bases.toLocaleString()]];
      label='实验详情与运行文件（'+row.runs.length+'）';
      body=row.runs.length?`<div class="db-samples">${row.runs.map(r=>attachment(r.id,r.id+' · '+r.spots.toLocaleString()+' spots · 查看文件')).join('')}</div>`:'未列出公开运行文件。';
    }else{
      label='作者与摘要';
      facts=[['作者',row.authors],['期刊',row.journal],['年份',row.year],['DOI',row.doi]];
    }
    return `<article class="db-record"><div class="db-record-head">
      <label><input type="checkbox" data-pick="${index}" aria-label="选择 ${esc(row.id)}">${source==='pubmed'?'PMID ':''}${esc(row.id)}</label>
      <i>${esc(row.organism||row.year||'')}</i><a href="${esc(row.url)}" ${external}>官网条目 ${icon('external')}</a></div>
      <p>${esc(row.name)}</p>${links}<details ${index===0?'open':''}><summary>${label}</summary>
      <dl>${facts.filter(([,v])=>v!==''&&v!=null).map(([k,v])=>`<dt>${k}</dt><dd>${esc(v)}</dd>`).join('')}</dl>
      ${source==='sra'?'':`<p class="db-summary">${esc(row.summary||'该记录未提供摘要。')}</p>`}${body}</details></article>`;
  }

  async function showFiles(button,source){
    const panel=button.nextElementSibling;
    if(panel.childElementCount){panel.hidden=!panel.hidden;return;}
    button.disabled=true;
    panel.textContent='正在获取文件列表…';
    try{
      const result=await post('files',{source,id:button.dataset.files});
      panel.innerHTML=(result.files.length?'点击文件名从公共存储下载，请先确认大小。':'未列出可直接下载的文件。')+
        result.files.map(f=>`<a href="${esc(f.url)}" ${external}>${esc(f.name)} · ${esc(f.size||'大小未知')} ${icon('download')}</a>`).join('')+
        `<a href="${esc(result.directory)}" ${external}>查看官方文件页 ${icon('external')}</a>`;
    }catch(err){panel.textContent=err.message;}
    finally{button.disabled=false;}
  }

  function render(result){
    const n=result.records.length, src=result.source, selectable=!!actions[src];
    const page=result.page||1, last=Math.min(1000,Math.ceil(result.total/10));
    const pager=selectable&&last>1?`<div class="db-pages">
      <button data-page="${page-1}" ${page===1?'disabled':''}>上一页</button>
      <span>第 ${page} 页</span><button data-page="${page+1}" ${page>=last?'disabled':''}>下一页</button>
      <small>${page>=1000?'已达查询上限，请缩小范围。':'翻页后清空勾选'}</small></div>`:'';
    const count=selectable?`共 ${result.total} 条，本页 ${n} 条`:result.total==null?`已返回 ${n} 条`:result.total>n?`共 ${result.total} 条，显示前 ${n} 条`:`共 ${n} 条`;
    const scope=selectable?'':tax.selectedOptions[0].textContent+' · ';
    const selection=`<div class="db-selection">
      <label><input type="checkbox" id="dbAll">全选本页</label>
      <span id="dbPicked" aria-live="polite"></span>
      <select id="dbTask" aria-label="分析方式"></select>
      <button class="primary" id="dbAnalyze">交给 BioAgent 分析 ${icon('arrow')}</button>
      <p id="dbExplain"></p><p role="alert" id="dbError"></p></div>`;
    results.innerHTML=`<div class="db-result-head">
      <div><h2>${esc(result.database)} · ${esc(result.query)}</h2>
      <p role="status">${scope}${esc(result.mode)} · ${count}</p></div>
      ${n?`<div class="db-exports"><button data-ext="csv">${icon('download')}下载 CSV</button>
      <button data-ext="json">${icon('download')}下载 JSON</button></div>`:''}</div>
      ${pager}${n&&selectable?selection:''}
      ${n?result.records.map((row,i)=>selectable?studyHTML(row,src,i):recordHTML(row,src==='gene',i)).join(''):
        '<p class="db-message">未找到匹配记录。请核对英文名称、编号和筛选条件。</p>'}`;
    results.querySelectorAll('[data-page]').forEach(btn=>btn.onclick=()=>searchPage(Number(btn.dataset.page)));
    const picks=Array.from(results.querySelectorAll('[data-pick]'));
    const selected=()=>result.records.filter((r,i)=>picks[i]?.checked);
    results.querySelectorAll('[data-ext]').forEach(b=>b.onclick=()=>{
      const {ticket,...data}=result;
      if(selected().length)data.records=selected();
      download(data,b.dataset.ext);
    });
    if(!n||!selectable)return;
    results.querySelectorAll('[data-files]').forEach(b=>b.onclick=()=>showFiles(b,src));
    const all=$('#dbAll'), task=$('#dbTask'), analyze=$('#dbAnalyze'), error=$('#dbError'), explain=$('#dbExplain');
    let busy=false;
    function note(){
      const notes={geo:'统计研究类型、物种与样本，不读取表达量。',sra:'按运行编号去重，汇总 spots 和碱基数，不下载原始序列。',pubmed:'统计年份、期刊和英文标题词频，导出含摘要的文献记录。'};
      explain.textContent=task.value==='matrix'?(selected()[0].id==='GSE18508'?'使用本地 pasilla 计数子集，不代表整项研究。':'从 GEO 读取公开矩阵，计算各样本的非零表达行数和平均 FPKM。'):notes[src];
    }
    function update(){
      const rows=selected();
      all.checked=rows.length===n;
      all.indeterminate=!!rows.length&&!all.checked;
      analyze.disabled=!rows.length||busy;
      $('#dbPicked').textContent=rows.length?`已选 ${rows.length} 条 · 下载选中记录`:'未勾选时下载本页记录';
      task.replaceChildren(new Option(actions[src],'overview'));
      if(src==='geo'&&rows.length===1&&matrices[rows[0].id])task.add(new Option(matrices[rows[0].id],'matrix'));
      error.textContent='';
      note();
    }
    task.onchange=note;
    all.onchange=()=>{picks.forEach(p=>p.checked=all.checked);update();};
    picks.forEach(p=>{p.checked=n===1;p.onchange=update;});
    update();
    analyze.onclick=async()=>{
      const ids=selected().map(r=>r.id);
      if(!ids.length||busy)return;
      const version=pageVersion;
      busy=true;
      for(const b of [analyze,all,task,...picks])b.disabled=true;
      error.textContent='';
      try{
        const job=await post('analyze',{ticket:result.ticket,ids,action:task.value});
        if(version===pageVersion&&analyze.isConnected)location.hash='result/'+job.id;
      }catch(e){error.textContent=e.message;}
      finally{
        busy=false;
        for(const b of [analyze,all,task,...picks])b.disabled=false;
      }
    };
  }
  form.onsubmit=e=>{e.preventDefault();searchPage(1);};
  async function searchPage(page){
    const db=current(), term=query.value.trim(), url=databaseURL(db,term);
    if(!url){
      query.setCustomValidity(term?'请输入四位 PDB 编号，例如 1CRN。':'请输入关键词或编号。');
      query.reportValidity();
      return;
    }
    if(!db.api){
      window.open(url,'_blank','noopener,noreferrer');
      return;
    }
    clearResults();
    const controller=new AbortController();
    pending=controller;
    submit.disabled=true;
    results.hidden=false;
    if(page>1)results.scrollIntoView({block:'start'});
    results.innerHTML=`<p class="db-message" role="status">正在查询 ${esc(db.source||db.name)}…</p>`;
    try{
      if(preview)throw Error('请通过「启动BioAgent.command」打开工作台以使用站内查询。');
      const result=await request('databases',{method:'POST',headers:{'Content-Type':'application/json'},
        signal:controller.signal,body:JSON.stringify({source:db.api,query:term,page,taxon:$('#dbTaxLabel').hidden?'':tax.value})});
      if(pending===controller)render(result);
    }catch(err){
      if(pending!==controller)return;
      results.innerHTML=`<p class="db-message" role="alert">${esc(err.message)}
        <a href="${esc(url)}" ${external}>在官网搜索关键词 ${icon('external')}</a></p>`;
    }finally{
      if(pending===controller){pending=null;submit.disabled=false;}
    }
  };

  for(const db of databases.filter(d=>!d.family||d===ncbi[0])){
    const card=document.createElement('article');
    const targets=db.family?ncbi:[db];
    card.dataset.groups=targets.map(d=>d.group).join(' ');
    if(db.family)card.className='db-ncbi';
    const actions=db.links
      ? db.links.map(([label,url])=>`<a href="${url}" ${external}>${esc(label)}${icon('external')}</a>`).join('')
      : targets.map(d=>`<button type="button" data-db="${d.name}" aria-label="在 ${esc(d.source||d.name)} 中查询">
        ${esc(d.tab||(d.api?'站内查询':'快速查询'))}${icon('arrow')}</button>`).join('');
    card.innerHTML=`<h2><a href="${db.home}" ${external}>
      <span class="db-symbol ${db.color}">${icon(db.icon)}</span>${esc(db.name)}${icon('external')}</a></h2>
      <p>${esc(db.description)}</p><div class="db-links">${actions}</div>`;
    card.querySelectorAll('[data-db]').forEach(button=>button.onclick=()=>{
      source.value=button.dataset.db;
      updateSource();
      query.focus({preventScroll:true});
      query.select();
      form.scrollIntoView({block:'nearest'});
    });
    cards.append(card);
  }
  for(const label of ['全部',...new Set(databases.map(db=>db.group))]){
    const button=document.createElement('button');
    button.textContent=label;
    button.setAttribute('aria-pressed',label==='全部');
    button.onclick=()=>{
      for(const btn of filters.children)btn.setAttribute('aria-pressed',btn===button);
      for(const card of cards.children)card.hidden=label!=='全部'&&!card.dataset.groups.split(' ').includes(label);
    };
    filters.append(button);
  }
})();

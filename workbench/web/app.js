'use strict';
const $ = selector => document.querySelector(selector);
const icons = {
  external:'<path d="M10 5H5a2 2 0 0 0-2 2v12a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2v-5M14 3h7v7m0-7L10 14"/>',
  db:'<ellipse cx="12" cy="5" rx="8" ry="3"/><path d="M4 5v14c0 4 16 4 16 0V5M4 12c0 4 16 4 16 0"/>',
  dna:'<path d="M4 2c0 11 16 9 16 20M20 2c0 11-16 9-16 20M5 5h14M8 9h8m-8 6h8M5 19h14"/>',
  tracks:'<path d="M2 6h20M2 12h20M2 18h20"/><path stroke-width="4.5" d="M6 6h5m6 6h2M9 18h5"/>',
  protein:'<path d="M5 14C0 7 10 0 13 5s-5 9-5 3c0-5 14-2 13 5-1 6-10 5-9 1s9 0 5 5S2 21 5 14Z"/>',
  bars:'<path d="M3 20h18M5 16V9m5 7V4m5 12v-5m5 5V7"/>',
  cube:'<path d="m12 2 9 5v10l-9 5-9-5V7zM3 7l9 5 9-5m-9 5v10m-5-5 5-3 5 3" />',
  book:'<path d="M12 6Q7 3 2 5v14q5-2 10 1 5-3 10-1V5q-5-2-10 1v14"/>',
  mail:'<rect x="3" y="5" width="18" height="14" rx="3"/><path d="m4 7 8 6 8-6"/>',
  copy:'<rect x="8" y="8" width="12" height="13" rx="2"/><path d="M15 5V4a1 1 0 0 0-1-1H4a1 1 0 0 0-1 1v11a1 1 0 0 0 1 1h1"/>',
  send:'<path d="m21 3-7 18-4-7-7-4zM10 14 21 3"/>',
  upload:'<path d="M12 15V3m-5 5 5-5 5 5M4 15v5h16v-5"/>',
  arrow:'<path d="M4 12h16m-7-7 7 7-7 7"/>',
  back:'<path d="M20 12H4m7-7-7 7 7 7"/>',
  down:'<path d="m6 9 6 6 6-6"/>',
  bulb:'<path d="M9 17h6c0-3 4-4.4 4-9a7 7 0 1 0-14 0c0 4.6 4 6 4 9Zm1 4h4M9 9a3 3 0 0 1 3-3"/>',
  help:'<circle cx="12" cy="12" r="9.5"/><path d="M9 9a3 3 0 1 1 4.5 2.6c-.9.5-1.5.9-1.5 2.1M12 17h.01"/>',
  search:'<circle cx="10.5" cy="10.5" r="7.5"/><path d="m16 16 5 5"/>',
  spark:'<path fill="currentColor" stroke="none" d="M10 4Q11.2 12.6 20 14 11.2 15.3 10 24 8.8 15.3 0 14 8.8 12.6 10 4M19 0Q19.7 4.2 24 5 19.7 5.8 19 10 18.2 5.8 14 5 18.2 4.2 19 0"/>',
  refresh:'<path d="M20.5 10a8.6 8.6 0 0 0-15.4-3L3 10m0-6v6h6m-5.5 4a8.6 8.6 0 0 0 15.4 3l2.1-3m0 6v-6h-6"/>',
  close:'<path d="m6 6 12 12M6 18 18 6"/>',
  file:'<path d="M14 2H6a2 2 0 0 0-2 2v16a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2V8zM14 2v6h6M8 12h8m-8 4h6"/>',
  download:'<path d="M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5"/>'
};
const icon = name => '<svg viewBox="0 0 24 24" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round">'+icons[name]+'</svg>';
document.querySelectorAll('[data-icon]').forEach(el => el.innerHTML = icon(el.dataset.icon));
const esc = s => String(s).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const all = groups.flatMap((g,i)=>g.tools.map(([id,name,q])=>({id,name,q,i})));
const modules=[
  {key:'nucleic',name:'核酸数据分析',image:0,description:'分析基因表达、细胞分群和染色质可及性'},
  {key:'protein',name:'蛋白数据分析',image:4,description:'设计蛋白变体，比较药物靶点和配体结构'}
].map(m=>({...m,indices:groups.flatMap((g,i)=>g.module===m.key?[i]:[]),
  tools:all.filter(t=>groups[t.i].module===m.key)}));
const lookup = id => all.find(t=>t.id===id);
const art = i => '<span aria-hidden="true" class="art g'+i+'"></span>';
const date = s => new Date(s).toLocaleString('zh-CN',{hour12:false});
const statuses = {running:'分析中',done:'已完成',error:'未完成',needs_input:'待补充',clarify:'待澄清'};
const preview = location.protocol === 'file:';
const dialog = $('dialog');
const question = $('#question');
let currentModule=null, currentGroup = -1, pageVersion = 0, timer, toastTimer, sending = false;
if(preview){
  $('#offline').hidden=false;
  $('#mode').textContent='预览模式';
  $('#mode').className='preview';
}
function toast(text){
  clearTimeout(toastTimer);
  $('#toast').textContent=text;
  $('#toast').hidden=false;
  toastTimer=setTimeout(()=>$('#toast').hidden=true,4500);
}
function showModal(content){
  $('#modal').innerHTML=content;
  if(!dialog.open)dialog.showModal();
  dialog.scrollTop=0;
}
$('#close').onclick=()=>dialog.close();
dialog.onclick=e=>{
  if(e.target!==dialog)return;
  const b=dialog.getBoundingClientRect();
  if(e.clientX<b.left||e.clientX>b.right||e.clientY<b.top||e.clientY>b.bottom)dialog.close();
};
function fill(q){
  dialog.close();
  question.value=q;
  if(location.hash!=='#home')location.hash='home';
  else window.scrollTo(0,0);
  question.focus({preventScroll:true});
  question.setSelectionRange(q.length,q.length);
}
function row(t, full=false){
  return '<button class="row" data-prompt="'+t.id+'">'+(full?art(t.i):'')+'<span><strong>'+t.name+'</strong><small>'+esc(t.q)+'</small></span>'+
    (full?'<span class="tag">'+groups[t.i].name+'</span>':'')+icon('arrow')+'</button>';
}
function category(i){
  if(i===0&&activeData)return uploadPrompts();
  const g=groups[i];
  showModal('<div class="dialog-head">'+art(i)+'<div><h2 id="modalTitle">'+g.name+'</h2><p class="dim">'+g.data+
    '</p></div></div><p class="dim">选择工具，把示例填入工作台。你可以在分析前修改问题。</p><div class="list">'+all.filter(t=>t.i===i).map(t=>row(t)).join('')+'</div>'+(i===0?'<button class="primary" data-upload>'+icon('upload')+'上传自己的计数矩阵</button>':'') );
}
$('#topics').innerHTML=modules.map(m=>`
  <article class="module ${m.key}">
    <h3><a href="#tools/${m.key}">${m.name}${icon('arrow')}</a></h3>
    <p>${m.description}</p>
    ${art(m.image)}
    <div class="shortcuts">${m.indices.map(i=>'<button data-category="'+i+'" aria-haspopup="dialog">'+groups[i].name+'</button>').join('')}</div>
  </article>`).join('');
$('#examples').onclick=()=>activeData?uploadPrompts():showModal('<h2 id="modalTitle">示例问题</h2><p class="dim">选一个感兴趣的问题，填入工作台后即可开始分析。</p>'+
  modules.map(m=>'<h3 class="sample-heading">'+m.name+'</h3><div class="list">'+m.indices.map(i=>row(lookup(groups[i].tools[0][0]))).join('')+'</div>').join(''));
$('[data-guide]').onclick=()=>showModal(`
  <h2 id="modalTitle">第一次使用 BioAgent</h2>
  <ol>
   <li><h3>选一个研究方向</h3><p>在「核酸数据分析」查找 RNA-seq、单细胞、空间转录组和染色质工具。在「蛋白数据分析」查找蛋白质设计、药物靶点和 AIDD 工具。点击模块名称查看全部工具，或直接选择下方的研究方向。</p></li>
   <li><h3>写清数据、研究对象和问题</h3><p>例如，比较 DLPFC-151673 和 DLPFC-151674 的 MOBP 空间表达。可以替换基因名，再点击「开始分析」。</p></li>
   <li><h3>核对结果和原始表格</h3><p>结果页会列出调用的工具、中文解释和可下载文件。任务运行时可以离开页面，稍后从「分析记录」继续查看。</p></li>
  </ol>
  <details><summary>能使用自己的数据吗？</summary><p>点击「上传数据」选择原始整数计数矩阵。每行一个基因，每列一个样本。可直接查看样本质控或单基因表达，差异分析还需要指定处理组、对照组并确认独立重复。上传数据不支持 GO 富集。</p></details>
  <details><summary>问题和结果会发往云端吗？</summary><p>默认使用本地规则匹配工具。仅在部署者配置密钥并明确选择 DuMate 时才发送问题和工具输出，上传矩阵始终在本机处理。数据由本机分析程序计算，问题和结果保存在此项目的 .bioagent/web 目录。无需 API Key。通过「问题反馈」发邮件时，只会包含你在反馈表单填写的内容。</p></details>
  <details><summary>如何查询公开数据库？</summary><p>选择「外部数据库」中的 NCBI Gene 或 UniProtKB，选择物种，输入英文名称或编号。点击「查询」可查看前 10 条记录，展开详情或下载 CSV、JSON。在 NCBI 卡片中选择 GEO、SRA 或 PubMed，勾选记录即可下载或交给 BioAgent 分析。请勿输入私密信息。</p></details>
  <details><summary>如何修改问题或补充信息？</summary><p>可以在结果页点击「修改问题」。设计需求缺少条件时，在「补充信息」框中回复。本地模式仅支持工具库中列出的任务，模型预测仍需实验验证。</p></details>
  <button class="primary" data-prompt="spatial_compare">试试跨切片比较 ${icon('arrow')}</button>`);
let offset=0;
const order=[5,11,2,4,10,14,3,7,12,0,15,8,9,13,1,6];
function suggest(){
  $('#suggestions').innerHTML=Array.from({length:3},(_,i)=>{
    const t=all[order[(offset+i)%order.length]];
    return '<button class="row" data-prompt="'+t.id+'"><span class="tag">'+groups[t.i].name+'</span><span>'+esc(t.q)+'</span>'+icon('arrow')+'</button>';
  }).join('');
  offset=(offset+3)%order.length;
}
suggest();
$('#shuffle').onclick=suggest;
function library(){
  const visible=currentModule?[currentModule]:modules;
  const query=$('#search').value.toLowerCase().trim();
  $('#modules').innerHTML=[{name:'全部工具',tools:all,key:''},...modules].map(m=>
    '<a href="#tools'+(m.key?'/'+m.key:'')+'" '+((currentModule?.key||'')===m.key?'aria-current="page"':'')+'>'+m.name+'<small>'+m.tools.length+'</small></a>').join('');
  $('#filters').hidden=!currentModule;
  $('#filters').innerHTML=currentModule?[-1,...currentModule.indices].map(i=>
    '<button data-filter="'+i+'" aria-pressed="'+(currentGroup===i)+'">'+(i===-1?'全部方向':groups[i].name)+'</button>').join(''):'';
  $('#matches').innerHTML=visible.map(m=>{
    const found=m.tools.filter(t=>(currentGroup===-1||currentGroup===t.i)&&
      [m.name,t.id,t.name,t.q,groups[t.i].name,groups[t.i].data,groups[t.i].desc].join(' ').toLowerCase().includes(query));
    if(!found.length)return '';
    return (currentModule?'':'<h2 class="library-title"><a href="#tools/'+m.key+'">'+m.name+icon('arrow')+'</a></h2>')+
      '<div class="list">'+found.map(t=>row(t,true)).join('')+'</div>';
  }).join('')||'<div class="empty list">没有匹配的工具。<button data-clear>清除筛选</button></div>';
}
$('#search').oninput=library;
document.addEventListener('click',e=>{
  const b=e.target.closest('button');
  if(!b)return;
  const data=b.dataset;
  if('category' in data)category(+data.category);
  if('upload' in data)chooseMatrix();
  if(data.prompt)publicPrompt(lookup(data.prompt).q);
  if('filter' in data){currentGroup=+data.filter;library();$('#filters [aria-pressed=true]').focus({preventScroll:true});}
  if('clear' in data){currentGroup=-1;$('#search').value='';library();}
});
async function request(path,options){
  let response;
  try{response=await fetch('api/'+path,options);}
  catch{throw Error('无法连接本地服务，请先打开「启动BioAgent.command」。');}
  const data=await response.json();
  if(!response.ok)throw Error(data.error||'请求失败，请重试。');
  return data;
}
let cloudEnabled=false;
if(!preview)request('cloud').then(config=>{
  cloudEnabled=config.enabled;
  $('#cloudOption').hidden=!cloudEnabled;
}).catch(()=>{});
async function ask(q,parent=null){
  if(sending)return;
  if(preview){window.scrollTo(0,0);toast('请通过「启动BioAgent.command」打开本地工作台。');return;}
  if(!q.trim())return toast('先输入研究问题，或选择一个示例。');
  const cloud=cloudEnabled && !parent && !activeData && $('#cloudCheck').checked;
  if(cloud && !confirm('将本次问题和工具输出发送给 DuMate，消耗本机配置账号的额度。请确认仅包含公开信息。'))return;
  $('#cloudCheck').checked=false;
  const version=pageVersion;
  sending=true;
  const submit=document.querySelector('main section:not([hidden]) button[type=submit]');
  if(submit)submit.disabled=true;
  try{
    const data=await request('ask',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({question:q.trim(),parent,cloud,...(parent?{}:uploadArgs())})});
    if(version===pageVersion){
      if(data.upload)setSource(data.upload);
      if(!parent)question.value='';
      location.hash='result/'+data.id;
    }
  }catch(e){toast(e.message);}
  finally{sending=false;if(submit)submit.disabled=false;}
}
$('#composer').onsubmit=e=>{e.preventDefault();ask(question.value);};
document.addEventListener('keydown',e=>{
  if(e.target.tagName==='TEXTAREA' && e.key==='Enter' && !e.isComposing && (e.ctrlKey||e.metaKey)){
    e.preventDefault();e.target.form.requestSubmit();
  }
});
function sampleTable(samples){
  const cols=['sample','condition','library_type','gene_count_sum','detected_genes'];
  return '<div class="scroll"><table><thead><tr><th>样本</th><th>组别</th><th>文库类型</th><th>计数和</th><th>检出基因</th></tr></thead><tbody>'+
    samples.map(r=>'<tr>'+cols.map(k=>'<td>'+esc(r[k].toLocaleString('zh-CN'))+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';
}
function renderJob(j){
  const t=lookup(j.tool), running=j.status==='running', follow=j.status==='needs_input';
  const base='api/jobs/'+j.id+'/';
  const back='<a class="back" href="#history">'+icon('back')+' 分析记录</a>';
  const header='<article class="paper"><div class="metadata"><span class="tag">'+statuses[j.status]+'</span>'+date(j.time)+'</div><h1>'+esc([...(j.context||[]),j.question].join(' '))+'</h1>'+
    (j.upload?'<div class="metadata"><span class="tag">我的数据</span>'+esc(j.upload.name)+' · '+j.upload.samples.length+' 个样本 · '+(t?.name||'RNA-seq')+'</div>':t?'<div class="metadata">'+t.name+' · '+groups[t.i].data+'</div>':'');
  if(running){
    $('#result').innerHTML=back+header+'<div class="busy" role="status">正在本机匹配工具并计算结果，可从分析记录回来查看。</div><a class="link" href="#home">返回工作台</a></article>';
    return;
  }
  const parts=j.answer.split('\n\n');
  const body=j.samples?'<p>'+esc(parts[0])+'</p>'+sampleTable(j.samples)+'<p class="dim">'+esc(parts.at(-1))+'</p>':
    j.answer.split('\n').filter(Boolean).map(line=>'<p>'+esc(line)+'</p>').join('');
  const plots=j.files.filter(f=>f.endsWith('.png')).map(f=>'<a href="'+base+f+'" target="_blank" rel="noopener"><img class="plot" src="'+base+f+'" alt="'+esc(t?.name||'分析')+'结果图"></a>').join('');
  const downloads=j.files.length?'<h2>结果文件</h2><div class="list">'+j.files.map(f=>'<a class="file" download="'+f+'" href="'+base+f+'">'+icon('file')+esc(f)+icon('download')+'</a>').join('')+'</div>':'';
  const next=follow?'<form id="follow"><h2>补充信息</h2><textarea required maxlength="1500" aria-label="补充信息" placeholder="例如，最多改两处，给我三个候选。"></textarea><button type="submit" class="primary">继续分析 '+icon('arrow')+'</button></form>':'';
  const heading={done:'结果解读',clarify:'请进一步说明问题',needs_input:'需要补充条件',error:'分析未完成'}[j.status];
  $('#result').innerHTML=back+header+'<h2>'+heading+'</h2>'+body+(j.upload?privateResults(j):'')+plots+next+downloads+
    '<div class="actions">'+(j.upload?'<button id="regroup">编辑分组</button>':'')+'<button id="edit">'+icon('back')+'修改问题</button><a class="primary" href="#home">新建分析</a></div></article>';
  $('#result article').insertAdjacentHTML('beforeend','<a class="issue-link" href="#feedback">'+icon('mail')+'对分析结果有疑问？反馈问题</a>');
  if(j.cloud)$('#result article').insertAdjacentHTML('afterbegin','<span class="tag">DuMate · 部署者账号</span>');
  if(j.database){
    $('#edit').textContent='返回外部数据库';
    $('#edit').onclick=()=>{location.hash='databases';};
  }else $('#edit').onclick=()=>{setSource(j.upload||null);fill([...(j.context||[]),j.question].join(' ').slice(0,1500));};
  if(j.upload)$('#regroup').onclick=()=>configure(j.upload,j.question);
  $('#result .primary[href="#home"]').onclick=()=>{question.value='';setSource(j.upload||null);};
  if(follow)$('#follow').onsubmit=e=>{e.preventDefault();ask($('#follow textarea').value,j.id);};
}
async function remotePage(id,version){
  const target=$(id?'#result':'#jobs');
  if(preview){target.innerHTML='<div class="empty">请从本地工作台查看记录。</div>';return;}
  try{
    const data=await request(id?'jobs/'+id:'history');
    if(version!==pageVersion)return;
    if(id)renderJob(data);
    else target.innerHTML=data.map(j=>'<a class="row" href="#result/'+j.id+'"><span><strong>'+esc(j.question)+'</strong><small>'+esc((j.source?j.source+' · ':'')+(j.tool?.startsWith('database_')?'公开数据分析':lookup(j.tool)?.name||'研究问题'))+' · '+date(j.time)+'</small></span><span class="tag">'+statuses[j.status]+'</span>'+icon('arrow')+'</a>').join('')||
      '<div class="empty">还没有分析记录。<button data-prompt="rnaseq_qc">从样本质控开始 →</button></div>';
    if(id?data.status==='running':data.some(j=>j.status==='running'))
      timer=setTimeout(()=>remotePage(id,version),id?900:3000);
  }catch(e){
    if(version===pageVersion){
      target.innerHTML='<div class="empty">'+esc(e.message)+'<button>重试</button></div>';
      target.querySelector('button').onclick=navigate;
    }
  }
}
function navigate(){
  clearTimeout(timer);
  pageVersion++;
  dialog.close();
  const route=location.hash.slice(1);
  const id=route.match(/^result\/([a-f0-9]{32})$/)?.[1];
  currentModule=modules.find(m=>route==='tools/'+m.key)||null;
  currentGroup=-1;
  const page=id?'result':currentModule?'tools':['tools','databases','history','feedback'].includes(route)?route:'home';
  document.querySelectorAll('main>section').forEach(s=>s.hidden=s.id!==page);
  document.querySelectorAll('header nav a').forEach(a=>{
    if(a.hash==='#'+(id?'history':page))a.setAttribute('aria-current','page');
    else a.removeAttribute('aria-current');
  });
  if(page==='tools')library();
  else $('#search').value='';
  if(id||page==='history'){
    $(id?'#result':'#jobs').innerHTML='<div class="empty">正在读取…</div>';
    remotePage(id,pageVersion);
  }
  window.scrollTo(0,0);
}
$('#reload').onclick=navigate;
window.addEventListener('hashchange',navigate);
navigate();

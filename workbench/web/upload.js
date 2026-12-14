'use strict';
// The matrix stays in this page until a job is submitted. Subsequent jobs use its local ID.
let activeData=null;
const postData=(path,data)=>request(path,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(data)});
const roleNames={control:'对照组',treated:'处理组','':'未分组'};
const prompts=m=>[
  ['样本质控','汇总各样本的文库大小和检出基因数。'],
  ['单基因表达','查看“'+m.preview[0][0]+'”在各样本中的表达和 CPM。'],
  ['差异表达','处理组相对对照组有哪些显著差异表达基因？FDR < 0.05。']
];
function setSource(m){
  activeData=m;
  $('#source').hidden=!m;
  $('#uploadBtn').hidden=!!m;
  $('#sourceName').textContent=m?m.name+' · '+m.samples.length+' 个样本':'';
  question.placeholder=m?'例如，汇总各样本的文库大小和检出基因数…':'例如，比较两张脑组织切片中 MOBP 的空间表达…';
  if(m){
    const roles=Object.values(m.conditions);
    $('#sourceRoles').textContent=roles.includes('')?'设置分组':('对照 '+roles.filter(v=>v==='control').length+' / 处理 '+roles.filter(v=>v==='treated').length);
  }
}
function uploadArgs(){
  const m=activeData;
  if(!m)return {};
  return {upload:{...(m.id?{id:m.id}:{name:m.name,text:m.text}),conditions:m.conditions,independent:m.independent}};
}
function uploadPrompts(){
  showModal('<h2 id="modalTitle">用自己的数据提问</h2><p class="dim">'+esc(activeData.name)+' · 点击填入问题</p><div class="list">'+
    prompts(activeData).map(([name,q],i)=>'<button class="row" data-local="'+i+'"><span><strong>'+name+'</strong><small>'+esc(q)+'</small></span>'+icon('arrow')+'</button>').join('')+'</div>');
  $('#modal').querySelectorAll('[data-local]').forEach(b=>b.onclick=()=>fill(prompts(activeData)[+b.dataset.local][1]));
}
function publicPrompt(q){
  if(!activeData)return fill(q);
  showModal('<h2 id="modalTitle">切换到公开示例？</h2><p class="dim">这个问题使用公开数据。切换后将移除当前选择的 '+esc(activeData.name)+'，已提交的分析记录会保留。</p><div class="actions"><button id="stay">继续用我的数据</button><button class="primary" id="switch">切换到公开示例</button></div>');
  $('#stay').onclick=uploadPrompts;
  $('#switch').onclick=()=>{setSource(null);fill(q);};
}
function simpleTable(labels, rows){
  return '<div class="scroll"><table><thead><tr>'+labels.map(s=>'<th>'+esc(s)+'</th>').join('')+'</tr></thead><tbody>'+
    rows.map(row=>'<tr>'+row.map(x=>'<td>'+esc(x??'—')+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';
}
function privateResults(j){
  let html='';
  if(j.metrics)html+='<div class="metrics">'+j.metrics.map(([name,n])=>'<div><strong>'+Number(n).toLocaleString()+'</strong><span>'+esc(name)+'</span></div>').join('')+'</div>';
  if(j.qc)html+='<h2>逐样本质控</h2>'+simpleTable(['样本','组别','计数和','检出基因','零计数比例'],j.qc.map(x=>[x.sample,x.condition,x.gene_count_sum.toLocaleString(),x.detected_genes.toLocaleString(),x.zero_percent+'%']));
  if(j.expression)html+='<h2>各样本表达</h2>'+simpleTable(['样本','组别','原始计数','CPM'],j.expression.map(x=>[x.sample,x.condition,x.count,x.cpm]));
  if(j.top)html+='<h2>按调整 P 值排序的前 '+j.top.length+' 个基因</h2>'+simpleTable(['基因 ID','log2FC','标准误','P 值','调整 P 值'],j.top.map(x=>[x.gene_id,...[x.log2FoldChange,x.lfcSE,x.pvalue,x.padj].map(n=>n==null?'—':n.toPrecision(4))]));
  return html;
}
async function readUTF8(file, limit){
  if(file.size>limit*1024*1024)throw Error('文件超过 '+limit+' MB 上限。');
  if(!/\.(csv|txt|tsv)$/i.test(file.name))throw Error('请选择 CSV、TSV 或 TXT 文件。');
  try{return new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(await file.arrayBuffer());}
  catch{throw Error('文件读取失败，请另存为 UTF-8 编码的文本文件。');}
}
function configure(m,revised=null,exampleGroups=null){
  const counts=Object.assign(Object.create(null),m.conditions);
  const independent=m.independent;
  const input='<input type="file" id="groupFile" accept=".csv,.tsv,.txt" hidden>';
  showModal(`<div class="setup">
    <h2 id="modalTitle">确认 RNA-seq 数据</h2>
    <div class="picked">${icon('file')}<div><strong>${esc(m.name)}</strong><div>${m.genes.toLocaleString()} 个基因 · ${m.samples.length} 个样本</div></div><button id="replaceFile">更换</button></div>
    <details><summary>预览前 ${m.preview.length} 个基因${m.samples.length>5?' · 前 5 个样本':''}</summary>
      ${simpleTable(['gene_id',...m.samples.slice(0,5)],m.preview)}</details>
    <div class="groupHead"><h3>样本分组</h3><button id="importGroups">${icon('file')}导入分组表</button>${input}</div>
    <p class="muted">质控与单基因查询可跳过分组。差异表达按处理组相对对照组计算，每组至少 2 个独立生物学重复。</p>
    <div id="groupError" role="alert" hidden></div>
    <div id="mapping"></div>
    <div class="groupRows">${m.samples.map((s,i)=>`<label><span>${esc(s)}</span><select data-index="${i}" aria-label="${esc(s)} 分组">${Object.entries(roleNames).reverse().map(([r,n])=>'<option value="'+r+'" '+(counts[s]===r?'selected':'')+'>'+n+'</option>').join('')}</select></label>`).join('')}</div>
    <div class="groupHead"><span id="roleSummary"></span><button id="swap">交换两组</button></div>
    <label class="check"><input type="checkbox" id="independent" ${independent?'checked':''}><span>用于差异分析时，我确认样本为独立生物学重复，无配对或需校正的批次。</span></label>
    <div class="actions"><a class="link" href="groups-example.csv" download>下载分组模板</a><button id="apply" class="primary">使用此数据 ${icon('arrow')}</button></div></div>`);
  const selections=[...document.querySelectorAll('.groupRows select')];
  const root=$('.setup');
  function summary(reset=false){
    const roles=Object.values(counts);
    if(reset)$('#independent').checked=false;
    $('#roleSummary').textContent=['control','treated',''].map(r=>roleNames[r]+' '+roles.filter(x=>x===r).length).join(' · ');
    $('#swap').disabled=roles.every(r=>!r);
    selections.forEach((el,i)=>el.value=counts[m.samples[i]]);
  }
  function swap(){
    for(const s of m.samples)if(counts[s])counts[s]=counts[s]==='control'?'treated':'control';
    summary(true);
  }
  summary();
  $('#replaceFile').onclick=chooseMatrix;
  $('#swap').onclick=()=>{swap();if($('#reference'))$('#reference').selectedIndex=3-$('#reference').selectedIndex;};
  selections.forEach((el,i)=>el.onchange=()=>{counts[m.samples[i]]=el.value;$('#mapping').replaceChildren();summary(true);});
  $('#importGroups').onclick=()=>$('#groupFile').click();
  $('#groupFile').onchange=event=>{
    const file=event.target.files[0];
    if(file)importGroups(file);
    event.target.value='';
  };
  async function importGroups(file){
    $('#groupError').hidden=true;
    $('#apply').disabled=$('#importGroups').disabled=true;
    try{
      const labels=await postData('groups',{text:await readUTF8(file,1),samples:m.samples});
      if(!root.isConnected)return;
      const choices=[...new Set(labels)];
      const preferred=choices.find(s=>/^(control|ctrl|untreated|对照组?)$/i.test(s));
      $('#mapping').innerHTML='<label>指定对照组 <select id="reference"><option value="">请选择组名</option>'+choices.map((v,i)=>'<option value="'+i+'">'+esc(v)+'</option>').join('')+'</select></label>';
      const select=$('#reference');
      select.onchange=()=>{
        m.samples.forEach((s,i)=>counts[s]=select.value===''?'':labels[i]===choices[+select.value]?'control':'treated');
        summary(true);
      };
      select.selectedIndex=preferred?choices.indexOf(preferred)+1:0;
      select.onchange();
    }catch(e){
      if(root.isConnected){$('#independent').checked=false;$('#groupError').textContent=e.message;$('#groupError').hidden=false;}
    }finally{if(root.isConnected)$('#apply').disabled=$('#importGroups').disabled=false;}
  }
  if(exampleGroups)importGroups(exampleGroups);
  $('#apply').onclick=()=>{
    const changed=m.sha256!==activeData?.sha256;
    setSource({...m,conditions:{...counts},independent:$('#independent').checked});
    const existing=question.value.trim();
    fill(revised??((!changed||!all.some(t=>t.q===existing))?existing:''));
    if(!question.value)question.placeholder=prompts(m)[0][1];
  };
}
function chooseMatrix(){
  if(preview){dialog.close();return toast('请启动本地工作台后上传。');}
  showModal(`<div class="upload-box">
    <h2 id="modalTitle">上传 RNA-seq 数据</h2>
    <p class="dim">选择 bulk RNA-seq 的基因原始计数矩阵。</p>
    <input type="file" hidden id="matrixFile" accept=".csv,.tsv,.txt">
    <button id="dropMatrix"><span>${icon('upload')}</span><strong>点击选择文件，或拖放至此</strong><small>CSV / TSV / TXT · UTF-8 · 最大 32 MB</small></button>
    <button id="loadDemo" class="demoLink">试用模拟数据 · 600 个基因和 6 个样本 ${icon('arrow')}</button>
    <div id="loadError" role="alert" hidden></div>
    <div class="groupHead"><h3>矩阵格式</h3><a href="counts-example.csv" download>下载模拟计数矩阵 ${icon('download')}</a></div>
    <p class="muted">第一列为基因 ID，其余每列一个样本。只接受非负整数计数，不支持 FASTQ、TPM 或 FPKM。</p>
    ${simpleTable(['gene_id','C1','C2','C3','T1','T2','T3'],[['Gene001',747,642,599,2139,3575,3455],['Gene002',164,164,222,729,598,948]])}
    <p class="muted">差异表达可在下一步手动分组或<a class="link" href="groups-example.csv" download>下载分组模板</a>。</p>
    <p class="privacy">仅在本机处理。提交分析后，矩阵、问题和结果保存在项目目录，请使用去标识化的样本名。</p>
  </div>`);
  const drop=$('#dropMatrix'), field=$('#matrixFile');
  const load=async (file,groups=null)=>{
    if(!file||drop.disabled)return;
    $('#loadError').hidden=true;
    drop.disabled=true;
    drop.querySelector('strong').textContent='正在校验文件…';
    try{
      const text=await readUTF8(file,32);
      const meta=await postData('inspect',{name:file.name,text});
      if(drop.isConnected&&dialog.open)configure({...meta,text,conditions:Object.fromEntries(meta.samples.map(s=>[s,''])),independent:false},null,groups);
    }catch(e){
      if(!drop.isConnected)return;
      $('#loadError').textContent=e.message;
      $('#loadError').hidden=false;
      drop.disabled=false;
      drop.querySelector('strong').textContent='重新选择文件';
    }
  };
  $('#loadDemo').onclick=async event=>{
    const button=event.currentTarget;
    button.disabled=true;
    try{
      const files=await Promise.all(['counts-example.csv','groups-example.csv'].map(async name=>{
        const res=await fetch(name);
        if(!res.ok)throw Error('无法读取模拟数据。');
        return new File([await res.blob()],name);
      }));
      if(drop.isConnected&&dialog.open)await load(...files);
    }catch{
      if(drop.isConnected){$('#loadError').textContent='无法加载模拟数据，请检查本地服务。';$('#loadError').hidden=false;}
    }finally{button.disabled=false;}
  };
  drop.onclick=()=>field.click();
  field.onchange=()=>{load(field.files[0]);field.value='';};
  drop.ondragover=e=>{e.preventDefault();drop.classList.add('over');};
  drop.ondragleave=()=>drop.classList.remove('over');
  drop.ondrop=e=>{e.preventDefault();drop.classList.remove('over');load(e.dataTransfer.files[0]);};
}
$('#uploadBtn').onclick=chooseMatrix;
$('#sourceEdit').onclick=()=>configure(activeData);
$('#detach').onclick=()=>{setSource(null);question.value='';question.focus();};

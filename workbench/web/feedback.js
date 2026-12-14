'use strict';
(()=>{
  const form=$('#feedbackForm'), fields=$('#feedbackFields'), message=$('#feedbackMessage');
  const status=$('#feedbackStatus'), submit=$('#sendFeedback'), contact=$('#feedbackContact');
  const copy=$('#copyFeedback'), address=$('#copyRecipient'), fallback=$('#feedbackFallback');
  let config, busy=false;
  const hint=()=>config?.direct?'确认后，反馈将直接发送至收件箱。':'预览后，在邮件应用中点击「发送」完成反馈。';
  function update(){
    $('#feedbackCount').textContent=message.value.length+' / 600';
    status.textContent=hint();
    message.setCustomValidity('');
    fallback.value='';
    fallback.hidden=true;
  }
  async function load(){
    if(config||$('#feedback').hidden||busy)return;
    if(preview){status.textContent='请打开本地工作台使用反馈功能。';return;}
    busy=true;
    try{
      config=await request('feedback');
      if(!config.recipient){
        form.innerHTML='<h2>反馈问题</h2><p>此部署未设置反馈邮箱。可以在 GitHub 报告问题。公开内容请去除隐私、原始数据、密钥与日志中的个人路径。</p><a class="primary" target="_blank" rel="noopener noreferrer" href="https://github.com/Juncheng-Muk/biology-agent/issues/new">打开 GitHub Issues</a>';
        $('.feedback-aside').hidden=true;
        return;
      }
      $('#feedbackKinds').innerHTML=config.kinds.map((kind,i)=>
        '<label><input type="radio" name="kind" value="'+esc(kind)+'" '+(!i?'checked':'')+'><span>'+esc(kind)+'</span></label>').join('');
      $('#feedbackArea').replaceChildren(...config.areas.map(area=>new Option(area,area)));
      $('#feedbackRecipient').textContent=config.recipient;
      if(config.direct)$('#mailHint').textContent='邮件由工作台的发信服务转交。需要回复时，请留下可联系的邮箱。';
      $('#feedbackAction').textContent='预览邮件';
      fields.disabled=submit.disabled=copy.disabled=address.disabled=false;
      update();
    }catch{
      config=null;
      status.innerHTML='无法读取收件信息。<button type="button" class="link">重试</button>';
      status.querySelector('button').onclick=load;
    }finally{busy=false;}
  }
  function draft(){
    message.setCustomValidity(message.value.trim()?'':'请填写问题描述。');
    if(!form.reportValidity())return;
    const data=Object.fromEntries(new FormData(form));
    data.message=data.message.trim();
    data.contact=data.contact.trim();
    const subject='[BioAgent] '+data.kind+' · '+data.area;
    const body=data.message+(data.contact?'\n\n回复邮箱  '+data.contact:'');
    return {data,subject,body};
  }
  async function copyText(value,label){
    try{
      await navigator.clipboard.writeText(value);
      status.textContent=label+'已复制。';
    }catch{
      fallback.hidden=false;
      fallback.value=value;
      fallback.focus();
      fallback.select();
      status.textContent='请手动复制下方已选中的文字。';
    }
  }
  address.onclick=()=>copyText(config.recipient,'收件地址');
  copy.onclick=()=>{
    const mail=draft();
    if(mail)copyText(mail.subject+'\n\n'+mail.body,'邮件内容');
  };
  async function deliver(data){
    if(busy)return;
    busy=true;
    dialog.close();
    fields.disabled=submit.disabled=copy.disabled=true;
    status.textContent='正在提交给邮件服务…';
    try{
      const result=await postData('feedback',data);
      if(!result.accepted)throw Error('未确认发送状态，请先核实。');
      form.reset();
      update();
      status.textContent='邮件服务已接受反馈。感谢你的帮助！';
    }catch(e){
      status.textContent=e.message;
    }finally{
      busy=false;
      fields.disabled=submit.disabled=copy.disabled=false;
    }
  }
  form.oninput=update;
  form.onsubmit=e=>{
    e.preventDefault();
    if(!config||busy)return;
    const mail=draft();
    if(!mail)return;
    showModal(`<h2 id="modalTitle">预览反馈邮件</h2>
      <p class="dim">收件人　${esc(config.recipient)}</p>
      <div class="mail-preview"><strong>${esc(mail.subject)}</strong><p>${esc(mail.body)}</p></div>
      <p class="dim">${config.direct?'点击下方按钮后，工作台会将以上内容交给邮件服务。':'请在打开的邮件应用中核对内容并点击「发送」。'}</p>
      <div class="actions"><button type="button" id="reviseMail">返回修改</button>
        ${config.direct?'<button type="button" class="primary" id="deliverMail">确认发送 '+icon('send')+'</button>':'<a class="primary" id="openMail">打开邮件应用 '+icon('mail')+'</a>'}
      </div>`);
    $('#reviseMail').onclick=()=>dialog.close();
    if(config.direct){
      $('#deliverMail').onclick=()=>deliver(mail.data);
    }else{
      const link=$('#openMail');
      link.href='mailto:'+config.recipient+'?subject='+encodeURIComponent(mail.subject)+'&body='+encodeURIComponent(mail.body.replace(/\n/g,'\r\n'));
      link.onclick=()=>{
        dialog.close();
        status.textContent='请在邮件应用中完成发送。如未打开，请复制内容和收件地址后手动发信。';
      };
    }
  };
  window.addEventListener('hashchange',load);
  load();
})();

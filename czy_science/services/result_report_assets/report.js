'use strict';
let active='全部';const cards=[...document.querySelectorAll('.card')];
function filter(){const q=document.querySelector('#search').value.toLowerCase();cards.forEach(c=>c.style.display=(active==='全部'||c.dataset.cat===active)&&c.dataset.name.includes(q)?'':'none');}
document.querySelectorAll('button[data-cat]').forEach(b=>b.onclick=()=>{active=b.dataset.cat;document.querySelectorAll('button[data-cat]').forEach(x=>x.classList.toggle('active',x===b));filter();});
document.querySelector('#search').oninput=filter;
const box=document.querySelector('#lightbox');document.querySelectorAll('.card img').forEach(i=>i.onclick=()=>{box.querySelector('img').src=i.src;box.style.display='flex';});box.onclick=()=>box.style.display='none';document.addEventListener('keydown',e=>{if(e.key==='Escape')box.style.display='none';});

// Role keys stay in this page's memory; no cookies, URLs or storage.
(()=>{const keys=new Map(),frames=[...document.querySelectorAll('iframe.locked-content')];
const send=frame=>{const group=frame.dataset.passwordGroup;if(keys.has(group))frame.contentWindow.postMessage({type:'czy-unlock',group,password:keys.get(group)},'*');};
frames.forEach(frame=>frame.addEventListener('load',()=>send(frame)));
document.querySelectorAll('form[data-unlock-group]').forEach(form=>form.addEventListener('submit',event=>{event.preventDefault();const input=form.querySelector('input'),group=form.dataset.unlockGroup;keys.set(group,input.value);input.value='';frames.filter(frame=>frame.dataset.passwordGroup===group).forEach(send);document.querySelector('#group-status').textContent='已向对应内容提交密码；密码正确时自动显示，错误时在对应内容中提示。';}));
window.addEventListener('message',event=>{if(event.data?.type!=='czy-report-height')return;const frame=frames.find(frame=>frame.contentWindow===event.source);if(frame&&Number.isFinite(event.data.height))frame.style.height=Math.max(120,Math.min(16000,event.data.height+8))+'px';});
document.querySelector('#lock-groups')?.addEventListener('click',()=>{keys.clear();frames.forEach(frame=>frame.contentWindow.postMessage({type:'czy-lock'},'*'));document.querySelector('#group-status').textContent='已重新锁定本页受保护内容';});window.addEventListener('pagehide',()=>keys.clear());})();


(()=>{
const root=document.getElementById('plastizyme-inside');
const $=s=>root.querySelector(s),all=s=>Array.from(root.querySelectorAll(s));
let resetCopy=0;
for(const b of all('.p-toggle')){
 const p=$('#'+b.getAttribute('aria-controls'));
 b.addEventListener('click',()=>{
  p.hidden=!p.hidden;
  b.setAttribute('aria-expanded',String(!p.hidden));
 });
}
root.addEventListener('keydown',ev=>{
 if(ev.key!=='Escape')return;
 const area=root.querySelector('.p-content:not([hidden])');
 const open=[...area.querySelectorAll('.p-toggle[aria-expanded=true]')];
 const close=open.includes(ev.target)?ev.target:open.at(-1);
 if(close){ev.preventDefault();close.click();close.focus({preventScroll:true});}
});
function resetButton(){
 clearTimeout(resetCopy);
 $('.p-copy').textContent='Copy';
 $('.p-copy').setAttribute('aria-label','Copy email address');
 $('.p-footer [role="status"]').textContent='';
}
$('.p-copy').addEventListener('click',async()=>{
 const el=$('.p-address'),button=$('.p-copy'),addr=el.textContent;
 let done=false;
 try{if(navigator.clipboard&&navigator.clipboard.writeText){await navigator.clipboard.writeText(addr);done=true;}}catch{}
 if(!done){
  const selection=window.getSelection(),range=document.createRange();
  range.selectNodeContents(el);
  if(selection){selection.removeAllRanges();selection.addRange(range);}
  try{done=document.execCommand('copy')===true;}catch{}
  if(done&&selection)selection.removeAllRanges();
 }
 button.textContent=done?'Copied':'Selected';
 button.setAttribute('aria-label',done?'Copied email address':'Selected email address for copying');
 $('.p-footer [role="status"]').textContent=done?'Email address copied.':'Email address selected. Use Copy on your device.';
 clearTimeout(resetCopy);
 resetCopy=setTimeout(resetButton,3000);
});
// Preserve previously shared page fragments, including family and research links.
function restoreSection(){
 const hash=location.hash.slice(1).toLowerCase();
 const sections={about:'p-study',product:'p-work',research:'p-work',faq:'p-faq',tuition:'p-families','sample-title':'p-results'};
 const target=sections[hash];
 if(!target)return;
 const button=root.querySelector('[aria-controls="'+target+'"]');
 if(!button)return;
 if(button.getAttribute('aria-expanded')!=='true')button.click();
 requestAnimationFrame(()=>button.scrollIntoView({block:'start'}));
}
window.addEventListener('hashchange',restoreSection);
restoreSection();
})();

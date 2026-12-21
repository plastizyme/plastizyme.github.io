
(()=>{
const root=document.getElementById('plastizyme-inside');
const $=s=>root.querySelector(s),all=s=>Array.from(root.querySelectorAll(s));
const canvas=$('.glass'), slider=$('.p-scrub');
const research = !!$('.is-home');
let frame=0,lastSize='',resetCopy=0;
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
function plate(){
 const W=canvas.clientWidth,H=canvas.clientHeight;
 if(!W||!H)return;
 const mobile=W<=625;
 const dpr=Math.min(3,Math.max(2,window.devicePixelRatio||1),3200/W);
 const w=Math.round(W*dpr),h=Math.round(H*dpr);
 canvas.width=w;canvas.height=h;
 const ctx=canvas.getContext('2d',{willReadFrequently:true});
 const {sin,cos,PI,abs,pow,min,max,floor,sqrt,exp}=Math;
 const pi2=PI*2,ang=(research?(mobile?-43:-18):(mobile?56:42))*PI/180,sa=sin(ang),ca=cos(ang),ct=cos(.49),st=sin(.49);
 const x0=research?(mobile?w*.736:w*.84):(mobile?w*.262:w*.635), y0=research?(mobile?h*.288:h*.21):(mobile?h*.492:h*.25);
 const sc=research?(mobile?min(w*.0138,h*.0238):min(w*.0071,h*.0178)):(mobile?min(w*.0103,h*.0195):min(w*.00755,h*.0185));
 const ink=getComputedStyle(canvas).getPropertyValue('--ocean').trim(),light='#ffffff';
 const N=112;
 const inkScale=Math.max(.68,Math.min(1,sc/(dpr*6.7)));
 const parallels=Math.round(193*inkScale);
 const rings=Math.round(125*inkScale);
 ctx.lineJoin="round";ctx.lineCap="round";
 function pt(t,r,a) {
   const x=cos(a)*r,y=t*ct+sin(a)*r*st;
   return [x0+sc*(ca*x+sa*y),y0+sc*(-sa*x+ca*y)];
 }
 const radius=t=>{
   if(t<=20)return 12.55;
   const u=min(1,(t-20)/45);
   let r=12.55+20.45*(u*u*(3-2*u));
   if(t>66) r-=1.28*exp(-pow((t-69)/1.13,2))+1.48*exp(-pow((t-81)/1.2,2))+1.5*exp(-pow((t-93)/1.3,2));
   return r;
 };
 function rad(t,a){
  let r=radius(t);
  const arch=sin(PI*max(0,min(1,(t-24)/40)));
  r-=1.45*arch*arch*pow(.5+.5*cos(11*a+t*.33),6);
  return r;
 }
 function pen(col,thick,alpha=1){
  ctx.strokeStyle=col;ctx.lineWidth=thick*dpr;ctx.globalAlpha=alpha;
 }
 function poly(pts,fill=false,closed=false){
  ctx.beginPath();ctx.moveTo(...pts[0]);
  for(let j=1;j<pts.length;j++)ctx.lineTo(...pts[j]);
  if(closed)ctx.closePath();
  if(fill){ctx.fillStyle=fill;ctx.fill();}
  ctx.stroke();
 }
 function ring(t,r,thick,alpha,fill=false,start=0,end=pi2){
  pen(light,thick,alpha);
  let pts=[];
  for(let i=0;i<=N;i++)pts.push(pt(t,r,start+(end-start)*i/N));
  poly(pts,fill,!!fill);
 }
 function tube(t,r,t2,r2,shade){
  pen(ink,.65,1);
  let pts=[];
  for(let i=0;i<=N/2;i++)pts.push(pt(t,r,PI+i*pi2/N));
  for(let i=0;i<=N/2;i++)pts.push(pt(t2,r2,i*pi2/N));
  poly(pts,ink,true);
  if(shade)for(let i=1;i<108;i++){
   let a=i*PI/108;
   const v=.09+.48*sq(cos(a*2-.3))+.18*sq(cos(a*7+.4));
   pen(light,.55,v);
   poly([pt(t,r,a),pt(t2,r2,a)]);
  }
  ring(t2,r2,1,.94,false,0,PI);
  ring(t,r,1.15,.95);
  pen(light,.98,.93);for(let a of [0,PI])poly([pt(t,r,a),pt(t2,r2,a)]);
 }
 const sq=x=>x*x;
 const profile=[];
 for(let i=0;i<=130;i++)profile.push(17+i*.62);
 for(let j=0;j<=rings;j++){
  const t=17+80*j/rings;
  let pts=[];
  for(let i=0;i<=N/2;i++){
   const a=i*2*PI/N;pts.push(pt(t,rad(t,a),a));
  }
  let density=.35+.18*sq(cos(t*.22));
  if(t>66) density=.60;
  pen(light,.58,density);poly(pts);
 }
 for(let j=0;j<=parallels;j++){
  let a=j*PI/parallels,pts=[];
  for(let t of profile){
   let aa=a+.035*sin(t*.13+1)*sin(a);
   pts.push(pt(t,rad(t,aa),aa));
  }
  let k=.08+.17*pow(abs(cos(2*a+1)),4)+.63*pow(abs(cos(4*a-.62)),32)+.20*sq(cos(7*a-.23));
  if(j===0||j===parallels){pen(light,1.25,.99);}
  else pen(light,.62,k);
  poly(pts);
 }
 for(let j=0;j<6;j++){
   const a0=pi2*j/11-41*.33/11+pi2*2/11;
   for(let k of [-.062,0,.062]){
    const segment=[];
    for(let t of profile){
     if(t<28||t>61)continue;
     const a=a0-(t-41)*.33/11+k;
     if(a>=0&&a<=PI)segment.push(pt(t,rad(t,a),a));
    }
    if(segment.length){pen(light,.64,k===0?.24:.5);poly(segment);}
   }
 }
 for(let t of [66,68.3,69.6,70.6,78.9,80.3,81.6,82.5,90.7,92.6,93.6,94.7])ring(t,radius(t),.95,.95,false,0,PI);
 function flange(t,r,depth){
   tube(t,r,t+depth,r-.12,true);
   ring(t,r,1.1,1,ink);
   for(let i=.25;i<r-12.4;i+=.33)ring(t,r-i,.48,.64);
 }
 flange(16.2,16.4,1.08);
 tube(0,12.55,16.2,12.55,true);
 flange(12.4,13.79,1.38);
 tube(0,12.55,12.4,12.55,true);
 for(let i=1;i<=20;i++)ring(i*.6,12.55,.45,.42,false,0,PI);
 for(let j=2;j>=0;j--){
  const t=10.5-(2-j)*3.45;
  let p1=[],p2=[],p3=[];
  for(let i=0;i<=110;i++){
   const a=PI*i/110,tt=t-1.7+3.45*i/110;
   p1.push(pt(tt,12.55,a));p2.push(pt(tt+.34,13.84,a));p3.push(pt(tt+1.01,13.80,a));
  }
  pen(light,.72,.96);poly(p1.concat([...p2].reverse()),ink,true);
  pen(light,.9,.99);poly(p2.concat([...p3].reverse()),ink,true);
 }
 tube(-.18,12.55,1.1,12.55,true);
 ring(-.2,12.55,1.15,1,ink);
 for(let j=1;j<=6;j++)ring(-.2,12.58-j*.28,.6,.8);
 ring(-.2,10.82,.7,1,ink);
 const hole=[];
 for(let j=0;j<=N;j++)hole.push(pt(-.2,10.82,j*pi2/N));
 ctx.save(); ctx.beginPath();for(let p of hole)ctx.lineTo(...p);ctx.closePath();ctx.clip();
 for(let j=0;j<22;j++)ring(j*.52,10.8,.64,(22-j)*.028,false,PI,pi2);
 ctx.restore();ring(-.2,10.82,1.1,.98);
}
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
function renderPage(force=false){
 const dims=[canvas.clientWidth,canvas.clientHeight,root.clientWidth,window.devicePixelRatio,research].join('/');
 if(!force&&lastSize===dims)return;
 lastSize=dims;
 plate();
 
}
function schedule(){
 if(frame)return;
 frame=requestAnimationFrame(()=>{frame=0;renderPage();});
}
if(typeof ResizeObserver==='function'){
 const watch=new ResizeObserver(schedule);watch.observe(canvas);watch.observe(root);
}else window.addEventListener('resize',schedule);
renderPage(true);
if(document.fonts)document.fonts.ready.then(schedule);
})();

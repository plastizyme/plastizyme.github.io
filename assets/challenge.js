(() => {
const root = document.getElementById('plastizyme-inside');
const $ = s => root.querySelector(s);
const sample=[
 [224,223.7,223.1,221.8,220.2,219.2,217.2,215.8,214,212.6,210.3,208.5,206.2,205,202.9,200.6,199,196.6,194.2,192.3,190.8,188.2,186.3,184.9,183,181.1,179.9,177.5,175.1,173.2,171.9,169.6,168],
 [224,224,223.4,222.4,221.4,219.7,218.8,217.2,216,214.1,212.9,211,209.6,207.5,206.1,204.5,202,200.7,198.5,196.9,195.4,193.3,191.2,189.4,188,186,184.1,182.8,180.5,179,177.2,175.4,174],
 [224,223.2,221.4,219.5,216.9,214.4,211.2,207.7,205,201.4,197.5,194.2,190.3,186.4,183.7,180.6,177,173.6,170.9,167.7,163.5,160.3,157.3,154.7,151,148.4,145,141.1,138,135.6,132.1,129.4,126],
 [224,223.9,223.7,224.3,223.8,223.7,224.1,224.2,224,224.4,224.1,223.9,224.3,223.8,224,224.2,223.8,223.9,223.7,224.2,224,223.9,223.8,223.5,223.9,224,223.6,223.8,223.5,224.1,223.8,223.6,223.7]
];
// Keep the bottle renderer unchanged. On this page the single hotspot opens the model.
const back=$('.explore'), model=$('.p-protein'), notes=$('.notes'), plot=$('.plot');
root.addEventListener('pz-start',()=>{ if($('#p-tools').hidden)back.click() });
back.addEventListener('click',()=>{
 queueMicrotask(()=>{ if($('#p-tools').hidden)model.focus({preventScroll:true}) })
});
root.addEventListener('pz-model-error',()=>{
 $('.lesson').classList.add('unavailable');
 $('#model-load').textContent='The structure could not load. The sample report is available below.';
});
const ns='http://www.w3.org/2000/svg';
function add(container,type,attrs,content){
 const node=document.createElementNS(ns,type);
 for(const [key,value] of Object.entries(attrs))node.setAttribute(key,value);
 if(content!==undefined)node.textContent=content;
 container.append(node);
 return node;
}
const label=(g,x,y,msg,size,fill,anchor='start',weight=400)=>
 add(g,'text',{x,y,fill,'text-anchor':anchor,'font-size':size,'font-weight':weight},msg);
const gray='#516079',blue='#004fbd',ink='#112138';
let printing=false,restoreClosed=false,lastSize='';
function draw(){
 const w=printing?290:plot.clientWidth,h=printing?197:plot.clientHeight;
 if(!w||!h||lastSize===w+','+h)return;
 lastSize=w+','+h;
 plot.classList.remove('in-view');
 plot.replaceChildren();
 plot.setAttribute('viewBox','0 0 '+w+' '+h);
 const fs=w<310?12:w<450?13:w<550?14:16;
 const left=fs*2.2,right=w-fs*7.35,top=fs*1.21,bottom=h-fs*2.2;
 const X=i=>left+i*(right-left)/32,Y=v=>top+(224-v)*(bottom-top)/110;
 const line=(x1,y1,x2,y2,color)=>add(plot,'line',{x1,y1,x2,y2,stroke:color,'stroke-width':1});
 for(const y of [224,200,160,120]){
   line(left,Y(y),right,Y(y),'#d8e1ea');
   label(plot,left-7,Y(y)+fs*.33,y,fs,gray,'end')
 }
 for(let i=0;i<=32;i+=w<330?16:8){
   line(X(i),bottom,X(i),bottom+4,'#92a5b9');
   label(plot,X(i),h-5,i/4+' h',fs,gray,'middle')
 }
 line(left,bottom,right,bottom,'#a8b6c7');
 const traces=add(plot,'g',{class:'traces'}),ends=add(plot,'g',{class:'ends'});
 // Direct labels keep the two trials distinct from the original and no-enzyme reference.
 for(const k of [3,2,0,1]){
  const values=sample[k],tone=k===3?gray:k===2?ink:blue;
  const d=values.map((v,i)=>(i?'L':'M')+X(i).toFixed(2)+' '+Y(v).toFixed(2)).join('');
  add(traces,'path',{d,fill:'none',stroke:tone,'stroke-width':k===3?1.6:2,'stroke-linejoin':'round','stroke-linecap':'round','stroke-dasharray':k===3?'1 5':k===2?'6 4':'none'});
  add(ends,'circle',{cx:right,cy:Y(values[32]),r:3.3,fill:tone,stroke:'white','stroke-width':1});
 }
 for(const [value,tag,result,tone] of [[224,'No enzyme','≈224 µm',gray],[171,'New design','168 & 174 µm',blue],[126,'Original','126 µm',ink]]){
  label(ends,right+10,Y(value)-fs*.11,tag,fs,tone,'start',500);
  label(ends,right+10,Y(value)+fs*1.08,result,fs,tone)
 }
}
draw();
if('ResizeObserver' in window)new ResizeObserver(draw).observe(plot);
else window.addEventListener('resize',draw);
if('IntersectionObserver' in window&&!matchMedia('(prefers-reduced-motion: reduce)').matches){
 const reveal=new IntersectionObserver(entries=>{
  if(entries.some(e=>e.isIntersecting)&&!printing){
   reveal.disconnect();
   plot.classList.add('in-view')
  }
 },{threshold:.28});
 reveal.observe(plot)
}
$('.print-report').addEventListener('click',()=>window.print());
window.addEventListener('beforeprint',()=>{
 if(printing)return;
 restoreClosed=!notes.open;notes.open=true;printing=true;draw();
});
window.addEventListener('afterprint',()=>{
 printing=false;if(restoreClosed)notes.open=false;draw()
});
})();

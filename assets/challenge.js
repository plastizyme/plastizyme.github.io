(() => {
const root = document.getElementById('plastizyme-inside');
const $ = s => root.querySelector(s), slider = $('.p-scrub');
const sample=[
 [224,223.7,223.1,221.8,220.2,219.2,217.2,215.8,214,212.6,210.3,208.5,206.2,205,202.9,200.6,199,196.6,194.2,192.3,190.8,188.2,186.3,184.9,183,181.1,179.9,177.5,175.1,173.2,171.9,169.6,168],
 [224,224,223.4,222.4,221.4,219.7,218.8,217.2,216,214.1,212.9,211,209.6,207.5,206.1,204.5,202,200.7,198.5,196.9,195.4,193.3,191.2,189.4,188,186,184.1,182.8,180.5,179,177.2,175.4,174],
 [224,223.2,221.4,219.5,216.9,214.4,211.2,207.7,205,201.4,197.5,194.2,190.3,186.4,183.7,180.6,177,173.6,170.9,167.7,163.5,160.3,157.3,154.7,151,148.4,145,141.1,138,135.6,132.1,129.4,126],
 [224,223.9,223.7,224.3,223.8,223.7,224.1,224.2,224,224.4,224.1,223.9,224.3,223.8,224,224.2,223.8,223.9,223.7,224.2,224,223.9,223.8,223.5,223.9,224,223.6,223.8,223.5,224.1,223.8,223.6,223.7]
];
const ns='http://www.w3.org/2000/svg';
function draw(parent,tag,attrs,txt){
 const node=document.createElementNS(ns,tag);
 for(const [a,v] of Object.entries(attrs))node.setAttribute(a,v);
 if(txt!=null)node.textContent=txt;
 parent.appendChild(node);
 return node;
}
const chart=$('.p-plot');
const colour={ink:'var(--ink)',blue:'var(--blue)',axis:'var(--axis)',paper:'var(--paper)',fine:'var(--faint)'};
const times=sample[0].map((_,i)=>i/4);
const step=Number(slider.step),tickIndexes=times.map((v,i)=>v%step===0?i:null).filter(x=>x!==null);
const low=Math.floor((Math.min(...sample.flat())-5)/20)*20,high=Math.ceil((Math.max(...sample.flat())+5)/20)*20;
let layout,drag=null;
function chartBase(){

 const w=Math.floor(chart.getBoundingClientRect().width);
 if(w<=100)return;
 const narrow=root.clientWidth<=625, small=w<310;
 const fs=small?12:w>720?15:w>460?14:13;
 const l=small?32:w<490?36:46, r=w-(small?13:17);
 const t=fs+16, b=t+Math.round(narrow?Math.max(106,Math.min(155,w*.354)):Math.max(166,Math.min(234,w*.30)));
 const axis=b+13,h=axis+29;
 const X=i=>l+(r-l)*i/(times.length-1),Y=v=>t+(high-v)/(high-low)*(b-t);
 Object.assign(slider.style,{left:(l-8)+'px',width:(r-l+16)+'px',top:(axis-22)+'px'});
 chart.setAttribute('viewBox','0 0 '+w+' '+h);
 chart.style.height=h+'px';
 chart.replaceChildren();
 const path=(x1,y1,x2,y2,stroke,sw=1)=>draw(chart,'line',{x1,y1,x2,y2,stroke,'stroke-width':sw});
 const txt=(x,y,str,col,anchor='start',size=fs,wt=400)=>draw(chart,'text',{x,y,fill:col,'text-anchor':anchor,'font-size':size,'font-weight':wt},str);
 const label=txt(0,fs,'Estimated thickness (µm)',colour.axis);
 label.setAttribute('class','axis-title');label.setAttribute('data-axis','y');
 let timeCaption=txt(w-1,fs,'',colour.blue,'end',fs,600);
 timeCaption.setAttribute('class','axis-title');timeCaption.setAttribute('data-axis','x');
 const {ink,blue,axis:gray,fine,paper}=colour;
 draw(chart,'rect',{'data-chart-frame':'',x:l-4.5,y:t,width:r-l+9,height:b-t,stroke:fine,'stroke-width':.9,fill:'none'});
 for(let v=low;v<=high;v+=40){
  txt(l-11,Y(v)+fs*.34,v,gray,'end',fs);
  if(v!==low&&v!==high)path(l-4.5,Y(v),r+4.5,Y(v),fine,.85);
 }
 const hourly=new Map();
 for(const i of tickIndexes){
  const x=X(i);
  if(i!==0&&i!==times.length-1)path(x,t,x,b,fine,.8);
  else path(x,t,x,b,fine,.5);
  const tick=txt(x,axis+22,times[i]+' h',gray,'middle',fs);
  hourly.set(i,tick);
 }
 const marks=[blue,blue,ink,gray],patterns=['none','none','7 4','1 4'];
 for(const k of [3,2,1,0]){
  const points=sample[k].map((v,i)=>X(i).toFixed(2)+','+Y(v).toFixed(2)).join(' ');
  draw(chart,'polyline',{points,'stroke-width':narrow?1.95:2.3,fill:'none',stroke:marks[k],'stroke-linecap':'round','stroke-linejoin':'round','stroke-dasharray':patterns[k]});
 }
 const shade=draw(chart,'rect',{x:r,y:t+.6,height:b-t-1.2,width:0,fill:paper,opacity:.28});
 path(l,axis,r,axis,'#7e8ca2',1.6);
 const track=path(l,axis,r,axis,blue,1.7);
 for(const i of tickIndexes)draw(chart,'circle',{cx:X(i),cy:axis,r:2.35,fill:gray});
 const cursor=path(r,t,r,axis,blue,1);
 const dots=[3,2,1,0].map(k=>[k,draw(chart,'circle',{r:narrow?3.45:4,stroke:paper,'stroke-width':1.25,fill:marks[k]})]);
 layout={w,h,l,r,t,b,axis,X,Y,hourly,timeCaption,shade,track,cursor,dots,narrow};
 moveTime();
}
function moveTime(){
 if(!layout)return;
 const {X,Y,r,hourly,timeCaption,track,cursor,dots,shade,narrow}=layout;
 const hour=Number(slider.value),i=times.indexOf(hour);
 if(i<0)return;
 const x=X(i);
 for(const [index,node] of hourly){
  node.setAttribute('fill',index===i?colour.blue:colour.axis);
  node.setAttribute('font-weight',index===i?600:400);
 }
 shade.setAttribute('x',x);shade.setAttribute('width',Math.max(0,r-x));
 track.setAttribute('x2',x);
 cursor.setAttribute('x1',x);cursor.setAttribute('x2',x);
 for(const [k,dot] of dots){
  dot.setAttribute('cx',x);dot.setAttribute('cy',Y(sample[k][i]));
 }
 const when=hour===0?'Start':'After '+hour+' hours';
 timeCaption.textContent=narrow?when:'Select an hour';
 $('.p-key-at').textContent=when;
 const a=sample[0][i],b=sample[1][i],c=sample[2][i],d=sample[3][i];
 $('#p-two').textContent=a+' & '+b;
 $('#p-prior').textContent=c;
 $('#p-control').textContent=(d===224?'':'≈')+Math.round(d);
 slider.setAttribute('aria-valuetext',when+'. New design, two trials at '+a+' and '+b+' micrometers. Earlier design, '+c+' micrometers. No enzyme, about '+Math.round(d)+' micrometers.');
}
slider.addEventListener('input',moveTime);
function pointTime(x){
 if(!layout)return;
 const box=chart.getBoundingClientRect(),pixel=(x-box.left)*layout.w/box.width;
 const p=(pixel-layout.l)/(layout.r-layout.l);
 const next=Math.max(0,Math.min(+slider.max,Math.round(p*Number(slider.max)/step)*step));
 if(next!==+slider.value){slider.value=next;moveTime();}
}
chart.addEventListener('pointerdown',e=>{
 if(!e.isPrimary||e.button!==0||!layout)return;
 const rect=chart.getBoundingClientRect();
 if(e.clientY-rect.top<layout.t-8)return;
 drag={id:e.pointerId,x:e.clientX,y:e.clientY,horizontal:false};
 if(chart.setPointerCapture)chart.setPointerCapture(e.pointerId);
 if(e.pointerType!=='touch')pointTime(e.clientX);
});
chart.addEventListener('pointermove',e=>{
 if(!drag||e.pointerId!==drag.id)return;
 const dx=Math.abs(e.clientX-drag.x),dy=Math.abs(e.clientY-drag.y);
 if(dx<4&&dy<4&&!drag.horizontal)return;
 if(!drag.horizontal&&dy>dx){drag=null;return;}
 drag.horizontal=true;
 pointTime(e.clientX);
});
chart.addEventListener('pointerup',e=>{
 if(drag&&e.pointerId===drag.id){pointTime(e.clientX);drag=null;}
});
chart.addEventListener('pointercancel',()=>{drag=null;});
chart.addEventListener('lostpointercapture',()=>{drag=null;});

let lastWidth=0;
function layoutChart(){
 const width = Math.round(chart.getBoundingClientRect().width);
 if(lastWidth!==width){lastWidth=width;chartBase()}
}
layoutChart();
if('ResizeObserver' in window)new ResizeObserver(layoutChart).observe(chart);
else window.addEventListener('resize',layoutChart);
})();

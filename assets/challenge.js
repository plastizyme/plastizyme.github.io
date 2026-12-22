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
const panel=$('.p-plate'), specimen=$('.p-specimen'), measure=$('.measure'), fallback=$('.model-fallback');
const transport=$('.transport'), status=$('#model-load'), plot=$('.plot'), filmBox=$('.films');
const values=Array.from(root.querySelectorAll('.values span'));
const reduced=matchMedia('(prefers-reduced-motion: reduce)');
const clamp=(v,a=0,b=1)=>Math.min(b,Math.max(a,v));
const ease=x=>(x=clamp(x),x*x*(3-2*x));
const svg=(parent,kind,attrs={},label)=>{
 const el=document.createElementNS(ns,kind);
 for(const [k,v] of Object.entries(attrs))el.setAttribute(k,v);
 if(label!==undefined)el.textContent=label;
 parent.appendChild(el);return el;
};
const point=(k,t)=>{
 const i=Math.floor(t),j=Math.min(32,i+1);
 return sample[k][i]+(sample[k][j]-sample[k][i])*(t-i)
};
const minute=t=>t===0?'Start':t%4===0?'After '+t/4+(t===4?' hour':' hours'):Math.floor(t/4)+' h '+(t%4)*15+' min';
const colors=['#ffda74','#ffda74','#ffffff','#a2cffd'];
const ink=['#003eb3','#003eb3','#111b2b','#516079'];
const dash=['none','none','6 4','1 4'];
const line=(el,x1,y1,x2,y2,stroke,sw=1)=>svg(el,'line',{x1,y1,x2,y2,stroke,'stroke-width':sw});
const title=(el,x,y,str,fill,size,anchor='middle')=>svg(el,'text',{x,y,fill,'font-size':size,'text-anchor':anchor,'font-family':'Helvetica,Arial,sans-serif'},str);

// End faces of four PET films. The front and back edges share the same curve.
// The distance between top and bottom at every x is the reading times one scale.
function sections(){
 const w=filmBox.clientWidth,h=filmBox.clientHeight;
 if(!w||!h)return null;
 filmBox.replaceChildren();
 const plate=svg(filmBox,'svg',{viewBox:'0 0 '+w+' '+h});
 const defs=svg(plate,'defs');
 const step=w/4,depth=step*.14,breadth=step*.70,drop=Math.min(h*.18,depth*.80);
 const rim=Math.min(2.6,h*.035),floor=h-rim-4;
 const perUnit=(floor-drop-rim-5)/224;
 const shapes=[];
 function gradient(id,col,stops,vertical=false){
  const g=svg(defs,'linearGradient',{id,x1:'0%',y1:'0%',x2:vertical?'0%':'100%',y2:vertical?'100%':'0%'});
  for(const [offset,opacity,color] of stops)svg(g,'stop',{offset,'stop-color':color||col,'stop-opacity':opacity});
  return 'url(#'+id+')'
 }
 for(let k=0;k<4;k++){
  const col=colors[k],x=step*(k+.5)-(breadth+depth)*.5;
  const g=svg(plate,'g',{transform:'translate('+x+' '+floor+')','stroke-linejoin':'round'});
  const sheen=gradient('skin'+k,col,[[0,.46],[.12,.12],[.37,.18],[.59,.4],[.64,.5,'white'],[.78,.24],[1,.19]]);
  const face=gradient('face'+k,col,[[0,.25],[.22,.06],[.83,.12],[1,.23]],true);
  const edge=gradient('edge'+k,col,[[0,.50],[.6,.21],[1,.09]]);
  const b=breadth,dx=depth,dy=-drop;
  const curve=(x,y)=>'C'+(x+b*.34)+' '+(y-rim*2.1)+' '+(x+b*.65)+' '+(y+rim*2.1)+' '+(x+b)+' '+y;
  const reverse=(x,y)=>'C'+(x+b*.65)+' '+(y+rim*2.1)+' '+(x+b*.34)+' '+(y-rim*2.1)+' '+x+' '+y;
  const path=(parent,d,fill,opacity,stroke=col,sw=1)=>svg(parent,'path',{d,fill,opacity,stroke,'stroke-width':sw,'vector-effect':'non-scaling-stroke'});
  const guide=path(g,'M0 '+(-224*perUnit)+curve(0,-224*perUnit),'none',.38,col,.85);
  guide.setAttribute('stroke-dasharray','2 3');
  const wall=path(g,'',face,1);
  const end=path(g,'',edge,.88);
  const hair=path(g,'','none',.42,col,.65);
  const side=path(g,'','none',.36,col,.6);
  const top=svg(g,'g');
  path(top,'M0 0'+curve(0,0)+'l'+dx+' '+dy+reverse(dx,dy)+'Z',sheen,1,col,1.1);
  for(let v=1;v<5;v++){
   const x=dx*v/5,y=dy*v/5;
   path(top,'M'+x+' '+y+curve(x,y),'none',.32,col,.65)
  }
  path(top,'M0 0'+curve(0,0),'none',.95,k<2?'#ffedae':'#edfaff',1.35);
  shapes.push(reading=>{
   const high=-reading*perUnit,edgeY=high+dy;
   wall.setAttribute('d','M0 0'+curve(0,0)+'V'+high+reverse(0,high)+'Z');
   end.setAttribute('d','M'+b+' 0l'+dx+' '+dy+'V'+edgeY+'l-'+dx+' '+drop+'Z');
   let fibers='',folds='';
   const rows=Math.floor(-high/3.2);
   for(let i=1;i<rows;i++){
    const y=-i*3.2;
    fibers+='M0 '+y+curve(0,y);
    folds+='M'+b+' '+y+'l'+dx+' '+dy
   }
   hair.setAttribute('d',fibers);side.setAttribute('d',folds);
   top.setAttribute('transform','translate(0 '+high+')')
  })
 }
 return data=>shapes.forEach((draw,k)=>draw(data[k]))
}

// A single set of simulated observations feeds the films, timeline and print plot.
// Interpolation is for motion only. The slider lands on the 33 sample times.
function graph(el,staticPlot=false){
 const print=staticPlot==='paper';
 const w=print?316:el.clientWidth,h=print?212:el.clientHeight;
 if(w<80||h<50)return null;
 el.replaceChildren();el.setAttribute('viewBox','0 0 '+w+' '+h);
 const little=w<410,fs=print?13:little?12:w<540?13:15;
 const l=little?32:39,r=w-(little?14:20),top=fs*.75,base=h-(staticPlot?28:46);
 const X=i=>l+(r-l)*i/32,Y=v=>top+(base-top)*(224-v)/104;
 const tint=staticPlot?'#45556e':'#d4e6fc',faint=staticPlot?'#dce2ed':'#ffffff36',tones=staticPlot?ink:colors;
 for(const v of [224,172,120]){
  const y=Y(v);line(el,l,y,r,y,faint,.95);
  title(el,l-7,y+fs*.34,v,tint,fs,'end')
 }
 const axis=staticPlot?base:base+11;
 for(let i=0;i<=32;i+=8){
  const x=X(i);
  line(el,x,top,x,base,faint,.8);
  title(el,x,axis+fs+10,i/4+' h',tint,fs)
 }
 const paths=[],markers=[];
 for(const k of [3,2,1,0]){
  paths[k]=svg(el,'path',{fill:'none',stroke:tones[k],'stroke-width':k<2?1.9:1.6,'stroke-linecap':'round','stroke-linejoin':'round','stroke-dasharray':dash[k]})
 }
 let cursor,track;
 if(!staticPlot){
  cursor=line(el,r,top,r,axis,'#d8eaff',.95);
  line(el,l,axis,r,axis,'#81aee6',1.15);
  track=line(el,l,axis,r,axis,'#fff',1.6);
  for(let i=0;i<=32;i+=8)svg(el,'circle',{cx:X(i),cy:axis,r:2.25,fill:'#dfedff'});
  Object.assign(slider.style,{left:l-8+'px',width:r-l+16+'px',top:axis-22+'px'})
 }
 for(const k of [3,2,1,0])markers[k]=svg(el,'circle',{r:little?3:3.8,fill:tones[k],stroke:staticPlot?'white':'#043477','stroke-width':1.1});
 function draw(t,data){
  const x=X(t);
  for(let k=0;k<4;k++){
   let d='M'+l+' '+top;
   for(let i=1;i<t;i++)d+='L'+X(i).toFixed(2)+' '+Y(sample[k][i]).toFixed(2);
   const y=Y(data[k]);paths[k].setAttribute('d',d+'L'+x+' '+y);
   markers[k].setAttribute('cx',x);markers[k].setAttribute('cy',y);
  }
  if(cursor){cursor.setAttribute('x1',x);cursor.setAttribute('x2',x);track.setAttribute('x2',x)}
 }
 if(staticPlot)draw(32,sample.map(s=>s[32]));
 return {draw,at:x=>clamp((x-l)/(r-l))*32}
}
let films,chart,index=0,shown=-1;
function paint(t){
 index=clamp(t,0,32);
 const vals=sample.map((_,k)=>point(k,index));
 if(films)films(vals);
 if(chart)chart.draw(index,vals);
 const n=Math.round(index);
 if(shown===n)return;
 shown=n;slider.value=n;
 const stamp=minute(n);
 $('.at-time').textContent=stamp;
 const nums=sample.map(s=>Math.round(s[n]));
 nums.forEach((v,i)=>{values[i].textContent=(i===3&&v!==sample[i][n]?'≈':'')+v});
 slider.setAttribute('aria-valuetext',stamp+'. Estimated thickness in micrometers. Variant X trials, '+nums[0]+' and '+nums[1]+'. Earlier design, '+nums[2]+'. Without enzyme, about '+nums[3]+'.')
}
function layout(){
 if(measure.hidden)return;
 films=sections();chart=graph(plot);paint(index)
}
const report=$('.final-plot'),printMedia=matchMedia('print');
let printing=false;
function reportLayout(){graph(report,printing||printMedia.matches?'paper':true)}
if('ResizeObserver' in window){
 const live=new ResizeObserver(layout);
 live.observe(filmBox);live.observe($('.plot-box'));
 new ResizeObserver(reportLayout).observe(report)
}else window.addEventListener('resize',()=>{layout();reportLayout()});
$('[aria-controls="p-results"]').addEventListener('click',reportLayout);
$('.print-report').addEventListener('click',()=>window.print());
window.addEventListener('beforeprint',()=>{printing=true;reportLayout()});
window.addEventListener('afterprint',()=>{printing=false;reportLayout()});
printMedia.addEventListener?.('change',reportLayout);

// Let the prediction stand on its own before the four traces begin.
// A tap or key on the time control takes over from the clock.
const duration=7600,hold=2340;
let running=false,startedAt=0,elapsed=0,frame=0,noModel=false,zoom=0;
function focus(v){
 if(zoom===v)return;
 zoom=v;root.dispatchEvent(new CustomEvent('pz-camera',{detail:v}))
}
function camera(t){
 const cross=ease((t-550)/540);
 if(!noModel){
  specimen.style.opacity=1-cross;
  specimen.style.visibility=cross===1?'hidden':'visible';
  if(cross<1)focus(ease(t/1120))
 }
 measure.style.opacity=ease((t-710)/520)
}
function begin(){
 if(panel.dataset.mode==='explore')return;
 panel.dataset.mode='play';
 specimen.inert=true;fallback.hidden=true;measure.hidden=false;
 status.textContent='Simulated example. I predict that Variant X will leave a thinner film than the earlier design after eight hours. All four films start at 224 micrometers.';
 elapsed=reduced.matches||noModel?1300:0;
 shown=-1;index=0;camera(elapsed);layout();
 transport.focus({preventScroll:true});
 if(reduced.matches){read(0);return}
 resume()
}
function halt(){
 running=false;cancelAnimationFrame(frame)
}
function resume(){
 if(running)return;
 startedAt=performance.now()-elapsed;
 running=true;transport.textContent='Pause';
 frame=requestAnimationFrame(tick)
}
function stop(){
 if(!running)return;
 halt();
 if(elapsed<1300){elapsed=1300;camera(elapsed)}
 transport.textContent='Continue'
}
function finish(){
 halt();panel.dataset.mode='finish';
 transport.textContent='Replay';
 status.textContent='Simulated result after eight hours. Variant X left 168 and 174 micrometers. The earlier design left 126. The film without enzyme stayed near 224. Both trials went against the prediction.'
}
function tick(now){
 if(!running)return;
 elapsed=clamp(now-startedAt,0,duration);
 if(elapsed<1300||measure.style.opacity!=='1')camera(elapsed);
 const t=clamp((elapsed-hold)/(duration-hold));
 if(t>0)paint(32*t);
 if(t===1){finish();return}
 frame=requestAnimationFrame(tick)
}
function read(t){
 halt();
 t=clamp(Math.round(t),0,32);
 elapsed=hold+t*(duration-hold)/32;camera(elapsed);paint(t);
 if(t===32){finish();return}
 panel.dataset.mode=t?'time':'play';
 transport.textContent=reduced.matches?'Show result':t?'Continue':'Play'
}
function back(){
 halt();panel.dataset.mode='ready';
 measure.hidden=true;specimen.style.opacity='';specimen.style.visibility='';
 specimen.inert=false;fallback.hidden=!noModel;focus(0);
 status.textContent='';
 $(noModel?'.model-fallback button':'.p-protein').focus({preventScroll:true})
}
function toggle(){
 if(running){stop();return}
 if(reduced.matches){read(index===32?0:32);return}
 if(index===32){begin();return}
 if(elapsed<hold)panel.dataset.mode='play';
 resume()
}
transport.addEventListener('click',toggle);
$('.back').addEventListener('click',back);
root.addEventListener('pz-start',begin);
$('.model-fallback button').addEventListener('click',begin);
root.addEventListener('pz-model-error',()=>{
 noModel=true;fallback.hidden=false;
 status.textContent='The 3D model is unavailable. You can still follow the simulated test.'
});
slider.addEventListener('input',()=>read(+slider.value));
slider.addEventListener('pointerdown',stop);
let drag=null;
function setPoint(e){
 const r=plot.getBoundingClientRect();
 if(chart)read(chart.at(e.clientX-r.left))
}
plot.addEventListener('pointerdown',e=>{
 if(!e.isPrimary||e.button!==0)return;
 drag={id:e.pointerId,x:e.clientX,y:e.clientY,live:false};plot.setPointerCapture(e.pointerId);
 if(e.pointerType!=='touch')setPoint(e)
});
plot.addEventListener('pointermove',e=>{
 if(drag?.id!==e.pointerId)return;
 const dx=Math.abs(e.clientX-drag.x),dy=Math.abs(e.clientY-drag.y);
 if(!drag.live&&dy>dx&&dy>4){drag=null;return}
 if(!drag.live&&dx<4)return;
 drag.live=true;setPoint(e)
});
for(const type of ['pointerup','pointercancel','lostpointercapture'])plot.addEventListener(type,e=>{
 if(drag?.id!==e.pointerId)return;
 if(type==='pointerup')setPoint(e);
 drag=null
});
document.addEventListener('visibilitychange',()=>{if(document.hidden)stop()});
if('IntersectionObserver' in window){
 new IntersectionObserver(([entry])=>{if(!entry.isIntersecting)stop()}).observe($('.lesson'))
}
reduced.addEventListener?.('change',()=>{if(reduced.matches)stop()});
root.addEventListener('keydown',e=>{
 if(e.key==='Escape'&&!measure.hidden&&measure.contains(e.target)){e.stopImmediatePropagation();back()}
},true);
if(!$('#p-results').hidden)reportLayout()
})();

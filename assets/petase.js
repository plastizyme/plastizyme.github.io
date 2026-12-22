// The bottle and text work independently of the optional 3D view.
(() => {
  const root = document.getElementById('plastizyme-inside');
  const atlas = root.querySelector('.atlas');
  const stage = root.querySelector('.specimen');
  const message = root.querySelector('.p-status');
  let loading, display, ticket = 0;
  function getModel() {
    if (!loading) {
      loading = fetch('/assets/petase-6eqe.bin').then(async response => {
        if (!response.ok) throw Error('Unavailable artwork');
        const bytes = new Uint8Array(await response.arrayBuffer());
        if (bytes.length !== 380320) throw Error('Incomplete artwork');
        return bytes;
      }).catch(err => { loading = null; throw err; });
    }
    return loading;
  }
  async function select(view, keyboard = false) {
    const order = ++ticket;
    message.textContent = '';
    if (!display && view === 'bottle') return;
    if (!display) {
      const slow = setTimeout(() => {
        if (order === ticket) message.textContent = 'Loading PETase…';
      }, 300);
      try {
        const bytes = await getModel();
        if (order !== ticket) return;
        display = mount(bytes);
      } catch {
        if (order === ticket) {
          message.textContent = 'Couldn’t load PETase. Tap to try again.';
        }
        return;
      } finally { clearTimeout(slow); }
    }
    message.textContent = '';
    display(view);
    if (keyboard) stage.focus({preventScroll:true});
  }
  root.querySelectorAll('button[data-look]').forEach(button => {
    button.addEventListener('click', () => select(button.dataset.look));
  });
  root.querySelector('.lens').addEventListener('click', event => select('enzyme', event.detail === 0));
  atlas.addEventListener('click', event => {
    if (atlas.dataset.face === 'bottle' && (event.target === atlas || event.target === message)) select('enzyme');
  });
  function deepLink() {
    const hash = location.hash.toLowerCase();
    if (hash === '#petase' || hash === '#ai' || hash === '#bottle' || hash === '#active-site') {
      select(hash === '#petase' ? 'enzyme' : hash === '#ai' ? 'model' : hash === '#active-site' ? 'site' : 'bottle');
      window.scrollTo(0,0);
    }
  }
  window.addEventListener('hashchange',deepLink);
  deepLink();
  const warm = () => { if (!display && !loading) getModel().catch(() => {}); };
  atlas.addEventListener('pointerenter',warm,{once:true});
  root.querySelector('.plate-index').addEventListener('focusin',warm,{once:true});
  if (!navigator.connection?.saveData && !/2g/.test(navigator.connection?.effectiveType || '')) {
    window.addEventListener('load', () => {
      if ('requestIdleCallback' in window) requestIdleCallback(warm,{timeout:3000});
      else setTimeout(warm,900);
    },{once:true});
  }

  // Beveled ribbon derived from the published PDB 6EQE structure, chain A.
  // Timed PET motion illustrates a single cut. There are no inference scores.
  function mount(bin) {
const shape={"n":2377,"sides":16,"arm":[[0.6061,2.3186,0.0679],[-0.2385,1.2536,-0.6193],[0.0,0.0,0.0]],"ends":[[2.288,39.536,6.4628],[4.3846,30.0484,23.5483]]};
const sub=(a,b)=>a.map((v,i)=>v-b[i]), plus=(a,b)=>a.map((v,i)=>v+b[i]), mult=(a,s)=>a.map(x=>x*s),length3=a=>Math.hypot(...a),unit=a=>mult(a,1/(length3(a)||1)), cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const {sin,cos,PI,exp,pow}=Math, rads=PI/180;
function rx(a){let c=cos(a*rads),s=sin(a*rads);return [1,0,0,0,c,s,0,-s,c]}
function ry(a){let c=cos(a*rads),s=sin(a*rads);return [c,0,-s,0,1,0,s,0,c]}
function rz(a){let c=cos(a*rads),s=sin(a*rads);return [c,s,0,-s,c,0,0,0,1]}
const mv=(m,p)=>[0,1,2].map(i=>m[i]*p[0]+m[3+i]*p[1]+m[6+i]*p[2]);
function rot(m,...rest){return rest.reduce((x,y)=>[...mv(x,y.slice(0,3)),...mv(x,y.slice(3,6)),...mv(x,y.slice(6,9))],m)}
const lerp=(a,b,t)=>a+(b-a)*t,blend=(a,b,t)=>a.map((k,i)=>lerp(k,b[i],t)),clamp=t=>Math.max(0,Math.min(1,t));
function ease(a,b,t){let q=clamp((t-a)/(b-a));return q*q*q*(10+q*(6*q-15))}
const mixRoot=(a,b,t)=>a*Math.pow(b/a,t);
function buildPolymer(){
 const atoms=[],links=[],count=8;
 const atom=(x,y,type=1)=>{atoms.push({x,y,type});return atoms.length-1;};
 const bond=(a,b,type=1)=>links.push([a,b,type]);
 let last=-1,acyl,leaving,carb;
 const radius=1.395,cx=2.88,ox=3.554,oy=1.168,bridge=1.439,dX=.61,dY=1.399,tilt=.069;
 const stepX=ox*2+bridge*2+dX,stepY=-2*oy-dY+2*tilt;
 const angle=-Math.atan2(stepY,stepX);
 for(let i=-count;i<count+1;i++){
   let x=i*stepX-cx,y=i*stepY;
   const a=atom(x-cx,y),ao=atom(x-cx-.63,y-1.045,2),z=[];
   bond(a,ao,2);
   if(last>=0)bond(last,a);
   for(let j=0;j<6;j++)z.push(atom(x+radius*cos(j*PI/3),y+radius*sin(j*PI/3)));
   for(let j=0;j<6;j++)bond(z[j],z[(j+1)%6],j%2===0?3:1);
   const c=atom(x+cx,y),o=atom(x+cx+.63,y+1.045,2),b=atom(x+ox,y-oy,2);
   bond(z[3],a);bond(z[0],c);bond(c,o,2);bond(c,b,i===0?4:1);
   const d=atom(x+ox+bridge,y-oy+tilt),e=atom(x+ox+bridge+dX,y-oy+tilt-dY);
   const f=atom(x+ox+bridge*2+dX,y-oy+2*tilt-dY,2);
   bond(b,d);bond(d,e);bond(e,f);last=f;
   if(i===0){acyl=c;leaving=b;carb=o;}
 }
 for(const a of atoms){a.u=cos(angle)*a.x-sin(angle)*a.y;a.v=sin(angle)*a.x+cos(angle)*a.y}
 return {atoms,links,acyl,leaving,carb}
}
const pet=buildPolymer();
function flex(points,begin,end,i,j,angle){
 const origin=points[i], u=unit(sub(points[j],origin)),a=angle*rads;
 const x=cos(a),y=sin(a);
 for(let q=begin;q<end;q++){
   const p=sub(points[q],origin),b=cross(u,p);
   points[q]=plus(origin,plus(p,plus(mult(b,y),mult(cross(u,b),1-x))));
 }
}
function bends(t){
 const pts=pet.atoms.map(({u,v})=>[u,v,0]);
 for(let j=0;j<8;j++){
  const w=j%2?-1:1;
  for(let sign of [1,-1]){
    const r=pet.leaving+(sign===1?j:-1-j)*14;
    const damp=j===0?.18:j===1?.87:1;
    const spin=damp*(10*sin(.79*t+2.7*j+sign*.98)+19*w);
    const bend=damp*(8*cos(.81*t+2.76*j-sign*2.66)+12*w*sign);
    if(sign===1){
      flex(pts,r+2,pts.length,r,r+1,spin);
      flex(pts,r+3,pts.length,r+1,r+2,bend);
      flex(pts,r+4,pts.length,r+2,r+3,-spin*.68);
    }else{
      flex(pts,0,r+2,r+3,r+2,spin);
      flex(pts,0,r+1,r+2,r+1,bend);
      flex(pts,0,r,r+1,r,-spin*.68);
    }
  }
 }
 return pts;
}
function movement(t,aspect,setting={}){
 const atoms=[],rods=[];
 const step=(a,b)=>ease(a,b,t);
 const approach=step(.42,4.79), zoom=step(1.98,5.9)*(1-step(9.9,13.35)), exit=step(9.41,13.85);
 const bind=step(6.52,7.09)*(1-step(9.07,9.83)), cut=7.1, wet=9.07;
 const apart=step(cut,8.73),free=step(wet,11.98),retreat=step(9.65,13.82);
 const th=setting.phi??166,high=setting.pitch??-29;
 const frame=rot(rz(-5*(1-approach)+exit*6),rx(high-3*(1-approach)-exit*9),ry(th-22*(1-approach)+step(9.34,14.55)*95));
 const shift=[1.3*(1-approach)-exit*.2-.32*(1-bind),1.319+8.53*(1-approach)+1.18*(1-bind)+10.99*retreat,-.41-4.3*(1-approach)-3.4*exit];
 const view=rot(rz(-1.52+zoom*2.8-exit*.38),rx(-4+zoom*7.5-4*exit),ry(-9+step(.0,9.5)*15-4.7*exit));
 const center=[.61*zoom-.71*retreat+.24*sin(t*.56),0,-5.5+zoom*5.7];
 const fov=mixRoot(63-6*approach+exit*6.5,13.6-3.9*step(4.8,7.27)+3*step(7.65,9.7),zoom)*(aspect<1.41?Math.pow(1.41/aspect,.69):1);
 const dist=47+fov*1.12;
 center[1]=fov*(.266-.209*zoom)-1.7*step(9.65,11.7)+.86*exit;
 function project(p){
  let q=mv(view,sub(p,center)),s=dist/(dist-q[2])/fov;
  return [.5+q[0]*s/aspect,.5+q[1]*s]
 }
 function sphere(p,r,m,glow=0,fog=0,ao=1){
   if(r<.001)return;
   atoms.push(...p,r,...p,ao,m,0,glow,fog)
 }
 function bar(a,b,r,m=3,glow=0,fog=0){
   if(r<.001||length3(sub(a,b))<.005)return;
   rods.push(...a,r,...b,1,m,0,glow,fog)
 }
 const A=p=>plus(mv(frame,p),shift),arm=shape.arm.map(A);
 for(let p of shape.ends)sphere(A(p),.405,6);
 const cvr=step(2.5,4.2)*(1-step(10.8,12.1));
 sphere(arm[1],.48,6);sphere(arm[2],.445,4,.11*cvr);
 bar(arm[0],arm[1],.205,6);bar(arm[1],arm[2],.194,4);
 const tilt=setting.tilt??-155;
 const basis=rot(rz(.6-3.75*zoom+2*exit),rx(tilt+6.35*sin(t*.40)),ry(-1.1+2.75*sin(t*.58)));
 const leftTurn=rot(rz(free*1.6-exit*4.7),ry(-6*free),rx(-9*free)),rightTurn=rot(rz(5.15*apart-6.9*exit),rx(15*apart),ry(-8*exit));
 let ls=[-4.5*free-6.4*retreat,-1.83*free+.7*exit,1.32*free+1.52*exit],rs=[3.84*apart+6.5*exit,-1.25*apart-.95*exit,1.26*apart+1.9*exit];
 const chain=bends(t).map(p=>mv(basis,p));
 let pivot=chain[pet.leaving];
 const pos=chain.map((p,i)=>{
   return i<pet.leaving?plus(mv(leftTurn,p),ls):plus(plus(mv(rightTurn,sub(p,pivot)),pivot),rs);
 });
 const C=pos[pet.acyl],O=pos[pet.leaving];
 let hot=step(5.18,6.42)*(1-step(7.1,7.55));
 let pFactor=1+.246*(1-zoom);
 for(let [i,a] of pet.atoms.entries()){
   if(Math.abs(a.u)>fov*aspect*.91+9)continue;
   sphere(pos[i],(a.type===1?.434:.466)*pFactor,a.type,(i===pet.leaving||i===pet.acyl)?.29*hot:0);
 }
 for(let [i,j,k] of pet.links){
   if(Math.abs(pet.atoms[i].u)>fov*aspect*.91+10)continue;
   let a=pos[i],b=pos[j],d=sub(b,a);
   if(k===4){
     if(t<cut)bar(a,b,(.185+hot*.038)*pFactor,hot>.04?4:3,hot);
   }else if(k===1)bar(a,b,.15*pFactor);
   else {
     let n=unit(cross(d,mv(i<pet.leaving?leftTurn:rightTurn,mv(basis,[0,0,1]))));
     let span=mult(n,(k===2?.143:.129)*pFactor);
     bar(plus(a,span),plus(b,span),.087*pFactor);bar(sub(a,span),sub(b,span),.087*pFactor);
   }
 }
 const flash=exp(-Math.pow((t-7.09)/.245,2)),flash2=exp(-Math.pow((t-9.05)/.269,2));
 if(t>=cut&&t<wet)bar(arm[2],C,.17,4,.37);
 const tip=plus(C,mv(leftTurn,pivot)),water=step(7.45,wet);
 const inlet=blend([2.57,-6.65,2.52],tip,water);
 inlet[0]+=.732*sin(water*PI);
 const W=t>=wet?tip:inlet;
 if(t>7.44){
   let fade=step(7.44,7.64);
   sphere(W,.466*pFactor*fade,2,.20*flash2);
   if(t<wet){
     let wh=1-step(8.515,8.986);
     let lift=rot(rz(22-52*water),rx(-7+water*33),ry(6-16*water));
     for(let d of [-1,1]){
       let pos=plus(W,mv(lift,[d*.756*wh,-.586*wh,0]));
       sphere(pos,.254*wh,1);bar(W,pos,.115*wh,3);
     }
   }else bar(C,W,.156*pFactor,3,flash2*.4)
 }
 const pin=project(t<8.15?blend(C,sub(O,rs),.5):blend(C,arm[2],.47));
 const point=[...pin,.41*hot+.72*flash+.6*flash2,0];
 return {time:t,view,center,frame,shift,atoms,rods,fov,dist,zoom,point,project,targets:{acyl:C,oxygen:O,pin:arm[2],water:W,helix:A([7.0194,14.4347,-22.1153]),strand:pos[pet.leaving+42]}};
}
const duration=18;
function seconds(t){return t+.74*ease(4.6,6.99,t)+1.75*ease(7.2,9.2,t)+.45*ease(9.2,10.65,t)}
function phase(sec){
 let a=0,b=15.06;
 for(let i=0;i<21;i++){let m=(a+b)*.5;if(seconds(m)<sec)a=m;else b=m;}
 return (a+b)*.5
}

function createOptics(canvas,foldShape,data,config={}){
  const gl=canvas.getContext("webgl2",{alpha:false,antialias:false,preserveDrawingBuffer:true,depth:true,powerPreference:'low-power'});
  if(!gl)throw new Error("WebGL2 unavailable");
  const vsStart=`#version 300 es
precision highp float;
uniform vec4 cam;
uniform mat3 view;
uniform vec3 center;
out vec3 P;
void project(vec3 pt){
  P=view*(pt-center);
  float d=cam.z-P.z;
  float n=1.0, f=360.;
  gl_Position=vec4(P.x*cam.x,P.y*cam.y,(f+n)/(f-n)*d-2.*f*n/(f-n),d);
}
`;
  const ribbonVS=vsStart+`
layout(location=0) in vec3 pt;
layout(location=1) in vec4 enc;
layout(location=2) in vec2 highlight;
uniform mat3 frame;uniform vec3 shift;
out vec3 N;out vec4 material;out float ambient;out vec2 st;
void main(){
  vec2 e=enc.xy*2.-1.;
  vec3 a=vec3(e,1.-abs(e.x)-abs(e.y));
  if(a.z<0.)a.xy=(1.-abs(a.yx))*sign(a.xy);
  N=view*frame*normalize(a);
  float kind=(enc.w*255.-127.)/127.;
  ambient=enc.z;
  material=vec4(0.,kind,highlight);
  int j=gl_VertexID%16;
  st=vec2(float(min(abs(j-4),min(abs(j-12),abs(j+4)))),float(gl_VertexID/16));
  project(frame*(pt/720.)+shift);
}
`;
  const geomVS=vsStart+`
layout(location=0) in vec3 pt;
layout(location=1) in vec3 normal;
layout(location=2) in vec4 p0;
layout(location=3) in vec4 p1;
layout(location=4) in vec4 prop;
out vec3 N;out vec4 material;out float ambient;out vec2 st;
void main(){
 vec3 D=p1.xyz-p0.xyz;float len=length(D);
 vec3 a=len>.0001?D/len:vec3(0.,0.,1.);
 vec3 b=normalize(cross(a,abs(a.y)>.9?vec3(1.,0.,0.):vec3(0.,1.,0.)));vec3 c=cross(a,b);
 mat3 basis=mat3(b,c,a);
 vec3 p=basis*(pt*vec3(p0.w,p0.w,len>.0001?len:p0.w))+p0.xyz;
 N=view*basis*normal;
 project(p);material=prop;ambient=p1.w;
 st=vec2(pt.z,len);
}
`;
  const triVS=`#version 300 es
precision highp float;out vec2 uv;
void main(){
  vec2 a=vec2((gl_VertexID<<1)&2,gl_VertexID&2);
  uv=a;gl_Position=vec4(a*2.-1.,.9999,1.);
}`;
  const bgFS=`#version 300 es
precision highp float;
in vec2 uv;out vec4 col;uniform vec4 mood;
void main(){
 col=vec4(4./255.,52./255.,119./255.,.86*mood.y);
}`;
  const shadeFS=`#version 300 es
precision highp float;
in vec3 P,N;
in vec4 material;
in vec2 st;
in float ambient;
uniform vec4 cam;uniform vec4 mood;
uniform vec3 accent;
out vec4 col;
float sat(float x){return clamp(x,0.,1.);}
float gls(float x,float n){return pow(max(x,0.),n);}
void main(){
  float m=material.x;
  vec3 n=normalize(N);
  vec3 v=normalize(vec3(0.,0.,cam.z)-P);
  float nv=clamp(dot(n,v),0.,1.);
  vec3 r=reflect(-v,n);
  vec3 key=normalize(vec3(-.62,.77,.58));
  vec3 edge=normalize(vec3(.57,.42,-.67));
  vec3 fill=normalize(vec3(-.32,-.94,.13));
  float K=sat((dot(n,key)+.22)/1.22);
  float E=gls(dot(n,edge),2.);
  float F=sat(dot(n,fill));
  float strip=gls(dot(r,normalize(vec3(.25,.88,-.34))),9.);
  float sky=gls(dot(r,normalize(vec3(-.67,.73,.10))),6.);
  float box=gls(dot(r,normalize(vec3(-.55,.70,.47))),22.);
  float base=gls(dot(r,normalize(vec3(.5,-.82,-.45))),15.);
  float fres=gls(1.-nv,3.);
  float ao=clamp((ambient-.05)*1.18,.08,1.);
  float strength=material.z;
  vec3 c;
  if(m<.5){
    float h=material.y;
    float p=clamp(.18+.7*ao+.10*n.y,.15,1.);
    vec3 tint=mix(vec3(.115,.405,.996),vec3(.895,.964,1.),.544+.456*h);
    tint=mix(vec3(.066,.588,1.),tint,smoothstep(-1.,-.5,h));
    vec3 dark=vec3(.01,.043,.216);
    vec3 light=tint*(.456+.578*K+.118*n.y);
    c=mix(dark,light,p);
    c=c*(.35+.65*ao)+vec3(.00,.023,.035);
    c+=ao*(vec3(.29,.67,1.0)*E*1.14+vec3(.03,.116,.27)*F);
    c+=sqrt(ao)*(vec3(1.,.997,.987)*(.322*box+.208*sky)+vec3(.57,.86,1.)*(.376*strip+.4*base));
    c+=vec3(.44,.73,1.)*fres*(.074+.535*ao);
    c+=vec3(.32,.64,.96)*gls(1.-abs(st.x-3.4)*.8,5.)*abs(h)*.085;
    float behind=max(-P.z-1.,0.);
    vec3 glint=vec3(.38,.62,1.);
    c+=glint*(.45*gls(dot(r,normalize(vec3(-.973,-.04,-.345))),41.)+.17*gls(dot(r,normalize(vec3(-.82,.24,.54))),37.))*ao;
    float recess=mood.y*(.26+.42*smoothstep(1.,7.8,behind));
    c=mix(c,vec3(.022,.117,.287),min(.87,.0062*behind+recess));
    float selected=material.z;
    vec3 field=mix(vec3(.026,.179,.414),vec3(.52,.764,.999),.075+.755*(c.r+c.g+c.b)/3.);
    field+=vec3(.22,.24,.35)*fres*.85+vec3(.22,.58,1.)*gls(1.-abs(st.x-3.4)*.57,3.)*.28;
    vec3 ribbonWhite=mix(vec3(.78,.912,.989),vec3(1.),clamp(dot(n,key)*.85+.42,.02,1.));
    vec3 marked=accent*(.68+.4*K)+vec3(.17,.19,.20)*fres;
    c=mix(c,mix(field,mix(ribbonWhite,marked,material.w),selected),mood.w);
  }else{
    bool bond=st.y>.0001;
    if(bond)ao*=.65+.35*smoothstep(.06,.43,min(st.x,1.-st.x));
    vec3 tint=vec3(.92,.975,1.0);
    vec3 shade=vec3(.036,.094,.226);
    if(m>1.5&&m<2.5){tint=vec3(1.,.125,.125);shade=vec3(.225,.008,.023);}
    if(m>2.5&&m<3.5){tint=vec3(.64,.81,.945);shade=vec3(.013,.036,.105);}
    if(m>3.5&&m<4.5){tint=vec3(.115,.816,1.);shade=vec3(.018,.187,.525);}
    if(m>4.5&&m<5.5){tint=vec3(.95,.99,1.);shade=vec3(.074,.34,.7);}
    if(m>5.5&&m<6.5){tint=vec3(.22,.48,.88);shade=vec3(.017,.08,.26);}
    if(m>6.5){tint=vec3(1.,.78,.23);shade=vec3(.56,.26,.02);}
    c=mix(shade,tint,.107+pow(K,.83)*.879);
    c+=vec3(.04,.131,.28)*F+vec3(.70,.87,1.)*(.74*E+.53*strip+.39*base);
    float spec=gls(dot(r,key),53.);
    c+=vec3(.86,.96,1.)*(.32*gls(dot(r,normalize(vec3(-.89,.445,.13))),43.)+.22*gls(dot(r,normalize(vec3(.94,-.29,-.12))),22.));
    c+=vec3(1.)*(spec*.74+sky*.136+box*.21)+vec3(.52,.8,1.)*fres*.54;
    c*=ambient;
    c=mix(c,vec3(.013,.084,.235),material.w);
    c+=strength*vec3(.26,.53,.55);
  }
  // Gentle shoulder rolloff keeps the porcelain highlights out of clipping.
  c=min(c,vec3(.89))+.106*(1.-exp(-max(vec3(.0),c-.89)*8.9));
  float coc=m<.5?mix(.011,.089,mood.y)*max(0.,abs(P.z)-2.85)+mood.y*.47:mix(.023,.086,mood.y)*max(0.,abs(P.z)-3.25);
  if(m>.5)coc=max(coc,material.w*1.09);
  col=vec4(c,clamp(coc,0.,1.));
}`;
  const renderFS=`#version 300 es
precision highp float;
in vec2 uv;out vec4 c;uniform sampler2D img;
uniform vec4 mood;uniform vec4 flare;
float noise(vec2 v){return fract(52.982*fract(dot(v,vec2(.06711056,.00583715))));}
void main(){
 vec2 size=vec2(textureSize(img,0));
 vec4 v=texture(img,uv);
 vec3 color=v.rgb;
 float depth=v.a;
 float rad=depth*(.0036+.0116*mood.y);
 float g=noise(gl_FragCoord.xy);
 if(rad*size.y>1.){
   vec3 sum=v.rgb;float count=1.;
   float a=6.283*g;vec2 p=vec2(sin(a),cos(a));
   for(int i=0;i<__TAPS__;i++){
     float f=sqrt((float(i)+.5)/float(__TAPS__));
     p=mat2(-.7373688,.6754903,-.6754903,-.7373688)*p;
     vec4 b=texture(img,uv+p*rad*f*vec2(size.y/size.x,1.));
     float w=smoothstep(-.225,.058,b.a-v.a*f);
     sum+=b.rgb*w;count+=w;
   }
   color=sum/count;
 }
 vec2 d=(uv-flare.xy)*vec2(size.x/size.y,1.);
 float r=dot(d,d);
 color+=vec3(.23,.74,1.)*(exp(-r*380.)*.31+exp(-r*2350.)*.55)*flare.z;
 
 color+=(g-.5)*.003;
 float edge=smoothstep(0.,.128,min(uv.y,1.-uv.y));
 color=mix(vec3(4.,52.,119.)/255.,color,mix(1.,edge,smoothstep(.03,.31,mood.y)));
 c=vec4(color,1.);
}`;
  function compile(v,f){
    const pr=gl.createProgram();
    for (let [type,s] of [[gl.VERTEX_SHADER,v],[gl.FRAGMENT_SHADER,f]]){
      const sh=gl.createShader(type);gl.shaderSource(sh,s);gl.compileShader(sh);
      if(!gl.getShaderParameter(sh,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(sh));
      gl.attachShader(pr,sh);gl.deleteShader(sh)
    }
    gl.linkProgram(pr);if(!gl.getProgramParameter(pr,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(pr));
    const uniforms={};for(let k of ['cam','view','center','mood','shift','frame','flare','accent'])uniforms[k]=gl.getUniformLocation(pr,k);
    return [pr,uniforms];
  }
  const back=compile(triVS,bgFS), ribbon=compile(ribbonVS,shadeFS), body=compile(geomVS,shadeFS), render=compile(triVS,renderFS.replaceAll('__TAPS__',String(config.taps||12)));
  function buf(data,binding=gl.ARRAY_BUFFER){
    let b=gl.createBuffer();gl.bindBuffer(binding,b);gl.bufferData(binding,data,gl.STATIC_DRAW);return b;
  }
  function attr(i,n,type,norm,stride,off,div=0){
    gl.enableVertexAttribArray(i);gl.vertexAttribPointer(i,n,type,norm,stride,off);if(div)gl.vertexAttribDivisor(i,div);
  }
  const element=indices=>buf(new Uint16Array(indices),gl.ELEMENT_ARRAY_BUFFER);
  function makeFold(){
    const obj=gl.createVertexArray();gl.bindVertexArray(obj);
    const n=foldShape.n*foldShape.sides;const ring=foldShape.sides;
    buf(data);
    attr(0,3,gl.SHORT,false,10,0);attr(1,4,gl.UNSIGNED_BYTE,true,10,6);
    const tint=buf(n*2);
    attr(2,2,gl.UNSIGNED_BYTE,true,2,0);
    const idx=[];
    for(let i=ring;i<n;i++){
      let j=(i+1)%ring===0?i-ring+1:i+1;
      idx.push(i,j-ring,j,i,i-ring,j-ring)
    }
    element(idx);gl.bindVertexArray(null);
    return {obj,n:idx.length,tint};
  }
  const fold=makeFold();
  function mesh(ball,lon,lat){
    const obj=gl.createVertexArray();gl.bindVertexArray(obj);
    let V=[],I=[];
    for(let i=0;i<=lat;i++){
      let phi=Math.PI*(i/lat-.5),z=ball?Math.sin(phi):i/lat,r=ball?Math.cos(phi):1;
      for(let j=0;j<lon;j++){
        let a=j*Math.PI*2/lon,x=Math.cos(a)*r,y=Math.sin(a)*r;
        V.push(x,y,z,x,y,ball?z:0);
        if(i===0)continue;
        let b=i*lon+j,c=i*lon+(j+1)%lon;
        I.push(b,c-lon,c,b,b-lon,c-lon);
      }
    }
    buf(new Float32Array(V));element(I);
    attr(0,3,gl.FLOAT,false,24,0);attr(1,3,gl.FLOAT,false,24,12);
    const inst=buf(12*4*1300);
    for(let i=0;i<3;i++)attr(2+i,4,gl.FLOAT,false,48,i*16,1);
    gl.bindVertexArray(null);
    return {obj,n:I.length,inst};
  }
  const spheres=mesh(true,config.high?36:22,config.high?22:14),tubes=mesh(false,config.high?20:14,1);
  let samples=Math.min(gl.getParameter(gl.MAX_SAMPLES),config.samples||4);
  let width=0,height=0;
  const target=gl.createFramebuffer(), textureFB=gl.createFramebuffer(),texture=gl.createTexture(), zbuf=gl.createRenderbuffer(),colour=gl.createRenderbuffer();
  function setSize(w,h){
    if(w===width&&h===height)return;
    canvas.width=width=w;canvas.height=height=h;gl.viewport(0,0,w,h);
    gl.bindTexture(gl.TEXTURE_2D,texture);gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,w,h,0,gl.RGBA,gl.UNSIGNED_BYTE,null);
    gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.LINEAR);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.LINEAR);
    for(const p of [gl.TEXTURE_WRAP_S,gl.TEXTURE_WRAP_T])gl.texParameteri(gl.TEXTURE_2D,p,gl.CLAMP_TO_EDGE);
    gl.bindFramebuffer(gl.FRAMEBUFFER,textureFB);
    gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,texture,0);
    gl.bindFramebuffer(gl.FRAMEBUFFER,target);
    for(let [b,format,at] of [[colour,gl.RGBA8,gl.COLOR_ATTACHMENT0],[zbuf,gl.DEPTH_COMPONENT24,gl.DEPTH_ATTACHMENT]]){
      gl.bindRenderbuffer(gl.RENDERBUFFER,b);
      gl.renderbufferStorageMultisample(gl.RENDERBUFFER,samples,format,w,h);
      gl.framebufferRenderbuffer(gl.FRAMEBUFFER,at,gl.RENDERBUFFER,b);
    }
    if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error("Framebuffer");
  }
  function draw(scene,w,h){
    setSize(w,h);
    const {view,center,frame,shift,atoms,rods,fov,dist,zoom,time,point}=scene;
    let cam=[2*dist/fov*h/w,2*dist/fov,dist,0],mood=[time,zoom,scene.light??.42,scene.tone??0];
    function apply([p,u]){
      gl.useProgram(p);
      gl.uniform4fv(u.cam,cam);gl.uniform4fv(u.mood,mood);
      if(u.accent)gl.uniform3fv(u.accent,scene.accent||[1,1,1]);
      gl.uniformMatrix3fv(u.view,false,view);gl.uniform3fv(u.center,center);
      gl.uniformMatrix3fv(u.frame,false,frame);gl.uniform3fv(u.shift,shift);
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER,target);gl.disable(gl.DEPTH_TEST);gl.disable(gl.CULL_FACE);
    gl.clearColor(4/255,52/255,119/255,1);
    gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);apply(back);gl.bindVertexArray(null);gl.drawArrays(gl.TRIANGLES,0,3);
    gl.enable(gl.DEPTH_TEST);gl.enable(gl.CULL_FACE);gl.cullFace(gl.BACK);
    apply(ribbon);gl.bindVertexArray(fold.obj);
    if(scene.tint && scene.tint!==fold.last){
      gl.bindBuffer(gl.ARRAY_BUFFER,fold.tint);
      gl.bufferSubData(gl.ARRAY_BUFFER,0,scene.tint);
      fold.last=scene.tint;
    }
    gl.drawElements(gl.TRIANGLES,fold.n,gl.UNSIGNED_SHORT,0);
    apply(body);
    for(let [m,data] of [[spheres,atoms],[tubes,rods]]){
      if(data.length===0)continue;
      gl.bindVertexArray(m.obj);gl.bindBuffer(gl.ARRAY_BUFFER,m.inst);
      gl.bufferSubData(gl.ARRAY_BUFFER,0,new Float32Array(data));
      gl.drawElementsInstanced(gl.TRIANGLES,m.n,gl.UNSIGNED_SHORT,0,data.length/12);
    }
    gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,textureFB);
    gl.blitFramebuffer(0,0,w,h,0,0,w,h,gl.COLOR_BUFFER_BIT,gl.NEAREST);
    gl.bindFramebuffer(gl.FRAMEBUFFER,null);
    gl.disable(gl.CULL_FACE);gl.disable(gl.DEPTH_TEST);gl.bindVertexArray(null);
    apply(render);gl.uniform4fv(render[1].flare,point);
    gl.bindTexture(gl.TEXTURE_2D,texture);gl.drawArrays(gl.TRIANGLES,0,3);
  }
  return {draw};
}

// Depth-buffered fallback for browsers without WebGL 2. It uses the same packed triangles.
function createDrawing(canvas,shape,data){
  const ctx=canvas.getContext('2d',{alpha:false});
  const n=shape.sides*shape.n,ps=new Float32Array(n*7),ds=new DataView(data.buffer,data.byteOffset,data.byteLength);
  const view=new Float32Array(n*6);
  const ocean=new Uint32Array(new Uint8Array([4,52,119,255]).buffer)[0];
  let field,clear,depth;
  for(let i=0;i<n;i++){
    let o=i*10,j=i*7,a=data[o+6]/127.5-1,b=data[o+7]/127.5-1,c=1-Math.abs(a)-Math.abs(b);
    if(c<0){let tmp=a;a=(1-Math.abs(b))*Math.sign(a);b=(1-Math.abs(tmp))*Math.sign(b)}
    let m=Math.hypot(a,b,c);
    ps.set([ds.getInt16(o,true)/720,ds.getInt16(o+2,true)/720,ds.getInt16(o+4,true)/720,a/m,b/m,c/m,data[o+8]/255],j);
  }
  function draw(scene,w,h){
    const {view:v,frame,shift,center,dist,fov,zoom}=scene;
    if(w!==canvas.width||h!==canvas.height||!field){
      canvas.width=w;canvas.height=h;depth=new Float32Array(w*h);
      field=ctx.createImageData(w,h);
      clear=new Uint32Array(field.data.buffer);
    }
    // Repaint the entire silhouette, including pixels uncovered by a turn.
    clear.fill(ocean);
    const pixels=field.data;depth.fill(-1000);
    const m=rot(v,frame),d=mv(v,sub(shift,center)),scale=h*dist/fov;
    for(let i=0;i<n;i+=2){
      const j=i*7,k=i*6,x=ps[j],y=ps[j+1],z=ps[j+2];
      const Z=m[2]*x+m[5]*y+m[8]*z+d[2],f=scale/(dist-Z);
      view[k]=w*.5+f*(m[0]*x+m[3]*y+m[6]*z+d[0]);
      view[k+1]=h*.5-f*(m[1]*x+m[4]*y+m[7]*z+d[1]);
      view[k+2]=Z;
      const a=ps[j+3],b=ps[j+4],c=ps[j+5];
      const u=m[0]*a+m[3]*b+m[6]*c,q=m[1]*a+m[4]*b+m[7]*c,r=m[2]*a+m[5]*b+m[8]*c;
      const ao=ps[j+6],kind=data[10*i+9]/254,light=clamp(-.51*u+.69*q+.5*r+.1);
      const rim=Math.pow(1-clamp(r),3)*ao,highlight=Math.pow(clamp(-.302*u+.4*q+.865*r),15)*ao;
      const mul=(.21+.80*ao)*(.46+light*.59)*clamp(1+.005*Math.min(0,Z)-.41*zoom);
      const glint=140*highlight+rim*87;
      view[k+3]=5+(28+189*kind)*mul+glint;
      view[k+4]=16+(127+103*kind)*mul+glint*1.15;
      view[k+5]=43+219*mul+glint*1.33;
      if(scene.tone){
        const amount=scene.tint[i*2]/255,colour=scene.tint[i*2+1]/255;
        const cc=[16+mul*62+rim*65,58+mul*101+rim*85,120+mul*119+rim*75];
        for(let v=0;v<3;v++){
          const white=v===0?170+light*85:v===1?207+light*48:253;
          const bright=scene.accent[v]*(170+light*102)+rim*37;
          view[k+3+v]=lerp(view[k+3+v],lerp(cc[v],lerp(white,bright,colour),amount),scene.tone)
        }
      }
    }
    function tri(A,B,C){
      let x0=view[A],y0=view[A+1],x1=view[B],y1=view[B+1],x2=view[C],y2=view[C+1];
      let dx=x1-x0,dy=y1-y0,ex=x2-x0,ey=y2-y0,den=dx*ey-dy*ex;
      if(den>=-.0001)return;
      let left=Math.max(0,Math.ceil(Math.min(x0,x1,x2))),top=Math.max(0,Math.ceil(Math.min(y0,y1,y2)));
      let right=Math.min(w-1,Math.floor(Math.max(x0,x1,x2))),bottom=Math.min(h-1,Math.floor(Math.max(y0,y1,y2)));
      if(left>right||top>bottom)return;
      dx/=den;dy/=den;ex/=den;ey/=den;
      for(let y=top;y<=bottom;y++){
        let f=(left-x0)*ey-(y-y0)*ex,g=(y-y0)*dx-(left-x0)*dy;
        for(let x=left;x<=right;x++,f+=ey,g-=dy){
          let a=1-f-g;
          if(f<0||g<0||a<0)continue;
          let id=y*w+x,Z=a*view[A+2]+f*view[B+2]+g*view[C+2];
          if(Z<depth[id])continue;
          depth[id]=Z;let o=id*4;
          for(let c=0;c<3;c++)pixels[o+c]=a*view[A+3+c]+f*view[B+3+c]+g*view[C+3+c];
        }
      }
    }
    for(let i=16;i<n;i+=2){
      let a=i*6,b=a+((i%16)===14?-84:12);tri(a,b-96,b);tri(a,a-96,b-96)
    }
    ctx.putImageData(field,0,0);
    const toScreen=q=>{let a=mv(v,sub(q,center)),f=scale/(dist-a[2]);return [w*.5+a[0]*f,h*.5-a[1]*f,f]};
    const palette=[[],['#ffffff','#cfeafd','#3b648b'],['#ffb399','#ed3132','#671025'],['#f9ffff','#7198c3','#173963'],['#dbfeff','#12caff','#0a5aaa'],[],['#ebf9ff','#377fda','#12377d'],['#fff8cb','#ffd257','#92521c']];
    let balls=scene.atoms,bonds=scene.rods;
    for(let i=0;i<bonds.length;i+=12){
      let a=toScreen(bonds.slice(i,i+3)),b=toScreen(bonds.slice(i+4,i+7));
      let col=palette[bonds[i+8]],thick=(a[2]+b[2])*bonds[i+3],hot=bonds[i+10];
      ctx.lineWidth=thick;ctx.strokeStyle=hot>.1?'#5eeaff':col[1];
      ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();
      ctx.lineWidth=thick*.41;ctx.strokeStyle=col[0];ctx.stroke()
    }
    for(let i=0;i<balls.length;i+=12){
      let [x,y,f]=toScreen(balls.slice(i,i+3)),r=balls[i+3]*f;
      if(x<-r||x>w+r||y<-r||y>h+r)continue;
      let c=palette[balls[i+8]];
      const g=ctx.createRadialGradient(x-r*.32,y-r*.44,.006*r,x,y,r);
      g.addColorStop(0,'#ffffff');g.addColorStop(.17,c[0]);g.addColorStop(.42,c[1]);g.addColorStop(.945,c[2]);g.addColorStop(1,c[1]);
      ctx.fillStyle=g;ctx.beginPath();ctx.arc(x,y,r,0,2*PI);ctx.fill()
    }
  }
  return {draw}
}

function annotate(ctx,scene,w,h,screenPixels,opacity=1) {
  ctx.clearRect(0,0,w,h);
  if(opacity<.005)return;
  const {targets,project,time}=scene;
  const position=p=>{let u=project(p);return [u[0]*w,(1-u[1])*h]};
  const aspect=w/h, narrow=aspect<1.38;
  const s=Math.max(13*w/screenPixels,Math.min(w*.036,h*.046));
  const pad=s*.43;
  ctx.save();
  ctx.lineWidth=Math.max(h*.0017,.74*w/screenPixels);
  ctx.lineJoin='round';ctx.lineCap='round';
  ctx.font='500 '+s+'px PZDrawing,"Arial Narrow",Arial,sans-serif';
  ctx.textBaseline='middle';ctx.fillStyle='#fff';ctx.strokeStyle='rgba(234,248,255,.89)';
  ctx.shadowColor='rgba(1,22,54,.86)';ctx.shadowBlur=s*.19;
  function line(path){
    ctx.beginPath();ctx.moveTo(...path[0]);for(let p of path.slice(1))ctx.lineTo(...p);ctx.stroke();
  }
  function mark(p){
    ctx.beginPath();ctx.arc(...p,s*.103,0,6.284);ctx.fill()
  }
  function label(text,x,y,anchor='left'){
    ctx.textAlign=anchor;
    ctx.fillText(text,x,y-s*.04)
  }
  function layer(a){ctx.globalAlpha=opacity*a}
  if(time<2.57){
    layer(1-ease(1.82,2.57,time));
    let q=position(targets.helix);
    let x=w*(narrow?.183:.207),y=h*(narrow?.158:.164);
    line([[x,y],[Math.max(x+s*.99,q[0]-(q[1]-y)*.83),y],q]);mark(q);label('PETase',x-pad,y,'right');
    let b=position(targets.strand);
    let right=narrow?.958:.929;
    let p=[b[0],b[1]-s*.37];
    let textWidth=ctx.measureText('PET chain').width;
    let y0=h*(narrow?.5:.537),end=right*w;
    let x0=end-textWidth-pad;
    if(p[0]<x0-.055*w){
      line([p,[x0-.045*w,y0],[x0,y0]]);
    }else{
      let c=[end-textWidth*.5,y0+.81*s];
      line([c,[c[0],(c[1]+p[1])*.5],p])
    }
    mark(p);label('PET chain',end,y0,'right');
  }
  if(time>4.92&&time<7.24){
    layer(ease(4.92,5.64,time)*(1-ease(6.88,7.22,time)));
    let b=position(blend(targets.acyl,targets.oxygen,.5));
    let from=[b[0]+s*.28,b[1]+s*.45];
    let x=w*(narrow?.647:.661),y=h*(narrow?.723:.710);
    let mid=[from[0]+(y-from[1])*.565,y];
    line([from,mid,[x,y]]);mark(from);label('Ester bond',x+pad,y);
  }
  if(time>8.19&&time<8.835){
    layer(ease(8.19,8.378,time)*(1-ease(8.66,8.835,time)));
    let q=position(targets.water);
    let x=w*(narrow?.783:.777),y=h*.856;
    let p=[q[0]+.071*h,q[1]+.016*h];
    line([p,[x-.061*w,y],[x,y]]);mark(p);label('Water',x+pad,y);
  }
  if(time>12.6){
    layer(ease(12.6,13.37,time));
    let a=position(targets.water),b=position(targets.oxygen);
    let message='Two shorter chains',tx=w*.5,ty=h*.917;
    let ext=ctx.measureText(message).width*.5+pad;
    const l=[a[0]+.25*s,a[1]+.34*s],r=[b[0]-.25*s,b[1]+.34*s];
    line([l,[tx-ext-.89*s,ty],[tx-ext,ty]]);
    line([r,[tx+ext+.89*s,ty],[tx+ext,ty]]);
    mark(l);mark(r);label(message,tx,ty,'center');
  }
  ctx.restore()
}

const root=document.getElementById('plastizyme-inside'),$=s=>root.querySelector(s),each=s=>Array.from(root.querySelectorAll(s));
const top=$('.p-top'),hero=$('.p-plate'),atlas=$('.atlas'),stage=$('.specimen'),lens=$('.lens'),ink=$('.ink'),draw=ink.getContext('2d'),band=$('.band'),strip=$('.strip'),range=$('.trace'),move=$('.motion-control'),reset=$('.center-control'),tip=$('.guide');
const reduce=matchMedia('(prefers-reduced-motion: reduce)');
let surf=$('.facet'),renderer=null,low=false,current='bottle',visible=true,active=false,timer=0,raf=0,last=0,sec=0,az=0,drag=null,block=0,smooth=null;
const intro=$('.answer-copy').textContent,heading=$('.question').textContent;
const home={title:$('h1').innerHTML,body:$('.p-deck').textContent};
const scenes={
 bottle:home,
 enzyme:{title:'One cut in<br>a PET chain',body:'PETase breaks an ester bond, splitting one PET chain in two.',heading:'The active site',detail:'A short stretch of the PET chain fits into a groove on the surface of the enzyme. This brings an ester bond into the active site, where the reaction takes place.'},
 model:{title:'How we use AI',body:'We use different models to study the sequence, shape and stability of PETase.',heading:'Enzyme design',detail:'Two amino acids far apart along the chain can sit side by side in the folded enzyme. We consider both views when evaluating a change.'},
 site:{title:'The active site',body:'Gold marks where PETase acts on a PET chain in the groove.',heading:'One cut in a PET chain',detail:'PETase uses water to split an ester bond. The result is two shorter pieces of the same chain.'}
};
const layers=$('.model-tabs'),note=$('.model-note'),feature=$('.feature-name'),description=$('.feature-copy'),watch=$('.watch');
const hint=$('.chain-hint'),siteControl=$('.open-site'),report=$('#feature-update'),layerButtons=each('[data-layer]');
const firstID=29,lastID=293,siteTime=3.97;
// PDB 6EQE chain A, author numbering. Each interval has nine mesh rings.
// Landmarks describe the reference fold (Joo et al. 2018, figs. 2–4).
// No measured result or prediction is mapped onto a position.
const notes=[
 {id:87,name:'Tyr87',title:'PET binding',copy:'This amino acid helps hold part of the PET chain in the binding groove.'},
 {id:160,name:'Ser160',title:'Active site',copy:'This serine helps split an ester bond in PET. Select Active site to see the reaction.',gold:true},
 {id:203,name:'Cys203',title:'Heat stability',copy:'A sulfur bridge to Cys239 helps PETase hold its shape as it warms.'},
 {id:280,name:'Arg280',title:'Groove edge',copy:'This position sits at the far end of the groove where a long PET chain can bind.'}
];
const gold=[1,.806,.285],coral=[1,.40,.32],neutral=[1,1,1];
let mode='fold',amount=1,tween=0,reactionFromSite=false,announce=0,scrollTimer=0;
const isSite=()=>current==='model'&&mode==='site';
const position=()=>firstID-1+Number(range.value);
const landmark=()=>notes.find(n=>n.id===position());
const markerColor=n=>n?(n.gold?'#ffda74':'#ff9584'):'#fff';
function describe(speak=false){
 const activeSite=isSite(),id=position(),n=landmark(),tag=id>290;
 const pos=n?n.name:'Position '+id;
 const title=n?pos+' · '+n.title:tag?'Expression tag · '+id:pos;
 const body=n?n.copy:tag?'This end of the crystal structure includes part of a tag used in the study.':
  mode==='sequence'?'White follows the amino acids on either side of this position along the chain.':'White shows nearby parts of the folded protein. Follow them back to the chain below.';
 if(feature.textContent!==title)feature.textContent=title;
 const detail=activeSite?'Three amino acids meet here in the folded protein. Drag to turn the view.':body;
 if(description.textContent!==detail)description.textContent=detail;
 note.dataset.mark=activeSite||n?.gold?'gold':n?'paper':'plain';
 note.dataset.active=activeSite?'yes':'no';
 watch.hidden=!activeSite;
 const value=title+', '+range.value+' of 265 positions shown';
 if(range.getAttribute('aria-valuetext')!==value)range.setAttribute('aria-valuetext',value);
 if(speak){
  clearTimeout(announce);
  announce=setTimeout(()=>{report.textContent=activeSite?detail:title+'. '+detail},220);
 }
}
function cpu(){
 const el=surf.cloneNode(false);surf.replaceWith(el);surf=el;low=true;renderer=createDrawing(el,shape,bin);
}
function ready(){
 if(renderer)return;
 try{
  renderer=createOptics(surf,shape,bin,{taps:11,samples:4});
  surf.addEventListener('webglcontextlost',e=>{e.preventDefault();cpu();paint()},{once:true});
 }catch(e){console.warn(e.message);cpu()}
}
const buf=new DataView(bin.buffer);
const seamCache=[];
function centerline(t){
 const q=Math.round(clamp(t)*(shape.n-1));
 if(seamCache[q])return seamCache[q];
 const i=q*shape.sides,p=[0,0,0];
 for(let j=0;j<shape.sides;j++)for(let k=0;k<3;k++)p[k]+=buf.getInt16(10*(i+j)+2*k,true)/(720*shape.sides);
 return seamCache[q]=p
}
// Each cross section shares two weights: the local ribbon and the accent.
// The 3D view uses distance on the displayed mesh, never a model score.
const positions=Array.from({length:shape.n},(_,r)=>centerline(r/(shape.n-1)));
let savedMarks,siteMarks;
function colours(site=false){
 const index=(position()-firstID)*9, key=index+':'+amount;
 if(site&&siteMarks)return siteMarks;
 if(!site&&savedMarks?.key===key)return savedMarks;
 const n=landmark(),focus=positions[index];
 const accent=site||n?.gold?gold:n?coral:neutral;
 const tint=new Uint8Array(shape.n*shape.sides*2),levels=new Float32Array(shape.n);
 for(let r=0;r<shape.n;r++){
  let near,marked;
  if(site){
   const delta=Math.min(Math.abs(r-9*(160-firstID)),Math.abs(r-9*(206-firstID)),Math.abs(r-9*(237-firstID)));
   near=1-ease(5,9,delta);marked=1;
  }else{
   const delta=Math.abs(r-index);
   const p=positions[r],dx=p[0]-focus[0],dy=p[1]-focus[1],dz=p[2]-focus[2];
   near=lerp(1-ease(92,106,delta),1-ease(9,11.5,Math.sqrt(dx*dx+dy*dy+dz*dz)),amount);
   marked=n?1-ease(4.2,7,delta):0;
  }
  levels[r]=near;
  if(near<=0)continue;
  const a=Math.round(255*near),b=Math.round(255*marked);
  for(let j=0,k=r*32;j<16;j++,k+=2){tint[k]=a;tint[k+1]=b}
 }
 const entry={key,tint,accent,levels};
 if(site)siteMarks=entry;else savedMarks=entry;
 return entry
}
function pivotBetween(a,b,u){
 if(u<=0)return a;
 if(u>=1)return b;
 const diff=rot(b,[a[0],a[3],a[6],a[1],a[4],a[7],a[2],a[5],a[8]]);
 const angle=Math.acos(Math.max(-1,Math.min(1,.5*(diff[0]+diff[4]+diff[8]-1))));
 if(angle<.0001)return b;
 const [x,y,z]=unit([diff[5]-diff[7],diff[6]-diff[2],diff[1]-diff[3]]);
 const c=cos(u*angle),v=1-c,s=sin(u*angle);
 return rot([x*x*v+c,y*x*v+z*s,z*x*v-y*s,x*y*v-z*s,y*y*v+c,z*y*v+x*s,x*z*v+y*s,y*z*v-x*s,z*z*v+c],a)
}
function world(a,b,azimuth,fraction){
 if(!fraction){
   const t=isSite()&&!smooth?.approach&&!reactionFromSite?siteTime:phase(a);
   const s=movement(t,b);
   if(azimuth!==0)s.view=rot(ry(azimuth),s.view);
   if(isSite()&&t<5.5){
     Object.assign(s,colours(true));
     s.tone=1-ease(siteTime,5.5,t);
     tintArm(s,t);
   }
   return s
 }
 const u=ease(0,.76,fraction),from=smooth?smooth.face:'model';
 const ref=[0,15,0],spin=rot(ry(smooth?.spin??azimuth),rx(2),ry(1));
 const goal=rot(spin,rz(-12),rx(-23),ry(142));
 const origin=[0,6.3,0];
 const target=68*Math.max(1,1.05/b);
 const s={view:rx(0),frame:goal,center:[0,0,0],shift:sub(origin,mv(goal,ref)),fov:target,dist:121,atoms:[],rods:[],point:[0,0,0,0],time:0,zoom:0,tone:ease(.14,.92,fraction),light:(Number(range.value)-1)/264};
 const site=from==='site';
 Object.assign(s,colours(site&&fraction<.54));
 if(site)s.tone=1-.86*Math.sin(PI*fraction);
 if(u<1){
   const base=movement(site?siteTime:phase(from==='enzyme'?smooth.t:0),b);
   if(site)tintArm(base,siteTime);
   const v=rot(ry(from==='enzyme'||site?smooth.az:0),base.view);
   const first=rot(v,base.frame);
   const pos=pt=>mv(v,sub(pt,base.center));
   const begin=pos(plus(mv(base.frame,ref),base.shift));
   s.frame=pivotBetween(first,goal,u);
   s.shift=sub(blend(begin,origin,u),mv(s.frame,ref));
   s.dist=lerp(base.dist,s.dist,u);s.fov=lerp(base.fov,target,u);
   s.zoom=base.zoom*(1-u);
   const drop=ease(0,.462,fraction);
   if(drop<1&&from!=='bottle'){
     const transfer=(source,out)=>{
       for(let i=0;i<source.length;i+=12){
         let p=pos(source.slice(i,i+3)),q=pos(source.slice(i+4,i+7));
         p[1]-=drop*base.fov*.395;q[1]-=drop*base.fov*.395;
         out.push(...p,(1-drop)*source[i+3],...q,...source.slice(i+7,i+12))
       }
     };
     transfer(base.atoms,s.atoms);transfer(base.rods,s.rods)
   }
 }
 s.aim=p=>{const z=plus(mv(s.frame,p),s.shift),r=s.dist/(s.dist-z[2])/s.fov;return [.5+z[0]*r/b,.5-z[1]*r]};
 return s;
}
// Side-chain artwork in the same display coordinates as the 6EQE ribbon.
const sideChains=[[[-6.567,-2.416,6.131],[-5.438,-1.385,6.183],[-4.629,-1.302,4.897],[-4.392,-2.364,4.265],[-4.243,-0.157,4.528]],[[-6.908,-0.208,2.212],[-6.116,-1.348,1.56],[-4.735,-0.99,1.104],[-3.76,-0.463,1.933],[-2.635,-0.33,1.242],[-2.85,-0.739,0.003],[-4.153,-1.153,-0.107]]];
function tintArm(s,t){
 const scale=1-ease(4.12,4.95,t);
 if(scale<=0)return;
 // The first two spheres are the ribbon ends. The side chain follows.
 for(const k of [2,3])s.atoms[k*12+8]=7;
 s.rods[8]=s.rods[20]=7;
 sideChains.forEach((chain,i)=>{
  const pts=chain.map(p=>plus(mv(s.frame,p),s.shift));
  for(const a of pts.slice(1))s.atoms.push(...a,.315*scale,...a,1,7,0,0,0);
  const links=i?[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6],[6,2]]:[[0,1],[1,2],[2,3],[2,4]];
  for(const [a,b] of links)s.rods.push(...pts[a],.154*scale,...pts[b],1,7,0,0,0)
 })
}
function markSite(s,w,h,d){
 const z=mv(s.view,sub(s.targets.pin,s.center)),scale=h*s.dist/(s.dist-z[2])/s.fov;
 const x=w/2+z[0]*scale,y=h/2-z[1]*scale;
 const font=Math.max(14*d,Math.min(w*.043,h*.059));
 draw.save();
 draw.font='500 '+font+'px PZDrawing, Arial, sans-serif';
 draw.textBaseline='middle';
 draw.lineCap='round';draw.lineJoin='round';draw.lineWidth=1.15*d;
 draw.strokeStyle=draw.fillStyle='#ffdb79';
 draw.shadowBlur=4*d;draw.shadowColor='#032354';
 const r=font*.52;
 draw.beginPath();draw.arc(x,y,r,0,2*PI);draw.stroke();
 const left=x>w*.54,sign=left?-1:1;
 const textY=h*.84,textX=left?w*.12:w*.88;
 draw.textAlign=left?'left':'right';
 const stop=textX-sign*(draw.measureText('Active site').width+font*.42);
 draw.beginPath();draw.moveTo(x+sign*r*.72,y+r*.72);
 draw.lineTo(x+(stop-x)*.64,textY);draw.lineTo(stop,textY);draw.stroke();
 draw.fillText('Active site',textX,textY);draw.restore()
}
function thread(s,w,h,d,f){
 const u=strip.offsetWidth,v=strip.offsetHeight,k=band.getContext('2d');
 const iw=Math.round(u*d),ih=Math.round(v*d);
 if(band.width!==iw||band.height!==ih){band.width=iw;band.height=ih}
 k.setTransform(d,0,0,d,0,0);k.clearRect(0,0,u,v);
 const position=Number(range.value);
 // Positions refer to the displayed chain. The selector carries no prediction data.
 const tickX = i => 8 + (u-16)*i/264;
 const mid=v*.47,lh=Math.min(v*.211,15),selected=s.light;
 const start=strip.offsetLeft,base=strip.offsetTop;
 const unfurl=ease(.32,.91,f),fade=ease(.67,.94,f),inkIn=ease(.72,1,f);
 if(unfurl<1&&f>.16){
   draw.save();draw.lineJoin='round';draw.lineWidth=d*1.15;
   draw.strokeStyle='#d4efff';draw.globalAlpha=.74*ease(.16,.35,f)*(1-fade);
   draw.beginPath();
   for(let i=0;i<265;i++){
     const t=i/264,p=s.aim(centerline(t));
     let k=ease(.21+t*.16,.78+t*.15,f);
     let x=lerp(p[0]*w,d*(start+tickX(i)),k);
     let y=lerp(p[1]*h,d*(base+mid),k);
     if(!i)draw.moveTo(x,y);else draw.lineTo(x,y)
   }
   draw.stroke();draw.restore()
 }
 if(!fade)return;
 k.globalAlpha=fade;
 for(let i=0;i<265;i++){
   const offset=Math.abs(i-(position-1)),major=i%10===0;
   const width=Math.max(1,Math.min(4,Math.round((u-16)*d/264*.46)));
   const light=s.levels[i*9];
   const high=lh*(offset===0?1.16:lerp(major?.65:.45,1.07,light))*fade;
   k.fillStyle=light>.48?'#ffffff':major?'#c6e1ff':'#86afe0';
   k.fillRect(Math.round(tickX(i)*d-width/2)/d,mid-high,width/d,high*2)
 }
 const x=tickX(position-1);
 const colour=markerColor(landmark());
 k.globalAlpha=inkIn;
 for(const n of notes){
  const xp=tickX(n.id-firstID),active=n.id===position+firstID-1;
  k.fillStyle=markerColor(n);
  k.fillRect(xp-1,mid-lh-2,2,2*lh+4);
  const cy=mid+lh+5,r=active?4.65:3.15;
  k.beginPath();
  if(n.gold)k.arc(xp,cy,r,0,PI*2);
  else{k.moveTo(xp,cy-r);k.lineTo(xp+r,cy);k.lineTo(xp,cy+r);k.lineTo(xp-r,cy);k.closePath()}
  k.fill()
 }
 // A fine rule connects one existing position to the corresponding point in the fold.
 k.strokeStyle='#043477';k.lineWidth=4.2;
 k.beginPath();k.moveTo(x,mid-lh-3);k.lineTo(x,mid+lh+4);k.stroke();
 k.strokeStyle=colour;k.lineWidth=2;k.stroke();
 k.beginPath();k.arc(x,mid+lh+4,4.1,0,PI*2);k.fillStyle=colour;k.fill();
 const end=[(x+start)*d,(mid-lh-3+base)*d];
 const p=s.aim(centerline(selected)),from=[p[0]*w,p[1]*h];
 draw.save();draw.globalAlpha=.94*inkIn;draw.lineWidth=Math.max(d*.94,1);
 draw.shadowColor='#043477';draw.shadowBlur=d*2;
 draw.beginPath();draw.strokeStyle=colour;
 draw.moveTo(...from);draw.lineTo(end[0],end[1]-d*12);draw.lineTo(...end);draw.stroke();
 draw.beginPath();draw.arc(...from,5*d,0,2*PI);draw.fillStyle=colour;draw.fill();draw.strokeStyle='#043477';draw.lineWidth=d*1.6;draw.stroke();
 if(landmark()){
   draw.beginPath();draw.arc(...from,8*d,0,2*PI);draw.strokeStyle=colour;draw.lineWidth=d;draw.stroke();
 }
 draw.restore()
}
function paint(f=current==='model'&&!isSite()?1:0){
 if(!visible||current==='bottle'||!stage.clientWidth)return;
 ready();
 const w=stage.clientWidth,h=stage.clientHeight;
 const max=low?760:1400;
 const d=Math.min(2.6,Math.max(2,devicePixelRatio||1),max/w);
 const res=low&&active?Math.min(d,480/w):active?Math.min(d,960/w):d;
 const scene=world(sec,w/h,az,f);
 if(low)surf.classList.toggle('closeup',scene.zoom>.1);
 try{renderer.draw(scene,Math.round(w*res),Math.round(h*res))}catch(e){if(low)throw e;cpu();renderer.draw(scene,Math.round(w*d),Math.round(h*d))}
 const W=Math.round(w*d),H=Math.round(h*d);
 if(ink.width!==W||ink.height!==H){ink.width=W;ink.height=H}
 draw.clearRect(0,0,W,H);
 if(isSite()){
  if(f===0&&!smooth?.approach){
   if(!reactionFromSite)markSite(scene,W,H,d);
   else if(!az)annotate(draw,scene,W,H,w);
  }
 }
 else if(current==='model'&&f>0)thread(scene,W,H,d,f);
 else if(az===0&&f===0)annotate(draw,scene,W,H,w);
 sync()
}
let watchAngle=0;
function sync(){
 const model=current==='model',plain=current==='bottle',turned=Math.abs(az)>.15;
 const end=sec>=duration-.004;
 $('.p-tools').hidden=plain||model;
 move.hidden=model;reset.hidden=!turned;
 move.textContent=active?'Pause':end?'See it again':sec<.08?'See the cut':'Continue';
 tip.hidden=turned||model;
 if(isSite()){
   const action=!reactionFromSite?'Watch the reaction':active?'Pause reaction':end?'Replay reaction':'Continue reaction';
   if(watch.firstChild.nodeValue!==action)watch.firstChild.nodeValue=action;
   watch.lastElementChild.hidden=active;
   const lead=reactionFromSite?'PETase breaks an ester bond, splitting one PET chain in two.':scenes.site.body;
   if($('.p-deck').textContent!==lead)$('.p-deck').textContent=lead;
   const hint=!reactionFromSite?'Three amino acids meet here in the folded protein. Drag to turn the view.':end?'The chain has split in two. The enzyme can take part in another reaction.':'Follow one ester bond as PETase breaks the chain into two shorter pieces.';
   if(description.textContent!==hint)description.textContent=hint;
 }
 stage.setAttribute('aria-label',model&&!reactionFromSite?turned?'Reset protein view':'Rotate the folded enzyme':active?'Pause the cut':end?'See the cut again':'Show the cut');
}
function halt(){
 clearTimeout(timer);timer=0;cancelAnimationFrame(raf);raf=0;last=0;active=false;smooth=null;
 cancelAnimationFrame(tween);tween=0;
 if(mode!=='site')amount=mode==='fold'?1:0;
}
function tick(now){
 if(!active||current!=='enzyme'&&!reactionFromSite||!visible)return;
 if(last)sec=Math.min(duration,sec+Math.min(198,now-last)*.00119);
 last=now;
 if(watchAngle){
  az=watchAngle*(1-ease(0,.65,sec-seconds(siteTime)));
  if(!az)watchAngle=0
 }
 if(sec>=duration)halt();
 paint();
 if(active)raf=requestAnimationFrame(tick);
}
function go(){
 halt();watchAngle=0;az=0;
 if(sec>=duration-.004){sec=0;reactionFromSite=false}
 active=true;sync();raf=requestAnimationFrame(tick)
}
function toggle(){
 if(current==='bottle')return;
 if(isSite()&&reactionFromSite){watchReaction();return}
 if(current==='model'){halt();az=Math.abs(az)>.15?0:-27;paint();return}
 if(active){halt();paint()}else go()
}
function glide(from,entering){
 smooth=from;
 const ms=from.face==='site'?1050:entering?1360:775;
 let origin=0;
 function step(now){
   if(!smooth||!visible)return;
   if(!origin)origin=now;
   const f=clamp((now-origin)/ms);
   if(f>=1){
     smooth=null;paint();
     if(!entering&&active)go()
   }else{
     paint(entering?.00001+f*.99999:1-f);
     raf=requestAnimationFrame(step)
   }
 }
 raf=requestAnimationFrame(step)
}
function setup(){
 const site=isSite(),model=current==='model',plain=current==='bottle',explore=model&&!site;
 const x=site?scenes.site:scenes[current];
 $('h1').innerHTML=x.title;$('.p-deck').textContent=x.body;
 $('#p-place').textContent=$('h1').innerText+' · '+x.body;
 atlas.dataset.face=current;top.dataset.look=current;
 atlas.classList.toggle('cursor-interaction',plain);
 $('.question').textContent=x.heading||heading;
 $('.answer-copy').textContent=x.detail||intro;
 strip.hidden=hint.hidden=!explore;
 layers.hidden=note.hidden=!model;
 stage.disabled=plain;lens.hidden=!plain;
 $('.glass').setAttribute('aria-hidden',String(!plain));
 for(const button of each('.plate-index [data-look]'))button.setAttribute('aria-pressed',String(button.dataset.look===current));
 for(const b of layerButtons)b.setAttribute('aria-pressed',String(mode===b.dataset.layer));
 if(model)describe();
 surf.setAttribute('aria-label',site?'The active site is marked in gold beside the PET chain.':model?'The marker links the folded protein to the strip below. White shows its neighbors '+(mode==='fold'?'in three dimensions.':'along the chain.'):'PETase and a strand of PET. One bond breaks and the two ends separate.');
 sync();
}
function choose(next){
 const previous=current,wasSite=isSite(),wasModel=previous==='model'&&!wasSite;
 const from={face:wasSite?(reactionFromSite?'enzyme':'site'):previous,t:sec,az,spin:wasModel?az:0};
 const wantSite=next==='site';
 halt();drag=null;tracking=null;sticky=wheelTarget=null;reactionFromSite=false;watchAngle=0;
 clearTimeout(scrollTimer);clearTimeout(announce);
 current=wantSite?'model':next;
 if(wantSite)mode='site';
 else if(mode==='site')mode=amount===0?'sequence':'fold';
 sec=0;az=0;
 setup();
 if(current==='bottle')return;
 if(reduce.matches){paint();return}
 active=current==='enzyme';sync();
 if(wantSite){
   if(wasModel)glide({face:'site',az:0,spin:from.az},false);
   else if(previous==='enzyme')openFromCut(from);
   else paint();
   return
 }
 if(next==='model'){glide(from,true);return}
 if(wasModel){glide({face:'enzyme',az:0,t:0,spin:from.az},false);return}
 paint();timer=setTimeout(()=>{if(active)go()},700)
}
function openFromCut(from){
 // Pause at the approach to the cleavage. Never run a cut backwards.
 if(phase(from.t)>=5.6){paint();return}
 const start=performance.now(),t=seconds(siteTime);
 smooth={face:'site'};
 function step(now){
  if(!smooth)return;
  const k=ease(0,690,now-start);
  sec=lerp(from.t,t,k);az=from.az*(1-k);
  if(k>=1){smooth=null;az=0;sec=0;paint();return}
  paint(0);raf=requestAnimationFrame(step)
 }
 smooth.approach=true;
 raf=requestAnimationFrame(step);
}
function watchReaction(){
 if(active){halt();paint();return}
 const beginning=!reactionFromSite||sec>=duration-.004;
 halt();drag=null;reactionFromSite=true;
 if(beginning){
  watchAngle=az;sec=seconds(siteTime)
 }else{az=0;watchAngle=0}
 active=true;
 surf.setAttribute('aria-label','PETase splits one PET chain into two shorter pieces.');
 paint(0);
 raf=requestAnimationFrame(tick);
}
function changeLayer(to){
 if(to===mode&&!smooth){
  if(to==='site'&&reactionFromSite){halt();reactionFromSite=false;sec=az=0;setup();paint()}
  return;
 }
 if(to==='site'){choose('site');return}
 const wasSite=isSite(),startMix=amount,previous={face:reactionFromSite?'enzyme':'site',t:sec,az,spin:0};
 halt();reactionFromSite=false;sec=0;mode=to;setup();
 const goal=mode==='fold'?1:0;
 if(wasSite||reduce.matches){
  amount=goal;
  if(wasSite)az=0;
  if(wasSite&&!reduce.matches)glide(previous,true);
  else paint();
  return
 }
 const start=performance.now();
 function step(t){
  const u=ease(0,320,t-start);
  amount=lerp(startMix,goal,u);paint();
  if(u<1)tween=requestAnimationFrame(step)
 }
 tween=requestAnimationFrame(step)
}
for(const b of layerButtons)b.addEventListener('click',()=>changeLayer(b.dataset.layer));
siteControl.addEventListener('click',()=>{choose('site');watch.focus({preventScroll:true})});
watch.addEventListener('click',watchReaction);
function stepFeature(direction){
 const items=direction>0?notes:notes.slice().reverse();
 const n=items.find(n=>direction*(n.id-position())>0)||items[0];
 selectPosition(n.id,true)
}
$('.prev-feature').addEventListener('click',()=>stepFeature(-1));
$('.next-feature').addEventListener('click',()=>stepFeature(1));
// Arrow keys and screen readers retain access to every position.
// Only horizontal gestures use the soft stops. The page keeps vertical panning.
let tracking=null,sticky=null,wheelTarget=null,wheelAt=0;
function selectPosition(value,speak=false){
 if(current!=='model'||isSite())return;
 halt();range.value=String(Math.round(value)-firstID+1);describe(speak);paint()
}
function magnet(x,speed,px){
 const radius=Math.min(6,6.7/px);
 if(sticky&&speed<.55&&Math.abs(sticky-x)*px<10&&Math.abs(sticky-x)<9)return sticky;
 sticky=null;
 if(speed>.43)return x;
 const n=notes.find(n=>Math.abs(n.id-x)<radius);
 if(n){sticky=n.id;return sticky}
 return x
}
function scrub(e){
 const b=range.getBoundingClientRect(),px=(b.width-16)/(lastID-firstID);
 const target=firstID+clamp((e.clientX-b.left-8)/(b.width-16))*(lastID-firstID);
 const dt=Math.max(1,e.timeStamp-tracking.lastT);
 if(e.type==='pointermove'){
  const velocity=Math.abs(e.clientX-tracking.lastX)/dt;
  tracking.speed=velocity*.78+tracking.speed*.22;
 }
 tracking.lastX=e.clientX;tracking.lastT=e.timeStamp;
 const snap=magnet(target,tracking.speed,px);
 if(Math.round(snap)!==position()||smooth)selectPosition(snap)
}
// Pointer gestures belong to the strip. The native range remains keyboard
// accessible without a second touch event overwriting the settled value.
strip.addEventListener('click',e=>{if(e.target!==range)e.preventDefault()});
strip.addEventListener('pointerdown',e=>{
 if(e.button||!e.isPrimary)return;
 e.preventDefault();
 sticky=null;clearTimeout(scrollTimer);wheelTarget=null;
 tracking={id:e.pointerId,lastX:e.clientX,lastY:e.clientY,lastT:e.timeStamp,speed:0,pending:e.pointerType==='touch'};
 strip.setPointerCapture(e.pointerId);
 if(!tracking.pending){range.focus({preventScroll:true});scrub(e)}
});
strip.addEventListener('pointermove',e=>{
 if(!tracking||tracking.id!==e.pointerId)return;
 if(tracking.pending){
   const dx=Math.abs(e.clientX-tracking.lastX),dy=Math.abs(e.clientY-tracking.lastY);
   if(dy>dx&&dy>5){tracking=null;return}
   if(dx<3)return;
   tracking.pending=false;
 }
 e.preventDefault();scrub(e)
});
for(const kind of ['pointerup','pointercancel','lostpointercapture'])strip.addEventListener(kind,e=>{
 if(!tracking||tracking.id!==e.pointerId)return;
 if(kind==='pointerup'&&tracking.pending)scrub(e);
 tracking=null;sticky=null;describe(true)
});
range.addEventListener('input',()=>{if(!tracking)selectPosition(position())});
range.addEventListener('keydown',e=>{
 if(e.key==='PageUp'||e.key==='PageDown'){
  e.preventDefault();stepFeature(e.key==='PageUp'?1:-1)
 }
});
strip.addEventListener('wheel',e=>{
 const dx=e.deltaX||(e.shiftKey?e.deltaY:0);
 if(!dx||Math.abs(dx)<Math.abs(e.deltaY)&&!e.shiftKey)return;
 e.preventDefault();
 const speed=Math.abs(dx)/Math.max(12,e.timeStamp-wheelAt);
 wheelAt=e.timeStamp;
 const px=(range.clientWidth-16)/(lastID-firstID);
 wheelTarget=Math.max(firstID,Math.min(lastID,(wheelTarget??position())+dx*(e.deltaMode?12:1)/px*.48));
 const x=magnet(wheelTarget,speed,px);
 if(Math.round(x)!==position())selectPosition(x);
 clearTimeout(scrollTimer);scrollTimer=setTimeout(()=>{sticky=wheelTarget=null;describe(true)},165)
},{passive:false});
move.addEventListener('click',toggle);
reset.addEventListener('click',()=>{halt();az=0;paint();stage.focus({preventScroll:true})});
stage.addEventListener('click',e=>{if(e.detail===0||performance.now()>=block)toggle()});
stage.addEventListener('pointerdown',e=>{
 if(e.button||!e.isPrimary)return;
 drag={id:e.pointerId,start:e.clientX,y:e.clientY,az,live:false};stage.setPointerCapture(e.pointerId)
});
function turn(angle){
 // The whole fold can turn through 360°. Keep the bond in view in close-up.
 if(current!=='model'||isSite())return Math.max(-57,Math.min(57,angle));
 return angle-360*Math.round(angle/360)
}
stage.addEventListener('pointermove',e=>{
 if(!drag||drag.id!==e.pointerId)return;
 const dx=e.clientX-drag.start,dy=e.clientY-drag.y;
 if(!drag.live&&(Math.abs(dx)<5||Math.abs(dx)<Math.abs(dy)))return;
 if(!drag.live){halt();drag.live=true}
 az=turn(drag.az+dx/stage.clientWidth*150);paint();
});
for(let key of ['pointerup','pointercancel','lostpointercapture'])stage.addEventListener(key,e=>{
 if(!drag||drag.id!==e.pointerId)return;
 if(drag.live)block=performance.now()+380;
 drag=null
});
stage.addEventListener('keydown',e=>{
 if(!['ArrowLeft','ArrowRight','Home'].includes(e.key))return;
 e.preventDefault();halt();az=e.key==='Home'?0:turn(az+(e.key==='ArrowRight'?8:-8));paint()
});
let pending=0;
function resized(){if(!pending)pending=requestAnimationFrame(()=>{pending=0;if(visible&&!active&&!smooth)paint()})}
if(typeof ResizeObserver!=='undefined'){let ro=new ResizeObserver(resized);ro.observe(stage)}else window.addEventListener('resize',resized);
document.addEventListener('visibilitychange',()=>{if(document.hidden&&(active||smooth)){halt();paint()}});
if(reduce.addEventListener)reduce.addEventListener('change',()=>{if(reduce.matches){halt();paint()}});

  return view => { if(view !== current || isSite() && view==='model') choose(view); };
 }
})();

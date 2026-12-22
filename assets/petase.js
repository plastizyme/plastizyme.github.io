// Plastizyme • surface, ribbon and close-up atoms follow PDB 6EQE, chain A.
// The camera is calibrated in length. The PET surface and the sequence of
// events are illustrations. The Challenge graph is independent sample data.
(()=>{
'use strict';
const root=document.getElementById('plastizyme-inside');
const $=s=>root.querySelector(s);
const research=!!$('.is-home'),panel=$('.p-plate');
const mainButton=$('.p-cut'),canvas=$('.glass'),ink=$('.p-overlay'),inkView=ink;
const control=$('.p-control'),status=$('.p-plate [role=status]'),draw=ink?.getContext('2d');
const stage=$('.p-protein'),strip=$('.p-strip'),range=$('.p-strip input'),band=$('.p-rail');
const reveal=$('.explore'),extra=$('#p-tools'),holder=$('.p-specimen');
const reduce=window.matchMedia('(prefers-reduced-motion: reduce)');
let anchor=null,amount=1,angle=0;
function observeSize(element,callback){
 if('ResizeObserver' in window)new ResizeObserver(callback).observe(element);
 else window.addEventListener('resize',callback);
 if(document.fonts)document.fonts.ready.then(callback);
}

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
// The optional surface uses the same rigid frame and angstrom units as
// the 6EQE ribbon. PZ02 packs each surface-net cell into ten bytes.
// Its three crossing flags reconstruct the mesh without a triangle download.
let envelope=null;
function unpackSurface(bin){
 const data=new DataView(bin);
 if(data.getUint32(0)!==0x505a3032)throw Error('Unknown surface');
 const n=data.getUint16(4,true),count=data.getUint32(8,true);
 const a=data.getUint16(12,true),b=data.getUint16(14,true);
 if(n!==21148||count!==127764||a!==280||b!==272||bin.byteLength!==32+n*10+a*8+b*4)throw Error('Incomplete surface');
 const d=data.getFloat32(16,true),origin=[20,24,28].map(k=>data.getFloat32(k,true));
 const cell=new Uint8Array(bin,32,n*10),mesh=new Uint8Array(n*10),xyz=new DataView(mesh.buffer);
 const faces=new Uint16Array(count),map=new Int32Array(80*80*80),axes=[6400,80,1];
 function length2(i,j){
  let v=0;
  for(let q=0;q<6;q+=2){
   const r=xyz.getInt16(i*10+q,true)-xyz.getInt16(j*10+q,true);v+=r*r
  }
  return v
 }
 let j=0;
 for(let i=0,k=0;i<n;i++,k+=10){
  const key=cell[k]*6400+cell[k+1]*80+cell[k+2];
  map[key]=i;
  for(let q=0;q<3;q++){
   const p=origin[q]+d*(cell[k+q]+cell[k+q+3]/127-.5);
   xyz.setInt16(k+2*q,Math.round(720*p),true)
  }
  mesh[k+6]=cell[k+6];mesh[k+7]=cell[k+7];mesh[k+8]=cell[k+8];
  const edges=cell[k+9];
  for(let q=0;q<3;q++){
   if(!(edges&(1<<q)))continue;
   const u=axes[(q+1)%3],v=axes[(q+2)%3];
   let A=i,B=map[key-u],C=map[key-u-v],D=map[key-v];
   if(edges&(8<<q)){const t=B;B=D;D=t}
   if(length2(A,C)>length2(B,D)){const t=A;A=B;B=C;C=D;D=t}
   faces[j++]=A;faces[j++]=B;faces[j++]=C;faces[j++]=C;faces[j++]=D;faces[j++]=A
  }
 }
 if(j!==count)throw Error('Invalid surface');
 const pts=[],links=[];
 let p=32+10*n;
 for(let i=0;i<a;i++,p+=8){
  const point=[0,2,4].map(k=>data.getInt16(p+k,true)/720);
  pts.push({point,element:data.getInt16(p+6,true),r:length3(point)})
 }
 for(let i=0;i<b;i++,p+=4)links.push([data.getUint16(p,true),data.getUint16(p+2,true)]);
 return {mesh,faces,n,pts,links}
}
// Idealized PET heavy-atom model. Build one trans repeat from bond
// lengths (angstroms) and angles, then align its 3D translation to X.
// Rotations later in the shot are about bonds, preserving their lengths.
function buildPolymer(count=8){
 const atoms=[],links=[];
 const ray=(r,a)=>[r*cos(a*rads),r*sin(a*rads),0];
 const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
 const ring=1.395,cx=ring+1.484,carbonyl=ray(1.218,55.6),ester=ray(1.342,-68.5);
 const alkoxy=ray(1.431,-6),tau=37*rads,phi=71.5*rads;
 const bridge=plus(ray(1.518*cos(phi),-6),ray(1.518*sin(phi)*cos(tau),-96));
 bridge[2]=1.518*sin(phi)*sin(tau);
 const step=plus(mult(plus([cx,0,0],plus(ester,alkoxy)),2),bridge);
 const U=unit(step),V=unit(cross([0,0,1],U)),W=cross(U,V);
 const atom=(p,type=1)=>{atoms.push({u:dot(p,U),v:dot(p,V),w:dot(p,W),type});return atoms.length-1};
 const bond=(a,b,type=1)=>links.push([a,b,type]);
 let last=-1,acyl,leaving,carb;
 for(let i=-count;i<=count;i++){
  const center=mult(step,i),mid=sub(center,[cx,0,0]),from=sub(mid,[cx,0,0]);
  const a=atom(from),ao=atom(sub(from,carbonyl),2),z=[];
  bond(a,ao,2);if(last>=0)bond(last,a);
  for(let j=0;j<6;j++)z.push(atom(plus(mid,ray(ring,j*60))));
  for(let j=0;j<6;j++)bond(z[j],z[(j+1)%6],j%2===0?3:1);
  const c=atom(center),o=atom(plus(center,carbonyl),2),b=atom(plus(center,ester),2);
  bond(z[3],a);bond(z[0],c);bond(c,o,2);bond(c,b,i===0?4:1);
  const P=plus(center,plus(ester,alkoxy)),Q=plus(P,bridge);
  const d=atom(P),e=atom(Q),f=atom(plus(Q,alkoxy),2);
  bond(b,d);bond(d,e);bond(e,f);last=f;
  if(i===0){acyl=c;leaving=b;carb=o}
 }
 return {atoms,links,acyl,leaving,carb,repeat:length3(step)}
}
const pet=buildPolymer(),extended=buildPolymer(22);
function flex(points,begin,end,i,j,angle){
 const origin=points[i], u=unit(sub(points[j],origin)),a=angle*rads;
 const x=cos(a),y=sin(a);
 for(let q=begin;q<end;q++){
   const p=points[q],a=p[0]-origin[0],b=p[1]-origin[1],c=p[2]-origin[2];const i=u[1]*c-u[2]*b,j=u[2]*a-u[0]*c,k=u[0]*b-u[1]*a;
   p[0]=origin[0]+(a+(i*y+(u[1]*k-u[2]*j)*(1-x)));p[1]=origin[1]+(b+(j*y+(u[2]*i-u[0]*k)*(1-x)));p[2]=origin[2]+(c+(k*y+(u[0]*j-u[1]*i)*(1-x)));
 }
}
function bends(t,pet){
 const pts=pet.atoms.map(({u,v,w})=>[u,v,w]);
 for(let j=0;j<8;j++){
  const w=j%2?-1:1;
  for(let sign of [1,-1]){
    const r=pet.leaving+(sign===1?j:-1-j)*14;
    const damp=j===0?.37:j===1?.84:1;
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
const centralChain=pet; function movement(t,aspect,setting={}){
 const pet=setting.wider>1.15?extended:centralChain; const atoms=[],rods=[];
 const step=(a,b)=>ease(a,b,t);
 const approach=step(.42,4.79), zoom=step(1.98,5.72)*(1-step(9.9,13.35)), exit=step(9.41,13.85);
 const bind=step(6.52,7.09)*(1-step(9.07,9.83)), cut=7.1, wet=9.07;
 // Open a visible gap while the camera still holds the same scale.
 const u=clamp((t-cut)/1.38),apart=u*u*(3-2*u),free=step(wet,11.98),retreat=step(9.65,13.82);
 const th=setting.phi??166,high=setting.pitch??-29;
 const frame=rot(rz(-5*(1-approach)+exit*3),rx(high-3*(1-approach)-exit*6),ry(th-22*(1-approach)-step(9.34,14.55)*18));
 const shift=[1.3*(1-approach)-exit*.2-.32*(1-bind),1.319+13.85*(1-approach)+1.18*(1-bind)+14.94*retreat,-.41-4.3*(1-approach)-3.4*exit];
 if(setting.lift){shift[1]+=setting.lift;shift[0]+=setting.lift*.125;} const view=rot(rz(-1.52+zoom*2.8-exit*.38),rx(-4+zoom*7.5-4*exit),ry(-9+step(.0,9.5)*15-4.7*exit));
 const center=[.61*zoom-.71*retreat+.24*sin(t*.56),0,-5.5+zoom*5.7];
 const detail=13.6-4.55*step(4.24,5.91)+3.65*step(8.07,9.78);
 let fov=mixRoot(71.4-13.4*approach+exit*16.3,detail,zoom)*(aspect<1.41?Math.pow(1.41/aspect,.69):1);
 const dist=47+fov*1.12;
 center[1]=fov*(.300-.243*zoom)-1.7*step(9.65,11.7)+.22*exit;
 if(setting.wider)fov*=setting.wider; function project(p){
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
 const surface=(1-.62*step(.60,2.87))*(1-step(2.45,3.96))+step(10.55,13.92);
 const visible=envelope?1-ease(.035,.475,surface):1;
 const hero=t>2.95&&t<10.7;
 if(visible>.01){
  for(let p of shape.ends)sphere(A(p),.405*visible,6);
  sphere(arm[0],.376*visible*step(3.64,4.58)*(1-step(10.26,11.39)),8);
  sphere(arm[1],.46*visible,hero?7:6);
  sphere(arm[2],.442*visible,hero?7:6);
  bar(arm[0],arm[1],.179*visible,hero?7:6);
  bar(arm[1],arm[2],.188*visible,hero?7:6);
 }
 const tilt=setting.tilt??-159;
 const basis=rot(rz(.6-3.75*zoom+2*exit),rx(tilt+8.4*sin(t*.44)),ry(-1.1+2.75*sin(t*.58)));
 const leftTurn=rot(rz(free*1.6-exit*4.7),ry(-6*free),rx(-9*free)),rightTurn=rot(rz(5.15*apart-6.9*exit),rx(15*apart),ry(-8*exit));
 let ls=[-4.5*free-7*retreat,-1.83*free+.7*exit,1.32*free+1.52*exit],rs=[3.84*apart+7.2*exit,-1.25*apart-.95*exit,1.26*apart+1.9*exit];
 const chain=(t===0?(pet.initial??=bends(0,pet)):bends(t,pet)).map(p=>mv(basis,p));
 let pivot=chain[pet.leaving];
 const pos=chain.map((p,i)=>{
   return i<pet.leaving?plus(mv(leftTurn,p),ls):plus(plus(mv(rightTurn,sub(p,pivot)),pivot),rs);
 });
 const C=pos[pet.acyl],O=pos[pet.leaving];
 const hot=step(4.98,5.84)*(1-step(cut,7.39));
 let pFactor=1+.36*(1-zoom);
 for(let [i,a] of pet.atoms.entries()){
   if(Math.abs(a.u)>fov*aspect*.91+9)continue;
   sphere(pos[i],(a.type===1?.445:.482)*pFactor,a.type,(i===pet.leaving||i===pet.acyl)?.29*hot:0);
 }
 for(let [i,j,k] of pet.links){
   if(Math.abs(pet.atoms[i].u)>fov*aspect*.91+10)continue;
   let a=pos[i],b=pos[j],d=sub(b,a);
   if(k===4){
     if(t<cut)bar(a,b,(.185+hot*.038)*pFactor,hot>.04?4:3,hot);
   }else if(k===1)bar(a,b,.15*pFactor);
   else {
     const first=i-i%14+2;
     const normal=cross(sub(pos[first+1],pos[first]),sub(pos[first+2],pos[first]));
     let n=unit(cross(d,normal));
     let span=mult(n,(k===2?.143:.129)*pFactor);
     bar(plus(a,span),plus(b,span),.087*pFactor);bar(sub(a,span),sub(b,span),.087*pFactor);
   }
 }
 const flash=exp(-Math.pow((t-cut)/.19,2));
 // Keep the short-lived enzyme attachment distinct from the bond that broke.
 if(t>=cut&&t<wet)bar(arm[2],C,.143,8);
 const tip=plus(C,mv(leftTurn,pivot)),water=step(7.45,wet);
 const inlet=blend([2.57,-6.65,2.52],tip,water);
 inlet[0]+=.732*sin(water*PI);
 const W=t>=wet?tip:inlet;
 if(t>7.44){
   let fade=step(7.44,7.64);
   sphere(W,.466*pFactor*fade,2);
   if(t<wet){
     let wh=1-step(8.515,8.986);
     let lift=rot(rz(22-52*water),rx(-7+water*33),ry(6-16*water));
     for(let d of [-1,1]){
       let pos=plus(W,mv(lift,[d*.756*wh,-.586*wh,0]));
       sphere(pos,.254*wh,1);bar(W,pos,.115*wh,3);
     }
   }else bar(C,W,.156*pFactor)
 }
 const pin=project(blend(C,sub(O,rs),.5));
 const point=[...pin,.41*hot+.53*flash,0];
 return {chain:pos,time:t,surface,view,center,frame,shift,atoms,rods,fov,dist,zoom,point,project,targets:{acyl:C,oxygen:O,pin:arm[2],water:W,helix:A([7.0194,14.4347,-22.1153]),strand:pos[pet.leaving+42]}};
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
    float recess=mood.y*(.54+.28*smoothstep(1.,7.8,behind));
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
    if(m>3.5&&m<4.5){tint=vec3(1.,.71,.08);shade=vec3(.49,.17,.016);}
    if(m>4.5&&m<5.5){tint=vec3(.95,.99,1.);shade=vec3(.074,.34,.7);}
    if(m>5.5&&m<6.5){tint=vec3(.22,.48,.88);shade=vec3(.017,.08,.26);}
    if(m>6.5&&m<7.5){
      float focus=smoothstep(4.86,5.82,mood.x);
      tint=mix(vec3(1.,.77,.18),vec3(.44,.78,1.),focus);
      shade=mix(vec3(.55,.23,.02),vec3(.03,.19,.45),focus);
    }
    if(m>7.5){
      tint=m<8.5?vec3(.4,.68,.98):m<9.5?vec3(.18,.65,.99):m<10.5?vec3(.95,.37,.43):vec3(.87,.71,.42);
      shade=vec3(.03,.17,.44);
    }
    c=mix(shade,tint,.107+pow(K,.83)*.879);
    c+=vec3(.04,.131,.28)*F+vec3(.70,.87,1.)*(.74*E+.53*strip+.39*base);
    float spec=gls(dot(r,key),53.);
    c+=vec3(.86,.96,1.)*(.32*gls(dot(r,normalize(vec3(-.89,.445,.13))),43.)+.22*gls(dot(r,normalize(vec3(.94,-.29,-.12))),22.));
    c+=vec3(1.)*(spec*.74+sky*.136+box*.21)+vec3(.52,.8,1.)*fres*.54;
    c*=ambient;
    c=mix(c,vec3(.013,.084,.235),material.w);
    c+=strength*vec3(.37,.22,.054);
  }
  // Gentle shoulder rolloff keeps the porcelain highlights out of clipping.
  c=min(c,vec3(.89))+.106*(1.-exp(-max(vec3(.0),c-.89)*8.9));
  float coc=m<.5?mix(.011,.089,mood.y)*max(0.,abs(P.z)-2.85)+mood.y*.47:mix(.023,.086,mood.y)*max(0.,abs(P.z)-3.25);
  if(m>.5)coc=max(coc,material.w*1.09);
  col=vec4(c,clamp(coc,0.,1.));
}`;
  const surfaceFS=`#version 300 es
precision highp float;
in vec3 P,N;
in float ambient;
uniform vec4 cam;
uniform float opacity;
out vec4 col;
void main(){
 vec3 n=normalize(N),v=normalize(vec3(0.,0.,cam.z)-P);
 float ao=ambient;
 float facing=clamp(dot(n,v),0.,1.);
 float key=clamp(.13+dot(n,normalize(vec3(-.54,.72,.56))),0.,1.);
 float glow=pow(max(dot(n,normalize(vec3(.72,.53,-.39))),0.),2.);
 float rim=pow(1.-facing,3.);
 vec3 h=normalize(normalize(vec3(-.57,.83,.50))+v);
 float soft=pow(max(dot(n,h),0.),12.);
 float gloss=pow(max(dot(n,h),0.),45.);
 float reflected=pow(max(dot(n,normalize(vec3(.44,-.81,.39))),0.),6.);
 vec3 c=mix(vec3(.007,.059,.19),vec3(.22,.54,.91),(.13+.87*ao)*(.29+.76*key));
 c+=vec3(.20,.235,.29)*key*ao+vec3(.045,.09,.22)*reflected*ao;
 c+=vec3(.51,.83,1.)*(.53*glow+.66*rim)*ao;
 c+=vec3(.84,.945,1.)*(.28*soft+.32*gloss)*ao;
 c*=.71+.29*ao;
 c=mix(c,vec3(.015,.09,.27),min(.41,.011*max(-P.z-1.,0.)));
 col=vec4(c,opacity>=1.?0.:opacity);
}
`;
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
 color+=vec3(1.,.72,.22)*(exp(-r*380.)*.31+exp(-r*2350.)*.55)*flare.z;
 
 color+=(g-.5)*.003;
 float edge=smoothstep(0.,.146,min(uv.y,1.-uv.y));
 color=mix(vec3(4.,52.,119.)/255.,color,mix(1.,edge,smoothstep(0.,.017,mood.y)));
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
    const uniforms={};for(let k of ['cam','view','center','mood','shift','frame','flare','accent','opacity'])uniforms[k]=gl.getUniformLocation(pr,k);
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
  const fold=makeFold();let surface;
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
    if(!envelope||scene.surface!==1)gl.drawElements(gl.TRIANGLES,fold.n,gl.UNSIGNED_SHORT,0);
    // At molecular scale the ribbon is a context layer. The selected
    // atoms and the chain share a fresh depth buffer in the cutaway.
    if(scene.surface!==undefined)gl.clear(gl.DEPTH_BUFFER_BIT);
    apply(body);
    for(let [m,data] of [[spheres,atoms],[tubes,rods]]){
      if(data.length===0)continue;
      gl.bindVertexArray(m.obj);gl.bindBuffer(gl.ARRAY_BUFFER,m.inst);
      gl.bufferSubData(gl.ARRAY_BUFFER,0,new Float32Array(data));
      gl.drawElementsInstanced(gl.TRIANGLES,m.n,gl.UNSIGNED_SHORT,0,data.length/12);
    }
    if(scene.surface>0&&envelope){
      if(!surface){
        const obj=gl.createVertexArray();gl.bindVertexArray(obj);
        buf(envelope.mesh);
        attr(0,3,gl.SHORT,false,10,0);attr(1,4,gl.UNSIGNED_BYTE,true,10,6);
        element(envelope.faces);
        surface={obj,n:envelope.faces.length,shader:compile(ribbonVS,surfaceFS)}
      }
      apply(surface.shader);
      gl.bindVertexArray(surface.obj);
      gl.uniform1f(surface.shader[1].opacity,scene.surface);
      if(scene.surface<1){
        // Resolve the closest surface before blending. This keeps the far
        // wall and overlapping lobes from printing through the glass.
        gl.colorMask(false,false,false,false);
        gl.drawElements(gl.TRIANGLES,surface.n,gl.UNSIGNED_SHORT,0);
        gl.colorMask(true,true,true,true);
        gl.depthFunc(gl.EQUAL);gl.enable(gl.BLEND);
        gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ZERO,gl.ONE)
      }
      gl.drawElements(gl.TRIANGLES,surface.n,gl.UNSIGNED_SHORT,0);
      gl.disable(gl.BLEND);gl.depthFunc(gl.LESS)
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
  const ctx=canvas.getContext('2d',{alpha:false,willReadFrequently:true});
  const n=shape.sides*shape.n,foldView=new Float32Array(n*6);
  let under;
  const ocean=new Uint32Array(new Uint8Array([4,52,119,255]).buffer)[0];
  let field,clear,depth;
  function decode(data,n){
   const ps=new Float32Array(n*7),ds=new DataView(data.buffer,data.byteOffset,data.byteLength);
   for(let i=0;i<n;i++){
    let o=i*10,j=i*7,a=data[o+6]/127.5-1,b=data[o+7]/127.5-1,c=1-Math.abs(a)-Math.abs(b);
    if(c<0){let tmp=a;a=(1-Math.abs(b))*Math.sign(a);b=(1-Math.abs(tmp))*Math.sign(b)}
    let m=Math.hypot(a,b,c);
    ps.set([ds.getInt16(o,true)/720,ds.getInt16(o+2,true)/720,ds.getInt16(o+4,true)/720,a/m,b/m,c/m,data[o+8]/255],j);
   }
   return ps
  }
  const ps=decode(data,n);
  function draw(scene,w,h){
    const {view:v,frame,shift,center,dist,fov,zoom}=scene;
    const shell=scene.surface>0?envelope:null;
    let view=foldView;
    if(w!==canvas.width||h!==canvas.height||!field){
      canvas.width=w;canvas.height=h;depth=new Float32Array(w*h);
      field=ctx.createImageData(w,h);
      clear=new Uint32Array(field.data.buffer);
    }
    // Repaint the entire silhouette, including pixels uncovered by a turn.
    clear.fill(ocean);
    const pixels=field.data;depth.fill(-1000);
    const m=rot(v,frame),d=mv(v,sub(shift,center)),scale=h*dist/fov;
    if(!shell||scene.surface<1)for(let i=0;i<n;i+=2){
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
      if(zoom>0){
        const fade=.72*zoom*zoom;
        view[k+3]=lerp(view[k+3],5,fade);
        view[k+4]=lerp(view[k+4],39,fade);
        view[k+5]=lerp(view[k+5],94,fade)
      }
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
    if(!shell||scene.surface<1)for(let i=16;i<n;i+=2){
      let a=i*6,b=a+((i%16)===14?-84:12);tri(a,b-96,b);tri(a,a-96,b-96)
    }
    if(shell){
     // The blue exterior is shaded from the surface normal and the local
     // occlusion baked into each vertex. Use a single front layer at any opacity.
     if(!shell.source){
      shell.source=decode(shell.mesh,shell.n);
      shell.projected=new Float32Array(shell.n*6)
     }
     const out=shell.projected,pts=shell.source;
     for(let i=0,j=0,k=0;i<shell.n;i++,j+=7,k+=6){
      const x=pts[j],y=pts[j+1],z=pts[j+2];
      const X=m[0]*x+m[3]*y+m[6]*z+d[0],Y=m[1]*x+m[4]*y+m[7]*z+d[1],Z=m[2]*x+m[5]*y+m[8]*z+d[2];
      const f=scale/(dist-Z);
      out[k]=w*.5+X*f;out[k+1]=h*.5-Y*f;out[k+2]=Z;
      const a=pts[j+3],b=pts[j+4],c=pts[j+5],ao=pts[j+6];
      const u=m[0]*a+m[3]*b+m[6]*c,q=m[1]*a+m[4]*b+m[7]*c,r=m[2]*a+m[5]*b+m[8]*c;
      const key=clamp(.13-.509*u+.679*q+.528*r),glow=clamp(.738*u+.544*q-.40*r);
      const edge=1-clamp(r-(u*X+q*Y)/(dist-Z)),rim=edge*edge*edge;
      const dot=clamp(-.292*u+.427*q+.856*r),p=dot*dot,p4=p*p,p12=p4*p4*p4;
      const spec=(.28*p12+.32*p12*p12*p12*p12)*ao;
      const sky=clamp(.44*u-.81*q+.39*r),g=sky*sky;
      const secondary=g*g*g*ao,ref=(.53*glow*glow+.66*rim)*ao;
      const bright=(.13+.87*ao)*(.29+.76*key);
      const l=key*ao,fog=Math.min(.41,.011*Math.max(-Z-1,0)),factor=(.71+.29*ao)*(1-fog);
      out[k+3]=(2+54*bright+51*l+12*secondary+130*ref+215*spec)*factor+4*fog;
      out[k+4]=(15+123*bright+60*l+23*secondary+212*ref+241*spec)*factor+23*fog;
      out[k+5]=(48+184*bright+74*l+56*secondary+255*ref+255*spec)*factor+69*fog
     }
     const tris=shell.faces;
     if(scene.surface<1){
      if(!under||under.length!==pixels.length)under=new Uint8ClampedArray(pixels.length);
      under.set(pixels)
     }
     view=out;
     for(let i=0;i<tris.length;i+=3)tri(tris[i]*6,tris[i+1]*6,tris[i+2]*6);
     view=foldView;
     if(scene.surface<1){
      const a=scene.surface,b=1-a;
      for(let i=0;i<pixels.length;i+=4){
       if(pixels[i+2]===under[i+2]&&pixels[i+1]===under[i+1]&&pixels[i]===under[i])continue;
       for(let c=i;c<i+3;c++)pixels[c]=a*pixels[c]+b*under[c]
      }
     }
    }
    ctx.putImageData(field,0,0);
    const toScreen=q=>{let a=mv(v,sub(q,center)),f=scale/(dist-a[2]);return [w*.5+a[0]*f,h*.5-a[1]*f,f]};
    const palette=[[],['#fff','#e2eefb','#45678c'],['#ffb69e','#f04037','#790d1d'],['#fff','#a1c1de','#224c7a'],['#ffeea3','#ffbc39','#862f06'],[],['#ebf9ff','#377fda','#12377d'],['#fff5b9','#ffc34d','#974313'],['#b3daff','#528bce','#1d4071'],['#92e7ff','#2d91d9','#043466'],['#ffc9d9','#d97798','#532956'],['#ecd6b4','#c3aa87','#735952']];
    if(scene.time>4.86){
      const f=ease(4.86,5.82,scene.time);
      palette[7]=[[255,245,185],[255,195,77],[151,67,19]].map((a,i)=>{
        const cool=[[209,242,255],[101,184,255],[21,71,132]][i];
        return 'rgb('+blend(a,cool,f).map(Math.round).join(',')+')'
      })
    }
    const balls=scene.atoms,bonds=scene.rods;
    function sticks(start,end,back){
     for(let i=start;i<end;i+=12){
      const a=toScreen(bonds.slice(i,i+3)),b=toScreen(bonds.slice(i+4,i+7)),k=bonds[i+8];
      const col=palette[k],thick=(a[2]+b[2])*bonds[i+3],dx=b[0]-a[0],dy=b[1]-a[1];
      const len=Math.sqrt(dx*dx+dy*dy);
      if(len<.001||Math.max(a[0],b[0])<-thick||Math.min(a[0],b[0])>w+thick||Math.max(a[1],b[1])<-thick||Math.min(a[1],b[1])>h+thick)continue;
      ctx.globalAlpha=back?1-bonds[i+11]:1;
      if(thick>3){
        const t=.5*thick/len*(dx<0?-1:1),i0=dy*t,j0=-dx*t;
        const g=ctx.createLinearGradient(a[0]+i0,a[1]+j0,a[0]-i0,a[1]-j0);
        g.addColorStop(0,col[1]);g.addColorStop(.28,col[0]);g.addColorStop(.52,col[1]);g.addColorStop(.92,col[2]);g.addColorStop(1,col[1]);
        ctx.strokeStyle=g
      }else ctx.strokeStyle=col[1];
      ctx.lineWidth=thick;
      ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke()
     }
    }
    function spheres(start,end,back){
     const order=[];
     for(let i=start;i<end;i+=12){
      const [x,y,f]=toScreen(balls.slice(i,i+3)),r=balls[i+3]*f;
      if(x<-r||x>w+r||y<-r||y>h+r)continue;
      order.push({i,x,y,f,r})
     }
     order.sort((a,b)=>a.f-b.f);
     for(const {i,x,y,r} of order){
      const c=palette[balls[i+8]];
      ctx.globalAlpha=back?1-balls[i+11]:1;
      const g=ctx.createRadialGradient(x-r*.31,y-r*.43,.006*r,x,y,r);
      g.addColorStop(0,'#fff');g.addColorStop(.12,c[0]);g.addColorStop(.38,c[1]);g.addColorStop(.883,c[2]);g.addColorStop(1,c[1]);
      ctx.fillStyle=g;ctx.beginPath();ctx.arc(x,y,r,0,2*PI);ctx.fill();
      if(r>6&&!back){
       ctx.fillStyle='rgba(255,255,255,.68)';ctx.beginPath();ctx.ellipse(x-r*.31,y-r*.45,r*.122,r*.067,-.65,0,2*PI);ctx.fill()
      }
     }
    }
    const a=scene.detailAtoms||0,b=scene.detailRods||0;
    if(b)sticks(0,b,true);
    if(a)spheres(0,a,true);
    sticks(b,bonds.length,false);spheres(a,balls.length,false);
    ctx.globalAlpha=1;
    if(zoom>0){
      const edge=ctx.createLinearGradient(0,0,0,h);
      for(const y of [0,.04,.10,.146,.854,.90,.96,1]){
       const alpha=1-ease(0,.146,Math.min(y,1-y));
       edge.addColorStop(y,'rgba(4,52,119,'+alpha+')')
      }
      ctx.save();ctx.globalAlpha=ease(0,.017,zoom);ctx.fillStyle=edge;
      ctx.fillRect(0,0,w,h*.15);ctx.fillRect(0,h*.85,w,h*.15);ctx.restore()
    }
    if(scene.point[2]>.01){
     const [u,v,power]=scene.point,x=u*w,y=(1-v)*h,r=h*.083;
     const glow=ctx.createRadialGradient(x,y,0,x,y,r);
     glow.addColorStop(0,'rgba(255,201,73,.7)');glow.addColorStop(1,'rgba(255,147,25,0)');
     ctx.save();ctx.globalCompositeOperation='lighter';ctx.globalAlpha=power;
     ctx.fillStyle=glow;ctx.fillRect(x-r,y-r,r*2,r*2);ctx.restore()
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
  const s=Math.max(14*w/screenPixels,Math.min(w*.036,h*.046));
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
    let right=narrow?.958:.943;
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
  // The seam of light splits with the chain. Both tips stay attached to
  // projected atom centres in either renderer, even on a rotated phone.
  if(time>7.1&&time<8.49){
    const amount=ease(7.1,7.43,time)*(1-ease(7.85,8.49,time));
    ctx.save();ctx.shadowBlur=0;
    for(const [p,radius] of [[targets.acyl,.445],[targets.oxygen,.482]]){
      const [x,y]=position(p);
      const z=mv(scene.view,sub(p,scene.center))[2];
      const r=h*radius*scene.dist/((scene.dist-z)*scene.fov);
      const glow=ctx.createRadialGradient(x,y,0,x,y,2*r);
      glow.addColorStop(0,'rgba(255,203,84,0)');
      glow.addColorStop(.37,'rgba(255,197,73,.15)');
      glow.addColorStop(.48,'rgba(255,238,168,.96)');
      glow.addColorStop(.55,'rgba(255,186,49,.58)');
      glow.addColorStop(1,'rgba(255,171,34,0)');
      layer(.79*amount);ctx.fillStyle=glow;
      ctx.fillRect(x-2*r,y-2*r,4*r,4*r)
    }
    ctx.restore()
  }
  if(time>4.92&&time<7.79){
    layer(ease(4.92,5.64,time)*(1-ease(7.16,7.79,time)));
    let b=position(blend(targets.acyl,targets.oxygen,.5));
    let from=[b[0]+s*.28,b[1]+s*.45];
    const copy='PETase cuts here';
    let x=Math.min(w*(narrow?.645:.637),w*.966-ctx.measureText(copy).width-pad),y=h*(narrow?.735:.732);
    let mid=[Math.min(x-s*.44,from[0]+(y-from[1])*.565),y];
    line([from,mid,[x,y]]);mark(from);label(copy,x+pad,y);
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


function plate(lens){
 const W=canvas.clientWidth,H=canvas.clientHeight;
 if(!W||!H)return;
 const mobile=mainButton.clientWidth>W*.9;
 const dpr=Math.min(3,Math.max(2,window.devicePixelRatio||1),3200/W);
 const w=Math.round(W*dpr),h=Math.round(H*dpr);
 if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h}
 const ctx=canvas.getContext('2d',{willReadFrequently:true});ctx.setTransform(1,0,0,1,0,0);ctx.clearRect(0,0,w,h);ctx.save()
 const {sin,cos,PI,abs,pow,min,max,floor,sqrt,exp}=Math;
 const pi2=PI*2,ang=(research?(mobile?-43:-18):(mobile?56:42))*PI/180,sa=sin(ang),ca=cos(ang),ct=cos(.49),st=sin(.49)*(lens?1-ease(.008,.87,lens.level):1);
 const x0=research?(mobile?w*.736:w*.84):(mobile?w*.262:w*.635), y0=research?(mobile?h*.288:h*.21):(mobile?h*.492:h*.25);
 const sc=research?(mobile?min(w*.0138,h*.0238):min(w*.0071,h*.0178)):(mobile?min(w*.0103,h*.0195):min(w*.00755,h*.0185));
  // The outside of the thread spans 27.68 original drawing units.
 // Set that span to 27.40 mm.  Follow an actual tangent of the cylindrical
 // neck immediately beneath its support ring throughout the approach.
 const tangentX=-12.55,tangentY=19.24*ct;
 const ax=x0+sc*(ca*tangentX+sa*tangentY),ay=y0+sc*(-sa*tangentX+ca*tangentY);
 const extent=lens?1.06*Math.hypot(lens.w,lens.h)*dpr*anchor.pxPerNm/(sc*lens.ppn)+.35:Infinity;
 const near=19.24-(extent+16.5*st)/ct,far=19.24+extent/ct;
 let inkWeight=1;
 if(!lens){
  const bounds=canvas.getBoundingClientRect(),field=inkView.getBoundingClientRect(),button=mainButton.getBoundingClientRect();
  const hit=$('.p-here'),r=parseFloat(getComputedStyle(hit).width)||21;
  const target=$('.p-call');
  const hx=ax/dpr+(bounds.left-button.left);
  const hy=ay/dpr+(bounds.top-button.top);
  target.style.width=(hx-parseFloat(getComputedStyle(target).left)+r/2)+'px';
  target.style.top=hy+'px';
  anchor={mobile,pxPerNm:sc/dpr*27.68/27400000,x:ax/dpr+bounds.left-field.left,y:ay/dpr+bounds.top-field.top,ox:field.left-bounds.left,oy:field.top-bounds.top,roll:ang+PI/2,ct,r:r*.5};
  canvas.style.opacity='1';canvas.style.maskImage='none'
 }else{
  const mag=lens.ppn/anchor.pxPerNm;
  const tilt=lens.bank+anchor.roll;
  const stretch=1+(.999999/ct-1)*lens.flatten;
  ctx.translate((lens.x+anchor.ox)*dpr,(lens.y+anchor.oy)*dpr);
  ctx.rotate(tilt);ctx.scale(mag,mag);ctx.rotate(-ang);
  ctx.scale(1,stretch);ctx.rotate(ang);ctx.translate(-ax,-ay);
  inkWeight=pow(mag,.09)/mag
 }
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
  ctx.strokeStyle=col;ctx.lineWidth=thick*dpr*inkWeight;ctx.globalAlpha=alpha;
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
 const maxR=radius(Math.min(65,far+1));const edge=extent-12.55; const firstAngle=edge>12.55?0:Math.max(0,Math.acos(edge/(edge>0?12.55:maxR))-.085); const profile=[];
 for(let i=0;i<=130&&17+i*.62<far+1;i++)profile.push(17+i*.62);
 for(let j=0;j<=rings;j++){
  const t=17+80*j/rings;if(t>far)break;
  let pts=[];
  for(let i=floor(firstAngle*N/pi2);i<=N/2;i++){const a=i*2*PI/N;pts.push(pt(t,rad(t,a),a));
  }
  let density=.35+.18*sq(cos(t*.22));
  if(t>66) density=.60;
  pen(light,.58,density);poly(pts);
 }
 for(let j=floor(firstAngle*parallels/PI);j<=parallels;j++){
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
 if(far>27)for(let j=0;j<6;j++){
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
 if(far>65)for(let t of [66,68.3,69.6,70.6,78.9,80.3,81.6,82.5,90.7,92.6,93.6,94.7])ring(t,radius(t),.95,.95,false,0,PI);
 function flange(t,r,depth){
   tube(t,r,t+depth,r-.12,true);
   ring(t,r,1.1,1,ink);
   for(let i=.25;i<r-12.4;i+=.33)ring(t,r-i,.48,.64);
 }
 if(near>17.28){ctx.restore();return}flange(16.2,16.4,1.08);
 if(near>16.2){ctx.restore();return}tube(0,12.55,16.2,12.55,true);
 if(near>13.78){ctx.restore();return}flange(12.4,13.79,1.38);
 tube(0,12.55,12.4,12.55,true);
 for(let i=1;i<=20;i++)ring(i*.6,12.55,.45,.42,false,0,PI);
 for(let j=2;j>=0;j--){if(near>10.5-(2-j)*3.45+2.76)break;
  const t=10.5-(2-j)*3.45;
  let p1=[],p2=[],p3=[];
  for(let i=0;i<=110;i++){
   const a=PI*i/110,tt=t-1.7+3.45*i/110;
   p1.push(pt(tt,12.55,a));p2.push(pt(tt+.34,13.84,a));p3.push(pt(tt+1.01,13.80,a));
  }
  pen(light,.72,.96);poly(p1.concat([...p2].reverse()),ink,true);
  pen(light,.9,.99);poly(p2.concat([...p3].reverse()),ink,true);
 }
 if(near>1.1){ctx.restore();return}tube(-.18,12.55,1.1,12.55,true);
 ring(-.2,12.55,1.15,1,ink);
 for(let j=1;j<=6;j++)ring(-.2,12.58-j*.28,.6,.8);
 ring(-.2,10.82,.7,1,ink);
 const hole=[];
 for(let j=0;j<=N;j++)hole.push(pt(-.2,10.82,j*pi2/N));
 ctx.save(); ctx.beginPath();for(let p of hole)ctx.lineTo(...p);ctx.closePath();ctx.clip();
 for(let j=0;j<22;j++)ring(j*.52,10.8,.64,(22-j)*.028,false,PI,pi2);
 ctx.restore();ring(-.2,10.82,1.1,.98);ctx.restore();
}

function mount(bin){
const firstID=29;
// PDB 6EQE chain A, author numbering. Each interval has nine mesh rings.
// Landmarks describe the reference fold (Joo et al. 2018, figs. 2–4).
// No measured result or prediction is mapped onto a position.
const notes=[
 {id:127,example:true},
 {id:87,name:'Tyr87',title:'PET binding',copy:'This amino acid helps hold part of the PET chain in the binding groove.'},
 {id:160,name:'Ser160',title:'Active site',copy:'PETase uses this serine to help split an ester bond in PET.'},
 {id:203,name:'Cys203',title:'Heat stability',copy:'A sulfur bridge to Cys239 helps PETase hold its shape as it warms.'},
 {id:280,name:'Arg280',title:'Groove edge',copy:'This position sits at the far end of the groove where a long PET chain can bind.'}
];
const gold=[1,.806,.285],coral=[1,.40,.32],neutral=[1,1,1];
const position=()=>range?firstID-1+Number(range.value):160;
const landmark=()=>notes.find(n=>n.id===position());
notes.sort((a,b)=>a.id-b.id);
// Amber follows the fictional example through the explorer, films and graph.
const markerColor=n=>n?.example?'#ffda74':n?'#ff9584':'#fff';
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
 const accent=site||n?.example?gold:n?coral:neutral;
 const tint=new Uint8Array(shape.n*shape.sides*2),levels=new Float32Array(shape.n);
 for(let r=0;r<shape.n;r++){
  let near,marked;
  if(site){
   const delta=Math.min(Math.abs(r-9*(160-firstID)),Math.abs(r-9*(206-firstID)),Math.abs(r-9*(237-firstID)));
   near=1-ease(5,9,delta);marked=Math.abs(r-9*(160-firstID))<10?1:.09;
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

// Side-chain artwork in the same display coordinates as the 6EQE ribbon.
const sideChains=[[[-6.567,-2.416,6.131],[-5.438,-1.385,6.183],[-4.629,-1.302,4.897],[-4.392,-2.364,4.265],[-4.243,-0.157,4.528]],[[-6.908,-0.208,2.212],[-6.116,-1.348,1.56],[-4.735,-0.99,1.104],[-3.76,-0.463,1.933],[-2.635,-0.33,1.242],[-2.85,-0.739,0.003],[-4.153,-1.153,-0.107]]];
// Neighbouring heavy atoms are a cutaway of the same deposited structure.
// Keep the near wall out of the line of sight to the illustrated PET bond.
function details(s){
 const weight=ease(4.05,5.49,s.time)*(1-ease(9.82,11.88,s.time));
 if(weight<.005||!envelope)return;
 const pts=[],rods=[],atoms=[];
 const camera=rot(s.view,s.frame);
 for(const {point,element,r} of envelope.pts){
  const p=plus(mv(s.frame,point),s.shift),v=mv(camera,point);
  const near=(1-ease(7.3,11.75,r))*(1-ease(.16,3.4,v[2]));
  const above=ease(-1.2,1.78,v[1]+.21*Math.abs(v[0]));
  const fade=weight*near*above;
  pts.push({p,fade});
  if(fade<.09)continue;
  const fog=.41+.47*(1-fade)+.10*ease(2,9,-v[2]);
  const size=(element===2?.393:.353)*Math.sqrt(fade);
  atoms.push(...p,size,...p,1,8+element,0,0,clamp(fog))
 }
 for(const [a,b] of envelope.links){
  const A=pts[a],B=pts[b],fade=Math.min(A.fade,B.fade);
  if(fade<.11)continue;
  rods.push(...A.p,.122*Math.sqrt(fade),...B.p,1,8,0,0,.44+.45*(1-fade))
 }
 // The software painter draws the focused strand last.
 s.detailAtoms=atoms.length;s.detailRods=rods.length;
 s.rods.unshift(...rods);s.atoms.unshift(...atoms)
}
function tintArm(s,t){
 const scale=ease(2.91,3.47,t)*(1-ease(4.09,5.05,t));
 if(scale<.095)return;
 sideChains.forEach((chain,i)=>{
  const pts=chain.map(p=>plus(mv(s.frame,p),s.shift));
  for(const a of pts.slice(1))s.atoms.push(...a,.301*scale,...a,1,8,0,0,.17);
  const links=i?[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6],[6,2]]:[[0,1],[1,2],[2,3],[2,4]];
  for(const [a,b] of links)s.rods.push(...pts[a],.14*scale,...pts[b],1,8,0,0,.17)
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
function thread(s,w,h,d,f,draw){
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
  if(n.example)k.arc(xp,cy,r,0,PI*2);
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

function createSurface(selector,repaint){
 let el=$(selector),renderer,low=false,previous=0,slowFrames=0;
 function backup(){
  const replacement=el.cloneNode(false);
  el.replaceWith(replacement);el=replacement;
  renderer=createDrawing(el,shape,bin);low=true
 }
 function ready(){
  if(renderer)return;
  try{
   renderer=createOptics(el,shape,bin,{taps:9,samples:4});
   el.addEventListener('webglcontextlost',e=>{
    e.preventDefault();if(e.target===el){backup();repaint()}
   },{once:true})
  }catch(err){backup()}
 }
 function plot(scene,w,h,moving){
  ready();
  // Ignore the initial shader compilation, pauses and isolated slow frames.
  // If the GPU is persistently slow, draw the same geometry on the CPU.
  if(moving&&!low){
    const now=performance.now(),gap=now-previous;
    if(previous&&gap>84&&gap<1500)slowFrames++;
    else slowFrames=Math.max(0,slowFrames-1);
    previous=now;
    if(slowFrames>=3)backup()
  }else{previous=slowFrames=0}
  const ratio=Math.min(2.5,Math.max(2,devicePixelRatio||1),(low?moving?512:808:moving?788:1120)/w);
  const W=Math.round(w*ratio),H=Math.round(h*ratio);
  try{renderer.draw(scene,W,H)}
  catch(err){if(low)throw err;backup();renderer.draw(scene,W,H)}

 }
 plot.ready=ready;
 return plot
}
function fit(c,w,h){
 const d=Math.min(2.8,Math.max(2,window.devicePixelRatio||1),1600/w);
 const a=Math.round(w*d),b=Math.round(h*d);
 if(c.width!==a||c.height!==b){c.width=a;c.height=b}
 c.getContext('2d').clearRect(0,0,a,b);
 return [a,b,d]
}

if(research){
// Successive height fields share the origin, one fixed place on the surface.
// Changes of resolution add relief to the centre of the parent in world space.
// This is original illustrative surface artwork, not a microscopic measurement.
const relief=(()=>{
 const N=328,Z=288,P=N+1,depth=1.56,levels=new Map();
 const blur=new Float32Array(P*(Z+1));
 const render=document.createElement('canvas'),ctx=render.getContext('2d',{willReadFrequently:true});
 let frameData,front;
 function field(n){
  if(levels.has(n))return levels.get(n);
  const span=2**n,xstep=span/N,zstep=span*depth/Z;
  const height=new Float32Array((Z+1)*P);
  let seed=(0x79541^((n+66)*39023))|0;
  function rand(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)/4294967296}
  const noise=Float32Array.from({length:128*128},()=>rand()*2-1);
  const parent=n<25?field(n+1).height:null;
  const phi=rand()*Math.PI,ux=Math.cos(phi),uz=Math.sin(phi);
  const fine=ease(1,11,22-n),grain=ease(9,14,24-n);
  const strength=.00026+.00067*fine+.00057*grain;
  const stripe=1-ease(0,9,21-n);
  const freq=29+rand()*8;
  const deep=rand()*5.6;
  function grid(x,y){
   x+=500;y+=500;let a=x|0,b=y|0,dx=x-a,dy=y-b;
   dx=dx*dx*(3-2*dx);dy=dy*dy*(3-2*dy);
   const i=a&127,j=(a+1)&127,r=(b&127)*128,s=((b+1)&127)*128;
   return lerp(lerp(noise[r+i],noise[r+j],dx),lerp(noise[s+i],noise[s+j],dx),dy)
  }
  for(let j=0,k=0;j<=Z;j++){
   const z=j/Z*depth,zi=(j>>1)*P,q=(j&1)*.5;
   for(let i=0;i<=N;i++,k++){
    const x=i/N-.5,v=x*freq,u=z*freq;
    const h=zi+(i>>1)+N/4,f=(i&1)*.5;
    const old=parent?lerp(lerp(parent[h],parent[h+1],f),lerp(parent[h+P],parent[h+P+1],f),q):0;
    const a=ux*v+uz*u,b=-v*uz+u*ux;
    const random=grid(a+deep,b*.71+19);
    const scatter=grid(v*.43-11,u*.32-18);
    const creases=grid(v*.95-u*.32+scatter*.54+deep,u*.13+deep);
    const body=lerp(random,creases,stripe*.87);
    height[k]=old+span*strength*(.85*body+.45*scatter+.28*grain*(1-2*random*random));
   }
  }
  // Each groove, asperity and line of wear is placed once. Its dimensions
  // and the location of its neighbours remain fixed during the camera move.
  function groove(offset,slope,size,loss,curve,power){
   for(let j=0;j<=Z;j++){
    const z=j/Z*depth,dx=offset+slope*z+curve*z*z+.0012*sin(z*22+power);
    const r0=.77+.19*cos(9*z+power)+.04*sin(41*z-power);
    const from=Math.max(0,Math.floor(N*(.5+dx-4*size))),end=Math.min(N,Math.ceil(N*(.5+dx+4*size)));
    for(let i=from;i<=end;i++){
     const t=(i/N-.5-dx)/(size*r0);
     const line=exp(-t*t)-.25*exp(-3*(Math.abs(t)-1.53)**2);
     height[j*P+i]-=span*loss*line*r0
    }
   }
  }
  if(n===22||n===20||n===18||n===16||n===13){
   const side=n===22||n===16?1:-1;
   const at=side*(n===22?.095:n===20?.14:n===18?.087:n===16?.11:.075);
   const sl=-side*(n===20?.91:n===13?.17:.42);
   for(let l=0;l<9;l++){
    groove(at+(rand()-.5)*.086,sl+.05*rand(),.002+.0032*rand(),.00045+.00035*rand(),.155*side,deep+rand())
   }
   groove(at,sl,.011,.0023,.155*side,deep)
  }
  if(n<=17&&n>=7){
   const amount=n===15||n===11||n===8?1:.33;
   const number=Math.round(34+amount*56);
   for(let m=0;m<number;m++){
    const x=m===0?.115*(n%2?1:-1):rand()-.5,z=m===0?.055:rand()*.96;
    const a=(.005+rand()**2*.033)*(m===0?1.3:1),b=a*(.64+rand()*.95);
    const slope=(rand()-.5)*.95;
    const rise=span*a*(.14+.19*rand())*amount*(rand()<.17&&m>0?-.52:1);
    for(let j=Math.max(0,Math.floor((z-b*2)/depth*Z));j<=Math.min(Z,(z+b*2)/depth*Z);j++){
     const t=(j/Z*depth-z)/b,center=x+slope*t*b;
     for(let i=Math.max(0,Math.floor((center-2*a+.5)*N));i<=Math.min(N,(center+2*a+.5)*N);i++){
      const p=(i/N-.5-center)/a;
      height[j*P+i]+=rise*exp(-1.5*(p*p+t*t))
     }
    }
   }
  }
  // Band-limit the surface before passing it to the next magnification.
  // Compute the reflected light from vertex normals before resampling.
  for(let pass=0;pass<2;pass++){
   for(let j=0;j<=Z;j++){
    let k=j*P;
    blur[k]=height[k];blur[k+N]=height[k+N];
    for(let i=k+1;i<k+N;i++)blur[i]=.5*height[i]+.25*(height[i-1]+height[i+1])
   }
   for(let i=P;i<Z*P;i++)height[i]=.5*blur[i]+.25*(blur[i-P]+blur[i+P]);
   height.set(blur.subarray(0,P),0);height.set(blur.subarray(Z*P),Z*P)
  }
  const base=height[N/2];
  const slopeX=(height[N/2+1]-height[N/2-1])/(2*xstep);
  const slopeZ=(height[P+N/2]-base)/zstep;
  for(let j=0,k=0;j<=Z;j++){
   const z=j*zstep;
   for(let i=0;i<=N;i++,k++){
    const x=(i-N/2)*xstep;
    height[k]-=base+(x*slopeX+z*slopeZ)/(1+230*(x*x+z*z)/(span*span))
   }
  }
  const light=new Float32Array(height.length);
  for(let j=0,k=0;j<=Z;j++){
   const lo=j>0?-P:0,hi=j<Z?P:0,inv=P/((hi-lo)*zstep);
   for(let i=0;i<=N;i++,k++){
    const l=i?1:0,r=i<N?1:0;
    const dx=(height[k+r]-height[k-l])/((r+l)*xstep);
    const dz=(height[k+hi]-height[k+lo])*inv;
    // Sub-pixel facets in a fixed material coordinate system. The normals
    // sharpen first, then the relief itself becomes visible.
    const u=i+.28*j,v=j-.25*i;
    const satin=grid(.381*u,.257*v);
    const texture=lerp(grid(u*.451,v*.074),satin,.27+.73*fine);
    light[k]=-.95*dx+.79*dz+(.009+.022*fine+.012*grain)*texture
   }
  }
  const out={height,light,span,xstep,zstep};
  levels.set(n,out);return out
 }
 function drawField(c){
  const {w,h,ppn,bank,y,width,level}=c;
  const resolution=Math.min(running?1.18:2.05,(running?670:1130)/w);
  const ww=Math.round(w*1.26*resolution),hh=Math.round(h*1.04*resolution);
  const top=Math.round(h*.17*resolution);
  if(!frameData||render.width!==ww||render.height!==hh){
   render.width=ww;render.height=hh;frameData=ctx.createImageData(ww,hh);front=new Float32Array(ww)
  }
  const pixels=frameData.data;
  pixels.fill(0);
  const pitch=.465+.085*cos(level*1.59)-.045*ease(3.84,5.91,level);
  const scale=ppn*resolution;
  const size=Math.max(ww/scale,(hh-top)/(scale*pitch*depth))*1.045;
  const layer=Math.log2(size),n=Math.ceil(layer),a=field(n),b=field(n+1),f=ease(0,1,layer-n+1);
  const aa=a.height,bb=b.height,la=a.light,lb=b.light;
  const step=1/(scale*a.xstep),sx0=N*.5-step*.5*ww,ampA=(1-f)*scale,ampB=f*scale;
  const d=1/(scale*pitch*a.zstep);
  const inc=running?1.52:1.22;
  const view=ppn*resolution,flat=1-ease(1.53,3.4,level);
  const contrast=1.49+flat*2.16;
  const oldRow=new Float32Array(ww),oldTone=new Float32Array(ww);
  const lift=Math.min(1.22,.92+.3*ease(3.7,5.91,level));
  const stride=ww*4;
  const visible=Math.min(hh-top+55,(h-y+.5*w*Math.abs(Math.tan(bank))+h*.12)*resolution);
  const limit=.046*h*resolution;
  const start=Math.max(0,Math.floor((ww-w*resolution)/2-resolution*h*(Math.abs(bank)+.018)));
  const endX=ww-start;
  for(let r=0;r<=visible;r+=inc){
   const v=r*d;
   if(v>=Z-.001)break;
   const ia=(v|0)*P,ib=(v*.5|0)*P;
   const za=v-(v|0),zb=v*.5-(v*.5|0);
   const curved=r*r/(2*view*12700000*pitch*pitch);
   const anchorY=top+r+curved;
   const main=1-r/(hh-top);
   const ridge=exp(-r/(23*resolution)),gleam=exp(-r/(4.6*resolution));
   const indent=(r/view)/pitch;
   const engraved=flat*(.62+.38*cos(r/scale*.000013))*pow(.5+.5*cos(2*PI*indent/56500),6)*ease(4,17,ppn*56500);
   const tone=.127+.135*main+.172*ridge+.33*gleam+.2*engraved;
   const spread=.84+.12*main;
   for(let i=start,x=sx0+step*start;i<endX;i++,x+=step){
    const xb=(x*.5+N*.25),ax=x|0,bx=xb|0;
    const j=ia+ax,k=ib+bx,da=x-ax,db=xb-bx;
    const hA=(aa[j]+da*(aa[j+1]-aa[j]))*(1-za)+(aa[j+P]+da*(aa[j+P+1]-aa[j+P]))*za;
    const hB=(bb[k]+db*(bb[k+1]-bb[k]))*(1-zb)+(bb[k+P]+db*(bb[k+P+1]-bb[k+P]))*zb;
    const p=hA*ampA+hB*ampB;
    // Foreshorten only the highest elevations in the foreground so the
    // far boundary of a relief patch always projects beyond the viewport.
    const rise=p*lift,delta=rise-limit;
    const thisY=anchorY-(delta<0?rise:limit+delta*limit/(delta+limit));
    const gA=(la[j]+da*(la[j+1]-la[j]))*(1-za)+(la[j+P]+da*(la[j+P+1]-la[j+P]))*za;
    const gB=(lb[k]+db*(lb[k+1]-lb[k]))*(1-zb)+(lb[k+P]+db*(lb[k+P+1]-lb[k+P]))*zb;
    const grad=contrast*((1-f)*gA+f*gB);
    const window=grad-.36+.062*Math.cos(i/ww*3.6);
    const sharp=1/(1+82*window*window);
    const val=Math.max(.003,Math.min(1.0,tone+spread*(.58*grad+.30*sharp+.18*sharp*sharp)));
    let y0=oldRow[i],y1=thisY;
    if(!r){front[i]=thisY;y0=thisY-.55}
    let first=Math.ceil(y0),end=Math.min(hh,Math.ceil(y1));
    if(first<0)first=0;
    const m=1/(y1-y0+.0001);
    for(let yy=first,ix=first*stride+i*4;yy<end;yy++,ix+=stride){
     const k=(yy-y0)*m;
     const b=oldTone[i]+(val-oldTone[i])*k;
     pixels[ix]=3+62*b+186*b*b;
     pixels[ix+1]=39+185*b+30*b*b;
     pixels[ix+2]=96+280*b-122*b*b;
     pixels[ix+3]=255;
    }
    oldRow[i]=thisY;oldTone[i]=val
   }
  }
  ctx.putImageData(frameData,0,0);
  return {image:render,top,resolution,front,ww,hh,start,endX}
 }
 let next=25;
 drawField.prepare=t=>{
  if(next>=6&&t>.07+(25-next)*.15){field(next);next--}
 };
 return drawField
})();
function drawSkin(ctx,c,opacity){
 const {x,y,w,h,bank,level,width}=c;
 const {image,front,ww,hh,resolution:d,top,start,endX}=relief(c);
 ctx.save();ctx.translate(x,y);ctx.rotate(bank);
 const left=-ww*.5/d;
 // Sample the visible rim so the first strand comes out of this exact
 // contour even while the camera is still banking.
 if(width<320)c.rim=u=>{
  const i=Math.round((u-x)*d/cos(bank)+ww*.5);
  return y+(u-x)*Math.tan(bank)+((front[i]??top)-top)/(d*cos(bank))
 };
 ctx.globalAlpha=opacity;
 ctx.drawImage(image,left,-top/d,ww/d,hh/d);
 ctx.beginPath();
 for(let i=start;i<endX;i+=2){
  const dx=left+i/d,dy=(front[i]-top)/d;
  if(i===start)ctx.moveTo(dx,dy);else ctx.lineTo(dx,dy)
 }
 ctx.globalAlpha=.73*opacity;
 ctx.strokeStyle='#b0ddff';ctx.shadowBlur=8;ctx.shadowColor='#62bfff';ctx.lineWidth=2;ctx.stroke();
 ctx.shadowBlur=0;ctx.lineWidth=.8;ctx.strokeStyle='#fff';ctx.stroke();
 ctx.restore();
}

// The two neighbours are full PET models with distinct rotations about
// single bonds. During the approach only magnification changes, so project
// them once with the focal camera and cache the result in nm about the cut.
// A phone can then move through all three strands without re-shading the
// background atoms each frame.
function adjacentPET(focus){
 const sheet=document.createElement('canvas'),scale=60;
 sheet.width=34*scale;sheet.height=9*scale;
 const g=sheet.getContext('2d'),{s,w,h,ppn}=focus;
 g.scale(scale,scale);g.translate(17,1);
 function project(p){
  const [u,v]=s.project(p);
  const z=mv(s.view,sub(p,s.center))[2];
  return [(u*w-focus.x)/ppn,((1-v)*h-focus.y)/ppn,s.dist*h/(s.fov*(s.dist-z)*ppn)]
 }
 function strand(phase,rotation,offset,opacity){
  const xyz=bends(phase,extended).map(p=>plus(mv(rotation,p),offset));
  const screen=xyz.map(project);
  g.lineCap='round';g.strokeStyle='#95bee6';g.globalAlpha=opacity;
  function rod(a,b,r){
   g.lineWidth=(a[2]+b[2])*r;
   g.beginPath();g.moveTo(a[0],a[1]);g.lineTo(b[0],b[1]);g.stroke()
  }
  for(const [i,j,type] of extended.links){
   if(Math.abs(screen[i][0])>16)continue;
   if(type===2||type===3){
    const a=xyz[i],b=xyz[j],k=i-i%14+2;
    const n=cross(sub(xyz[k+1],xyz[k]),sub(xyz[k+2],xyz[k]));
    const d=mult(unit(cross(sub(b,a),n)),type===2?.17:.15);
    rod(project(plus(a,d)),project(plus(b,d)),.108);
    rod(project(sub(a,d)),project(sub(b,d)),.108)
   }else rod(screen[i],screen[j],.19)
  }
  const order=screen.map(([x,y,k],i)=>({x,y,k,oxygen:extended.atoms[i].type===2}));
  order.sort((a,b)=>a.k-b.k);
  for(const {x,y,k,oxygen} of order){
   if(Math.abs(x)>16||y>8)continue;
   const r=k*(oxygen?.644:.59);
   const tint=g.createRadialGradient(x-.31*r,y-.4*r,0,x,y,r);
   tint.addColorStop(0,oxygen?'#ffdad3':'#f9fdff');
   tint.addColorStop(.48,oxygen?'#f5776f':'#bbd9f1');
   tint.addColorStop(1,oxygen?'#853551':'#4275a9');
   g.fillStyle=tint;g.beginPath();g.arc(x,y,r,0,PI*2);g.fill()
  }
 }
 strand(7,rot(rz(-2),rx(23),ry(6)),[-2.8,-15.4,-9.1],.45);
 strand(6,rot(rz(1.4),rx(-34),ry(5)),[2.3,-6.65,-4.5],.69);
 const edge=g.createLinearGradient(-16,0,16,0);
 edge.addColorStop(0,'transparent');edge.addColorStop(.16,'black');
 edge.addColorStop(.84,'black');edge.addColorStop(1,'transparent');
 g.globalCompositeOperation='destination-in';g.globalAlpha=1;
 g.fillStyle=edge;g.fillRect(-17,-1,34,9);
 return sheet
}

// More distant material resolves from faint paths to sectional PET repeats.
const neighbourhood=(()=>{
 const rows=[],base=pet.leaving-10;
 const repeat=pet.repeat*.1;
 let state=247601;
 const rand=()=>{state=Math.imul(state,1664525)+1013904223|0;return (state>>>0)/4294967296};
 const origin=pet.atoms[base].u;
 const unit=pet.atoms.slice(base,base+14);
 const template=unit.map(a=>[(a.u-origin)*.1,a.v*.1,a.type]);
 const links=pet.links.filter(([a,b])=>a>=base&&a<base+14).map(([a,b,c])=>[a-base,b-base,c]);
 for(let i=0;i<170;i++){
  const z=.81+i*.681,seed=rand()*39,m=rand()*.76+.24;
  const u=rand()*2-1,k=rand()*2-1,j=rand()*2-1;
  const scale=.27+.81*ease(.2,4.9,z),r=rand()*PI;
  const strength=.43+.53*rand(),direction=rand()>.5?1:-1;
  const row=[];
  for(let v=-128;v<=128;v++){
   const x=v*.62;
   const wobble=sin(x*.215+seed)+.78*cos(x*.1163+seed*1.83);
   const y=z+scale*(.85*sin(x*.89+seed*.2)+.52*sin(x*1.84+seed*.81)+1.13*wobble+.37*cos(.61*x-z*.432));
   const dy=Math.max(.7+.16*sin(x*1.23+seed),y);
   row.push([x+.49*scale*sin(x*.67+seed),dy])
  }
  rows.push({z,seed,m,u,k,j,r,strength,direction,row})
 }
 // Map the PET repeat onto short bends in section. Relative scale is in nm.
 function close(row){
  if(row.cache)return row.cache;
  const chunks=[],{seed,z,m,r,direction}=row;
  const short=row.row;
  let length=0;
  const path=short.map(([x,y],n)=>{
   if(n)length+=Math.hypot(x-short[n-1][0],y-short[n-1][1]);
   return [x,y,length]
  });
  let ni=0;
  const locate=s=>{
   while(ni+2<path.length&&path[ni+1][2]<s)ni++;
   const p=path[ni],q=path[ni+1],u=clamp((s-p[2])/(q[2]-p[2]));
   return [lerp(p[0],q[0],u),lerp(p[1],q[1],u)]
  };
  let last=null;
  for(let at=0,n=0;at<length-1;at+=repeat,n++){
   const a=locate(at),b=locate(at+repeat);
   if(Math.abs(a[0])>32||a[1]>28)continue;
   const vx=(b[0]-a[0])/repeat,vy=(b[1]-a[1])/repeat;
   const twist=.91*cos(seed+at*1.63+sin(at*.5)*2);
   const pts=template.map(([x,y])=>[a[0]+vx*x-vy*y*twist,a[1]+vy*x+vx*y*twist]);
   const shape=new Path2D(),atoms=new Path2D();
   for(const [i,j] of links){
    if(i<0||j<0||i>=14||j>=14)continue;
    shape.moveTo(...pts[i]);shape.lineTo(...pts[j])
   }
   if(last){shape.moveTo(...last);shape.lineTo(...pts[0])}
   last=pts[13];
   for(const p of pts){atoms.moveTo(p[0]+.062,p[1]);atoms.arc(...p,.062,0,PI*2)}
   const f=.69+.265*sin(at*1.14+seed);
   chunks.push({x:a[0],y:a[1],shape,atoms,f})
  }
  row.cache=chunks;
  return chunks
 }
 // Draw the surrounding material in the same physical coordinate system
 // at three resolutions. Only the focal chain and protein move in this shot.
 // Prepare a few rows per frame while the camera is still above the surface.
 const plates=[];
 function section(span,height,scale,fineness){
  const sheet=document.createElement('canvas');
  sheet.width=span*scale;sheet.height=height*scale;
  const g=sheet.getContext('2d',{willReadFrequently:true});
  g.translate(sheet.width*.5,0);g.scale(scale,scale);
  g.lineCap=g.lineJoin='round';
  return {sheet,span,height,g,fineness,remaining:Math.min(rows.length,Math.ceil((height+3)/.681))}
 }
 function rowAt(plate){
  const {g,span,height,fineness}=plate;
  const item=rows[--plate.remaining],{row,z,strength}=item;
  if(plate.remaining<2&&fineness){
   if(!plate.remaining){
    // A soft falloff separates the deeper layers from the two nearer strands.
    const haze=g.createLinearGradient(0,.51,0,3.6);
    haze.addColorStop(0,'transparent');haze.addColorStop(1,'black');
    g.globalAlpha=1;g.globalCompositeOperation='destination-in';
    g.fillStyle=haze;g.fillRect(-span*.5,0,span,height)
   }
   return
  }
  const val=strength*(.34+.66*Math.max(0,1-z/height));
  const half=span*.5+1.9;
  const from=Math.max(0,Math.floor(128-half/.62-4)),to=Math.min(row.length-1,Math.ceil(128+half/.62+4));
  g.beginPath();
  for(let i=from;i<to;i++){
   const a=row[i],b=row[i+1];
   if(i===from)g.moveTo(...a);
   g.quadraticCurveTo(...a,(a[0]+b[0])*.5,(a[1]+b[1])*.5)
  }
  g.globalAlpha=val*.77;g.strokeStyle='#031f53';g.lineWidth=.64;g.stroke();
  g.globalAlpha=val*(.85-.57*fineness);g.strokeStyle='#5495d5';g.lineWidth=.38;g.stroke();
  if(fineness<1){g.globalAlpha=val*(1-fineness)*.93;g.strokeStyle='#b3dfff';g.lineWidth=.115;g.stroke()}
  if(!fineness)return;
  for(const seg of close(item)){
   if(Math.abs(seg.x)>half||seg.y>height+.5)continue;
   g.globalAlpha=fineness*val*seg.f;g.strokeStyle='#99cfff';g.lineWidth=.061;
   g.stroke(seg.shape);
   g.fillStyle='#ceeaff';g.globalAlpha=fineness*fineness*val*seg.f;g.fill(seg.atoms)
  }
 }
 function prepare(){
  if(plates.length===0){plates.push(section(228,115,7,0));return true}
  const layer=plates[plates.length-1];
  if(!layer.remaining){
   if(plates.length===1)plates.push(section(68,34,22,.78));
   else if(plates.length===2)plates.push(section(30,15,52,1));
   else return false
  }else{
   const steps=layer.fineness===0?7:2;
   for(let j=0;j<steps&&layer.remaining>0;j++)rowAt(layer)
  }
  return true
 }
 function near(focus){
  return focus.strands??=adjacentPET(focus)
 }
 function draw(ctx,c){
  const {x,y,w,h,ppn,width,k,bank}=c;
  const level=ease(Math.log(215),Math.log(74),Math.log(width));
  const active=level*(1-ease(.22,.815,k));
  const neighbours=ease(.172,.39,k)*(1-ease(.585,.999,k));
  if(active<.002&&neighbours<.002)return;
  const count=width<28?3:width<65?2:1;
  while(plates.length<count||plates[count-1].remaining)prepare();
  const mid=ease(65,30,width),small=ease(28,17,width);
  ctx.save();ctx.translate(x,y);ctx.rotate(bank);ctx.scale(ppn,ppn);
  for(const [plate,opacity] of [[plates[0],1-mid],[plates[1],mid*(1-small)],[plates[2],small]]){
   if(opacity<.001)continue;
   ctx.globalAlpha=active*opacity;
   ctx.drawImage(plate.sheet,-plate.span/2,0,plate.span,plate.height)
  }
  if(neighbours>.002){
   ctx.globalAlpha=neighbours;
   ctx.drawImage(near(c.end),-17,-1,34,9)
  }
  ctx.restore()
 }
 draw.prepare=prepare;
 draw.near=near;
 return draw
})();
function drawPolymer(ctx,c,mol){
 const {w,h,k,x,y,bank,width,ppn}=c;
 neighbourhood(ctx,c);
 // This is the same focal backbone at successively higher resolution.
 const projected=mol||(width<155?movement(0,w/h,{wider:1/k}):null);
 const match=ease(149,79,width),sx=x-.13*w;
 c.pin=c.rim?.(sx)??y;
 let px=-5,py=c.pin;
 if(projected&&k<.83){
  const line=[];
  for(let i=0;i<projected.chain.length;i+=14){
   const p=projected.project(projected.chain[i]);
   const u=p[0]*w,v=lerp(c.rim?.(u)??y,(1-p[1])*h,match);
   if(i>0&&px<=sx&&u>=sx)c.pin=lerp(py,v,(sx-px)/(u-px));
   line.push([u,v]);px=u;py=v
  }
  const alpha=ease(154,77,width);
  if(alpha<.001)return;
  // Continue the distant backbone outside of its detailed central segment.
  // Match position and slope when the foreground atoms resolve.
  const extension=(i,j,edge)=>{
   const a=line[i],b=line[j];
   return a[1]+(edge-a[0])*(a[1]-b[1])/(a[0]-b[0]);
  };
  const last=line.length-1;
  ctx.save();ctx.globalAlpha=alpha;ctx.strokeStyle='#cceaff';ctx.lineCap='round';ctx.lineJoin='round';ctx.lineWidth=Math.max(1.1,ppn*.12);
  // Keep the chain continuous to the edges as its middle resolves.
  ctx.beginPath();
  if(line[0][0]>-4){ctx.moveTo(-5,extension(0,1,-5));ctx.lineTo(...line[0])}
  if(line[last][0]<w+4){ctx.moveTo(...line[last]);ctx.lineTo(w+5,extension(last,last-1,w+5))}
  ctx.stroke();
  ctx.globalAlpha=alpha*(1-ease(.166,.292,k));
  ctx.beginPath();ctx.moveTo(...line[0]);
  for(let i=1;i<line.length;i++)ctx.lineTo(...line[i]);
  ctx.stroke();ctx.restore()
 }
 if(k>.9&&mol)annotate(draw,mol,ink.width,ink.height,w,ease(.906,.999,k))
}

// Optical scale in CSS pixels per nanometre. The molecular drawing uses
// angstroms. Use the focal plane through the illustrated ester linkage.
const film=$('.p-playform'),scalebar=$('.p-scale'),skin=$('.p-skin');
const surface=skin.getContext('2d',{willReadFrequently:true}),gauge=scalebar.getContext('2d',{willReadFrequently:true});
let lastShape=null,scaleShown='',stopName='';
// Normalized log magnification. Leave more time around the neck and the
// molecular plane than in the long stretch of nearly featureless material.
const flyTime=4.7;
const stops=[[0,0,0],[1.10,.192,.293],[2.81,.826,.22],[3.52,.931,.116],[flyTime,1,0]];
function fraction(t){
 const i=stops.findIndex(p=>p[0]>=t);
 if(i<0)return 1;
 if(!i)return 0;
 const [t0,a,v]=stops[i-1],[t1,b,w]=stops[i],span=t1-t0,u=(t-t0)/span;
 return lerp(a,b,u*u*(3-2*u))+span*u*(1-u)*((1-u)*v-u*w)
}

const log10=Math.log10;
function viewInfo(s,w,h){
 const bond=blend(s.targets.acyl,s.targets.oxygen,.5),aim=s.project(bond);
 const depth=mv(s.view,sub(bond,s.center))[2];
 return {x:w*aim[0],y:h*(1-aim[1]),ppn:10*h*s.dist/((s.dist-depth)*s.fov)}
}
function plane(w,h){
 if(!lastShape||lastShape.w!==w||lastShape.h!==h){
  const s=movement(0,w/h);
  lastShape={s,w,h,...viewInfo(s,w,h)}
 }
 return lastShape
}
function lensAt(t,w,h){
 const end=plane(w,h);
 // Reduced motion shows a series of static fields at the same scale points.
 const clock=reduce.matches?[0,1.49,3.28,flyTime][Math.floor(t*4/flyTime)]:t;
 const f=fraction(clock),ppn=mixRoot(anchor.pxPerNm,end.ppn,f);
 const k=ppn/end.ppn,level=log10(ppn/anchor.pxPerNm),width=w/ppn;
 const flatten=ease(.01,1.12,level);
 let bank=-anchor.roll*(1-flatten)-.122*flatten;
 bank+=.184*ease(1.25,3.41,level)-.097*ease(3.72,5.13,level);
 bank*=1-ease(5.33,6.15,level);
 const focus=ease(0,1.11,level);
 const x=lerp(anchor.x,w*.5+(end.x-.5*w)*k,focus);
 const drift=.092*ease(.74,2.4,level)-.047*ease(2.55,4.58,level);
 const y=lerp(anchor.y,h*(.49-drift)+(.5-.49+drift)*h*ease(4.8,5.78,level)+(end.y-.5*h)*k,focus);
 return {x,y,ppn,k,level,width,flatten,bank,clock,w,h,end}
}
function unitLabel(n){
 if(n>=1e6)return (n/1e6)+' mm';
 if(n>=1000)return (n/1000)+' µm';
 return (Math.round(n*1000)/1000)+' nm'
}
function scaleAt(ppn){
 const w=scalebar.clientWidth,h=scalebar.clientHeight;if(w<8||h<8)return;
 const [W,H,d]=fit(scalebar,w,h);
 const maxBar=(w-60)/1.12;
 const exponent=Math.floor(log10(maxBar/ppn)+.047);
 const current=10**exponent,length=ppn*current;
 const tick=Math.log10(length/maxBar);
 const change=ease(-.055,.047,tick),leftSide=!anchor.mobile;
 const sign=leftSide?1:-1,base=leftSide?0:w;
 gauge.save();gauge.scale(d,d);
 gauge.font='500 14px PZDrawing, Arial, sans-serif';
 gauge.fillStyle=gauge.strokeStyle='#fff';gauge.textAlign=leftSide?'left':'right';
 gauge.textBaseline='middle';gauge.lineCap='butt';gauge.lineWidth=1.22;
 const cy=h*.5,cx=base+sign*56;
 const label=unitLabel(change<.5?current:current/10);
 if(label!==scaleShown){
  scaleShown=label;
  scalebar.setAttribute('aria-label','Scale bar, '+label)
 }
 gauge.fillText(label,base,cy);
 function line(len,a){
  if(a<.002)return;
  const far=cx+sign*len;
  gauge.globalAlpha=a;gauge.beginPath();
  gauge.moveTo(cx,cy-3.6);gauge.lineTo(cx,cy+3.6);
  gauge.moveTo(cx,cy);gauge.lineTo(far,cy);
  gauge.moveTo(far,cy-3.6);gauge.lineTo(far,cy+3.6);gauge.stroke()
 }
 line(length,1-change);line(length/10,change);gauge.restore()
}
function paintLead(ctx,lens){
 const {w,h,level,x,y}=lens;
 if(level<1.5){
  // Keep the selected point intact as the broad side comes into view.
  const enter=ease(.04,1.32,level),r=lerp(anchor.r,4.2,enter);
  ctx.save();ctx.globalAlpha=1-ease(1.13,1.49,level);
  ctx.strokeStyle='#fff';ctx.lineWidth=1;
  ctx.fillStyle='#043477';ctx.beginPath();ctx.arc(x,y,r,0,PI*2);ctx.fill();ctx.stroke();
  ctx.fillStyle='#fff';ctx.beginPath();ctx.arc(x,y,2.55,0,PI*2);ctx.fill();ctx.restore()
 }
 const pre=level<5.31,light=pre?ease(1.1,1.55,level)*(1-ease(4.68,5.31,level)):ease(5.53,5.9,level)*(1-ease(.5,.8,lens.k));
 if(light<=.002)return;
 ctx.save();
 const a=Math.max(14,Math.min(w*.042,18));
 ctx.globalAlpha=light;
 ctx.font='500 '+a+'px PZDrawing,Arial,sans-serif';
 ctx.fillStyle=ctx.strokeStyle='#fafcff';
 ctx.lineWidth=.95;ctx.textBaseline='middle';ctx.textAlign='right';
 const xx=(pre?.365:.267)*w,yy=.235*h;
 const sx=pre?x:x-w*.13,sy=pre?y:(lens.pin??y);
 const p=xx+10,mid=lerp(p,sx,.41);
 ctx.fillText(pre?'PET surface':'PET chains',xx,yy);
 ctx.beginPath();ctx.moveTo(p,yy);ctx.lineTo(mid,yy);ctx.lineTo(sx,sy-3);ctx.stroke();
 ctx.beginPath();ctx.arc(sx,sy,3.4,0,2*PI);ctx.fill();
 ctx.restore()
}
function zoomFrame(time,w,h,force){
 const c=lensAt(time,w,h);
 if(!force&&oldKey===-c.clock-2)return;
 oldKey=-c.clock-2;
 const {ppn,level,k,width}=c;
 const [W,H,d]=fit(skin,w,h);
 if(k>.9||force)fit(ink,w,h);
 scaleAt(ppn);
 const etching=1-ease(1.25,1.66,level);
 canvas.style.opacity=etching;
 if(etching>0){
  if(!anchor.mobile){
   const stop=100*ease(.015,.47,level);
   canvas.style.maskImage='linear-gradient(to right,rgba(0,0,0,'+(1-stop/100)+') 48%,black 56%)'
  }else{
   const cut=1-ease(.005,.138,level);
   canvas.style.maskImage='linear-gradient(to bottom,rgba(0,0,0,'+cut+') 5%,black 18%)'
  }
  plate(c)
 }
 const focus=ease(.131,.277,k);
 film.style.opacity=focus;
 let mol=null;
 if(k>.058){
  mol=movement(0,w/h,{wider:1/k,lift:33*(1-ease(.097,.998,k))});
  if(focus>0)reaction(mol,w,h,running&&!reduce.matches);
 }
 surface.save();surface.scale(W/w,H/h);
 const tilt=ease(1.05,1.63,level)*(1-ease(5.58,6.18,level));
 if(tilt>.0001)drawSkin(surface,c,tilt);
 if(width<350)drawPolymer(surface,c,mol);
 paintLead(surface,c);
 surface.restore();
 const title=width>120?'Bottle surface':width>28?'Packed PET chains':'PETase above the PET chain';
 if(stopName!==title){status.textContent=title;stopName=title}
 if(running&&!reduce.matches){
  if(time>.06&&time<3.15)relief.prepare(time*1.18);
  if(time>.35&&time<3){neighbourhood.prepare();neighbourhood.prepare()}
  if(time>1.65&&time<3.28)neighbourhood.near(c.end);
  if(time>.85&&time<3.1)reaction.ready()
 }
}
function clearLens(){
 skin.getContext('2d').clearRect(0,0,skin.width,skin.height);
 film.style.opacity=1;canvas.style.opacity=0
}

const reaction=createSurface('.p-surface',show);
// Optional detail must never delay the bottle or its controls. The reference
// ribbon still works if the supplemental asset fails or is blocked.
fetch('/assets/petase-surface-6eqe.bin',{priority:'low'}).then(r=>{
 if(!r.ok)throw Error('Surface unavailable');
 return r.arrayBuffer()
}).then(data=>{
 envelope=unpackSurface(data);
 if(started&&!running)show()
}).catch(err=>console.warn('Using the reference ribbon alone.',err));

// Wall-clock seconds after arrival, then scene time. Allow one second
// to read the highlighted bond before the two halves begin separating.
const pace=[[0,0],[1.05,2.39],[1.70,3.89],[2.37,4.02],[3.08,5.82],[4.15,7.1],[4.56,7.88],[5.2,9.07],[5.65,9.95],[6.90,14.95]];
const total=flyTime+pace.at(-1)[0];
let elapsed=0,running=false,frame=0,last=0,started=false,oldKey=-1;
function phaseAt(t){
 if(reduce.matches)return t<1.25?.36:t<2.87?3.97:t<4.15?6.25:t<5.5?7.94:14.95;
 if(t>=pace.at(-1)[0])return pace.at(-1)[1];
 let k=1;
 while(t>pace[k][0])k++;
 const a=pace[k-1],b=pace[k],gap=b[0]-a[0],u=clamp((t-a[0])/gap);
 const slope=i=>(pace[i][1]-pace[i-1][1])/(pace[i][0]-pace[i-1][0]);
 const mid=i=>i===0?slope(1):i===pace.length-1?slope(i):2/(1/slope(i)+1/slope(i+1));
 return lerp(a[1],b[1],u*u*(3-2*u))+gap*u*(1-u)*((1-u)*mid(k-1)-u*mid(k))
}
function show(force=true){
 if(!started)return;
 const w=ink.clientWidth,h=ink.clientHeight;
 if(!w||!h)return;
 if(elapsed<flyTime){zoomFrame(elapsed,w,h,force);return}
 const t=phaseAt(elapsed-flyTime);
 if(t===oldKey&&!force)return;
 const caption=t<2.76?'PETase above the PET chain':t<7.1?'PETase targets an ester bond in the chain.':t<12.6?'PETase cuts the bond. The two ends move apart.':'One PET chain has split into two shorter chains.';
 if(stopName!==caption){status.textContent=caption;stopName=caption}
 if(oldKey<0||force)clearLens();
 oldKey=t;
 const s=movement(t,w/h);
 scaleAt(viewInfo(s,w,h).ppn);
 if(t>=2.37&&t<5.52){
  Object.assign(s,colours(true));
  s.tone=ease(2.37,3.57,t)*(1-ease(4.15,5.49,t));
 }
 if(t>2.91&&t<5.05)tintArm(s,t);
 details(s);
 reaction(s,w,h,running&&!reduce.matches);
 const [W,H,d]=fit(ink,w,h);
 annotate(draw,s,W,H,w);
 if(t>2.76&&t<4.79){
  draw.save();draw.globalAlpha=ease(2.76,3.48,t)*(1-ease(4.11,4.79,t));
  markSite(s,W,H,d);draw.restore()
 }
}
function title(){
 const label=running?'Pause':elapsed>=total?'Replay':'Continue';
 panel.toggleAttribute('data-complete',elapsed>=total);
 control.textContent=label;
 mainButton.setAttribute('aria-label',label+' the PETase illustration')
}
function pause(){
 running=false;cancelAnimationFrame(frame);last=0;
 if(started){show();title()}
}
function tick(now){
 if(!running)return;
 if(last)elapsed=Math.min(total,elapsed+Math.max(0,now-last)*.001);
 last=now;
 if(elapsed>=total){
  pause();
  return
 }
 show(false);
 frame=requestAnimationFrame(tick)
}
function play(){
 if(running){pause();return}
 if(!started||elapsed>=total){elapsed=0;stopName='';status.textContent='A point on the bottle wall.'}
 running=started=true;last=0;
 panel.dataset.view='cut';
 $('.p-call').hidden=true;control.hidden=false;scalebar.hidden=false;canvas.setAttribute('aria-hidden','true');
 title();show();frame=requestAnimationFrame(tick)
}
mainButton.addEventListener('click',play);
document.addEventListener('visibilitychange',()=>{if(document.hidden&&running)pause()});
reduce.addEventListener?.('change',()=>show());

function refresh(){if(!canvas.clientWidth)return;plate();show()}
 observeSize(mainButton,refresh);
 refresh();
 }else{
 const protein=createSurface('.p-model',showFold);
// X is an illustrative annotation on the unmodified reference ribbon.
// Keep the synthetic traces fixed when visitors explore other positions.
const guide=$('.p-guide'),gctx=guide.getContext('2d');
const shell=$('.p-structure');
const example=()=>{range.value=String(notes.find(n=>n.example).id-firstID+1)};
const follow=$('.follow');
let approach=0,introFrame=0,turn=0;
function callout(s,W,H,d){
 const p=s.aim(centerline(s.light)),x=p[0]*W,y=p[1]*H;
 const r=d*Math.max(8,Math.min(12,guide.clientWidth*.024));
 const ctx=gctx;
 ctx.save();ctx.lineCap='round';ctx.lineJoin='round';ctx.lineWidth=d;
 ctx.shadowBlur=3*d;ctx.shadowColor='#043477';
 const ty=(follow.offsetTop+follow.offsetHeight/2)*d;
 const start=(follow.offsetWidth+9)*d;
 const alpha=1-ease(.015,.28,approach);
 follow.style.opacity=alpha;
 ctx.globalAlpha=alpha;ctx.strokeStyle='#e9f6ff';
 ctx.beginPath();ctx.moveTo(start,ty);
 ctx.lineTo(Math.max(start+12*d,x-(y-ty)*.44),ty);
 ctx.lineTo(x,y);ctx.stroke();
 ctx.globalAlpha=1;
 const soft=ctx.createRadialGradient(x,y,r,x,y,2.2*r);
 soft.addColorStop(0,'rgba(255,196,51,.4)');soft.addColorStop(1,'rgba(255,195,60,0)');
 ctx.fillStyle=soft;ctx.fillRect(x-r*2.2,y-r*2.2,4.4*r,4.4*r);
 ctx.shadowBlur=0;ctx.strokeStyle='#ffdc79';ctx.lineWidth=d*1.25;
 ctx.beginPath();ctx.arc(x,y,r*(1+.55*approach),0,2*PI);
 ctx.fillStyle='#083071';ctx.fill();ctx.stroke();
 ctx.beginPath();ctx.arc(x,y,r*(.41+.4*approach),0,2*PI);ctx.fillStyle='#ffda74';ctx.fill();
 ctx.restore()
}
function showFold(){
 if(holder.hidden)return;
 const w=guide.clientWidth,h=guide.clientHeight;
 if(w<1||h<1)return;
 const open=!extra.hidden,aspect=w/h,ref=[0,15,0],spin=rot(ry(angle+turn-approach*6),rx(2),ry(1));
 const goal=rot(spin,rz(-12),rx(-23),ry(142));
 const narrow=1-ease(285,380,w);
 const full=(53+4*narrow)*Math.max(1,1.12/aspect);
 const fov=open?Math.max(58,52*h/Math.max(h-55,1)):full*mixRoot(1,.39,approach);
 const origin=open?[0,1.4+21*fov/h,0]:[(.092+.022*narrow)*aspect*full,-(.016+.046*narrow)*full,0];
 const s={view:rx(0),frame:goal,center:[0,0,0],shift:sub(origin,mv(goal,ref)),fov,dist:121,atoms:[],rods:[],point:[0,0,0,0],time:0,zoom:0,tone:open?1:0,light:(Number(range.value)-1)/264};
 if(open)Object.assign(s,colours());
 else if(approach>0){
  // Recenter the real ribbon on the marked point as the lens moves in.
  const at=mv(goal,centerline(s.light));
  const q=plus(s.shift,at);
  s.shift[0]-=q[0]*approach;s.shift[1]-=q[1]*approach
 }
 s.aim=p=>{
  const z=plus(mv(s.frame,p),s.shift),r=s.dist/(s.dist-z[2])/s.fov;
  return [.5+z[0]*r/aspect,.5-z[1]*r]
 };
 protein(s,w,h,turn!==0||approach>0);
 const [W,H,d]=fit(guide,w,h);
 if(open)thread(s,W,H,d,1,gctx);
 else callout(s,W,H,d)
}
function describe(){
 if(extra.hidden)return;
 const id=position(),n=landmark();
 const label=n?.example?'Variant X · Example':n?n.name+' · '+n.title:(id>290?'Expression tag · ':'Position ')+id;
 const hint=n?.example?(amount?'The amber dot marks the change. White shows nearby amino acids in 3D.':'White follows the chain on either side of the example change.'):n?n.copy:id>290?'The last three positions are part of the tag in the published structure.':amount?'White shows amino acids close to this one in the folded enzyme.':'White follows the amino acids on either side along the chain.';
 range.setAttribute('aria-valuetext',label);
 $('.p-mark').textContent=label;$('.p-mark').style.color=markerColor(n);
 $('#site-copy').textContent=hint;
 $('.p-model').setAttribute('aria-label',label+'. White highlights neighbors '+(amount?'in the folded enzyme.':'along its sequence.'))
}
function update(){describe();showFold()}
const startLabel=stage.getAttribute('aria-label');
function settle(){
 cancelAnimationFrame(introFrame);introFrame=0;turn=0;
}
function setOpen(open){
 settle();panel.dataset.mode=open?'explore':'ready';
 stage.setAttribute('aria-label',open?'Rotate PETase. Drag horizontally or use the arrow keys. Home resets the view.':startLabel);
 extra.hidden=strip.hidden=!open;
 shell.classList.toggle('open',open);
 reveal.setAttribute('aria-expanded',String(open));
 $('.explore span').textContent=open?'Back':'Explore the structure';
 $('.explore i').textContent=open?'−':'+';
 if(!open)$('.p-model').setAttribute('aria-label','A dot marks the example change in Variant X on a reference structure of PETase.');
 angle=0;example();update()
}
reveal.addEventListener('click',e=>{
 setOpen(extra.hidden);
 if(!extra.hidden&&!e.detail)stage.focus({preventScroll:true})
});

root.addEventListener('keydown',event=>{
 if(event.key==='Escape'&&!extra.hidden){event.stopImmediatePropagation();reveal.click();reveal.focus({preventScroll:true})}
},true);
const switches=Array.from(root.querySelectorAll('.p-switch button'));
switches.forEach(b=>b.addEventListener('click',()=>{
 amount=b.dataset.view==='fold'?1:0;
 switches.forEach(other=>other.setAttribute('aria-pressed',String(b===other)));
 update()
}));
let pressing=null,turning=null,block=0,held=null,drawMark=0;
function queue(){
 if(drawMark)return;
 drawMark=requestAnimationFrame(()=>{drawMark=0;showFold()})
}
function scrub(event){
 const box=strip.getBoundingClientRect(),sc=(box.width-16)/264;
 const q=firstID+clamp((event.clientX-box.left-8)/(box.width-16))*264;
 const speed=Math.abs(event.clientX-pressing.x)/Math.max(1,event.timeStamp-pressing.time);
 pressing.x=event.clientX;pressing.time=event.timeStamp;
 if(speed>.45||!held||Math.abs(held-q)*sc>13)held=null;
 if(!held&&speed<.45)held=notes.find(n=>Math.abs(n.id-q)*sc<10)?.id;
 const id=Math.round(held||q);
 if(id!==position()){range.value=String(id-firstID+1);describe();queue()}
}
strip.addEventListener('click',e=>{if(e.target!==range)e.preventDefault()});
strip.addEventListener('pointerdown',e=>{
 if(!e.isPrimary||e.button)return;
 e.preventDefault();held=null;
 pressing={id:e.pointerId,x:e.clientX,y:e.clientY,time:e.timeStamp,wait:e.pointerType==='touch'};
 strip.setPointerCapture(e.pointerId);
 if(!pressing.wait){range.focus({preventScroll:true});scrub(e)}
});
strip.addEventListener('pointermove',e=>{
 if(!pressing||pressing.id!==e.pointerId)return;
 if(pressing.wait){
  const x=Math.abs(e.clientX-pressing.x),y=Math.abs(e.clientY-pressing.y);
  if(y>x&&y>4){pressing=null;return}
  if(x<3)return;
  pressing.wait=false
 }
 scrub(e)
});
range.addEventListener('input',update);
function jump(next){
 const order=next?notes:notes.slice().reverse();
 range.value=String((order.find(n=>next?n.id>position():n.id<position())||order[0]).id-firstID+1);
 update()
}
for(const b of root.querySelectorAll('[data-jump]'))b.addEventListener('click',()=>jump(+b.dataset.jump===1));
range.addEventListener('keydown',e=>{
 if(!['PageUp','PageDown'].includes(e.key))return;
 e.preventDefault();jump(e.key==='PageUp')
});
stage.addEventListener('pointerdown',e=>{
 if(extra.hidden||!e.isPrimary||e.button)return;
 turning={id:e.pointerId,u:e.clientX,v:e.clientY,angle,live:false};
 stage.setPointerCapture(e.pointerId)
});
stage.addEventListener('pointermove',e=>{
 if(!turning||turning.id!==e.pointerId)return;
 const dx=e.clientX-turning.u;
 if(!turning.live&&(Math.abs(dx)<4||Math.abs(dx)<Math.abs(e.clientY-turning.v)))return;
 turning.live=true;angle=turning.angle+dx*175/stage.clientWidth;queue()
});
for(const k of ['pointerup','pointercancel','lostpointercapture']){
 stage.addEventListener(k,e=>{
  if(turning?.id!==e.pointerId)return;
  if(turning.live)block=performance.now()+350;
  turning=null
 });
 strip.addEventListener(k,e=>{
  if(pressing?.id!==e.pointerId)return;
  if(k==='pointerup'&&pressing.wait)scrub(e);
  pressing=null;held=null
 })
}
stage.addEventListener('click',e=>{
 if(extra.hidden){settle();root.dispatchEvent(new Event('pz-start'));return}
 if(e.detail&&performance.now()<block)return;
 angle=angle?0:-38;queue()
});
stage.addEventListener('keydown',e=>{
 if(extra.hidden)return;
 if(!['ArrowLeft','ArrowRight','Home'].includes(e.key))return;
 e.preventDefault();angle=e.key==='Home'?0:angle+(e.key==='ArrowLeft'?-9:9);queue()
});

reveal.hidden=holder.hidden=false;holder.style.visibility=reveal.style.visibility="";
 example();
 root.addEventListener('pz-camera',e=>{approach=e.detail;showFold()});
 const landed=performance.now();
 function rest(now){
  if(reduce.matches||document.hidden||now-landed>=1850){settle();showFold();return}
  turn=-14*(1-ease(0,1850,now-landed));showFold();
  introFrame=requestAnimationFrame(rest)
 }
 rest(landed);observeSize(guide,showFold);
 }
 }
let loaded=false,requested=false,failed=false,loading=false;
function requestPlay(){
 if(loaded)return;
 requested=true;
 $('.p-link').textContent='Loading…';
 if(failed)loadModel()
}
async function loadModel(){
 if(loading||loaded)return;
 loading=true;
 try{
  const response=await fetch('/assets/petase-6eqe.bin');
  if(!response.ok)throw Error('Unavailable structure');
  const bin=new Uint8Array(await response.arrayBuffer());
  if(bin.length!==shape.n*shape.sides*10)throw Error('Incomplete structure');
  mount(bin);
  loaded=true;
  status.textContent='';
  if(research){
   mainButton.removeEventListener('click',requestPlay);
   $('.p-link').textContent='Look inside';
   plate();
   if(requested)mainButton.click()
  }
 }catch(error){
  failed=true;
  if(research){
   $('.p-link').textContent='Retry zoom';
   mainButton.setAttribute('aria-label','Retry the PETase illustration');
   status.textContent='The illustration could not load. Press Retry zoom to try again.'
  }else{
   reveal.hidden=holder.hidden=true;
   root.dispatchEvent(new Event('pz-model-error'));
  }
  console.warn('PETase illustration unavailable.',error)
 }finally{loading=false}
}
if(research){
 mainButton.hidden=false;
 mainButton.addEventListener('click',requestPlay);
 plate();
 observeSize(mainButton,()=>{if(!loaded)plate()})
}else{
 // Reserve the final space while the reference mesh is in transit.
 holder.style.visibility=reveal.style.visibility="hidden";
 reveal.hidden=holder.hidden=false;
}
loadModel();
})();

// R16 reference engineering model. Node 20+, public inputs only; research results private.
import {createHash} from 'node:crypto';
import {writeFileSync} from 'node:fs';
function r16(csv,yml){
 const q=1.602176634e-19,h=6.62607015e-34,c=299792458,kB=1.380649e-23;
 const rows=csv.trim().split(/\r?\n/).slice(2).map(l=>l.split(",").map(Number));
 const nk=yml.split(/\r?\n/).map(l=>l.trim()).filter(l=>/^\d[\d.eE+-]+\s+\d[\d.eE+-]+\s+\d[\d.eE+-]+$/.test(l)).map(l=>l.split(/\s+/).map(Number));
 if(rows.length!==2002||nk.length!==121)throw Error("Input row count");
 const trap=(f)=>rows.slice(1).reduce((a,b,i)=>a+f(rows[i],b),0);
 const power=trap((a,b)=>(b[0]-a[0])*(a[2]+b[2])/2);
 const photon=trap((a,b)=>{const d=b[0]-a[0];return d*(2*a[0]*a[2]+a[0]*b[2]+b[0]*a[2]+2*b[0]*b[2])/6*1e-9/(h*c)});
 function nkAt(l){
  const x=(l-250)/10; const i=Math.max(0,Math.min(119,Math.floor(x))); const t=x-i;
  return [nk[i][1]*(1-t)+nk[i+1][1]*t,Math.exp((1-t)*Math.log(nk[i][2])+t*Math.log(nk[i+1][2]))];
 }
 function makeGrid(sub){
   const out=[];
   for(let i=0;i<rows.length-1;i++){let a=rows[i],b=rows[i+1];if(a[0]>=1450)break;
    const end=Math.min(1450,b[0]),dx=(end-a[0])/sub;
    for(let j=0;j<sub;j++){const l=a[0]+(j+.5)*dx, I=a[2]+(b[2]-a[2])*(l-a[0])/(b[0]-a[0]);const [n,k]=nkAt(l);
     out.push([l,I*dx,n,4*Math.PI*k/(l*1e-9)]);
    }
   } return out;
 }
 const grids=[makeGrid(2),makeGrid(8)];
 function optics(g,thick,ar,Rb){
   let P=0,J=0,Rtot=0,L=0;
   for(const [l,w,n,alpha] of g){
    const a=(1-2)/(1+2), b=(2-n)/(2+n), cs=Math.cos(4*Math.PI*2*ar/l);
    const R=(a*a+b*b+2*a*b*cs)/(1+a*a*b*b+2*a*b*cs);
    const x=Math.exp(-alpha*thick*1e-6),den=1-R*Rb*x*x;
    const A=(1-R)*(1-x)*(1+Rb*x)/den;
    const refl=R+(1-R)**2*Rb*x*x/den;
    const rear=(1-R)*(1-Rb)*x/den;
    if(Math.abs(A+refl+rear-1)>2e-14)throw Error("optical balance");
    P+=A*w;J+=A*w*l*1e-9/(h*c)*q/1e4;Rtot+=refl*w;L+=rear*w;
   }
   return {Pabs:P,Jph:J,Pref:Rtot,Prear:L,unmodeled:power-P-Rtot-L};
 }
 function electrical(Jph,thick,par){
  const {T=300,ni=1e10,p0=1e16,tau=.001,S=5,Rs=.3,Rsh=10000}=par;
  const n0=ni*ni/p0,VT=kB*T/q,L=thick*1e-4;
  function J(v){const x=ni*ni*Math.expm1(v/VT);
   const dn=2*x/(p0+n0+Math.sqrt((p0+n0)**2+4*x)),n=n0+dn,p=p0+dn;
   const srh=L*x/(tau*(n+p+2*ni)),aug=L*x*(2.8e-31*n+9.9e-32*p),rad=L*4.73e-15*x,surf=2*S*x/(n+p+2*ni);
   return Jph-q*(srh+aug+rad+surf)-v/Rsh;
  }
  let lo=0,hi=.85;
  if(J(hi)>0)throw Error("Voc bracket");
  for(let i=0;i<60;i++){const m=(lo+hi)/2;if(J(m)>0)lo=m;else hi=m;}
  const voc=(lo+hi)/2;
  let l=0,u=voc;
  for(let i=0;i<60;i++){const m=(l+u)/2;if(m-Rs*J(m)<0)l=m;else u=m;}
  const vsc=(l+u)/2;
  let pl=0,pu=0,vm=0,jm=0,N=8192;
  for(let i=0;i<N;i++){const a=vsc+(voc-vsc)*i/N,b=vsc+(voc-vsc)*(i+1)/N,ja=Math.max(0,J(a)),jb=Math.max(0,J(b)),va=Math.max(0,a-Rs*ja),vb=Math.max(0,b-Rs*jb);
   const P=va*ja;if(P>pl){pl=P;vm=va;jm=ja;}pu=Math.max(pu,vb*ja);
  }
  return {Voc:voc,Jsc:J(vsc),Vmp:vm,Jmp:jm,Plo:pl*1e4,Phi:pu*1e4,etaLo:100*pl*1e4/power,etaHi:100*pu*1e4/power};
 }
 const baseline=[],par={};
 for(const [name,L,d,Rb] of [["bare",160,0,.30],["AR",160,75,.30],["AR+rear",160,75,.95]]){
  const o=optics(grids[1],L,d,Rb);baseline.push({name,L,d,Rb,...o,...electrical(o.Jph,L,par)});
 }
 let best=null; const scans=[];
 for(const L of [80,100,120,140,160,180,200]){
  let opt=null;
  for(let d=45;d<=110;d++){let o=optics(grids[0],L,d,.95);if(!opt||o.Jph>opt.Jph)opt={L,d,...o};}
  const o=optics(grids[1],L,opt.d,.95);let res={L,d:opt.d,Rb:.95,...o,...electrical(o.Jph,L,par)};scans.push(res);if(!best||res.Plo>best.Plo)best=res;
 }
 const corners=[];
 for(const L of [best.L-10,best.L+10])for(const d of [best.d-5,best.d+5])for(const Rb of [.92,.98]){
  const o=optics(grids[1],L,d,Rb);corners.push({L,d,Rb,...o,...electrical(o.Jph,L,{tau:.0008,S:7,Rs:.45})});
 }
 const a=optics(grids[0],best.L,best.d,.95),b=optics(grids[1],best.L,best.d,.95);
 return {rows:rows.length,materialRows:nk.length,range:[rows[0][0],rows.at(-1)[0]],power,photon,baseline,scans,best,cornerWorst:corners.reduce((a,b)=>a.etaLo<b.etaLo?a:b),cornerBest:corners.reduce((a,b)=>a.etaLo>b.etaLo?a:b),refinement:{Pabs:Math.abs(a.Pabs-b.Pabs),Jph:Math.abs(a.Jph-b.Jph)},assumptions:{T:300,ni_cm3:1e10,p0_cm3:1e16,tau_s:.001,S_cm_s:5,Rs_ohm_cm2:.3,Rsh_ohm_cm2:10000}};
}
const urls=['https://raw.githubusercontent.com/pvlib/pvlib-python/v0.11.2/pvlib/data/ASTMG173.csv','https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/main/Si/nk/Green-2008.yml'];
const hashes=['9ccb12c10ea3238d13ab9a02425f013fdbbb4f6e','ffbcfac5ec37c6a04f9b9d22d75586c621c0430f'];
const input=await Promise.all(urls.map(async (url,i)=>{const r=await fetch(url);if(!r.ok)throw Error(r.status);const b=Buffer.from(await r.arrayBuffer());const sha=createHash('sha1').update('blob '+b.length+'\\0'.replace('\\0','\u0000')).update(b).digest('hex');if(sha!==hashes[i])throw Error('Source changed: '+sha);return b.toString('utf8');}));
const result=r16(...input);writeFileSync('R16_reference_results.json',JSON.stringify(result,null,2));console.log(JSON.stringify(result,null,2));

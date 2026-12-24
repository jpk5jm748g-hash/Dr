#!/usr/bin/env python3
"""R02 interval theorems for dynamic read, PVT, noise and finite design optimization.
All data are benchmark calculations; no PDK or fabricated measurements."""
from sram import *
import heapq,itertools
iv.dps=42
Z=I(0);one=I(1); Cb=I('20e-15'); CX=I('2e-17'); rr=I('.024')
D1=I('.04');D0=I('.015')
def band(a,b):return iv.mpf([str(a),str(b)])
def jmag(g,lo,d,T,a=ai):
 u=U(T);return a*iv.exp((g-lo-vi)/(ni*u))*(1-iv.exp(-d/u))
def imin(a,b):return iv.mpf([min(a.a,b.a),min(a.b,b.b)])
def cert(V,T,w,arch='8T',m=8,frac='.2',rw=I('.22'),cap=ci,eps=Z):
 l=V*I(frac);h=V*(one-I(frac));u=U(T);em=iv.exp(-rr/(ni*u));ep=1/em
 off=axi*iv.exp(-vi/(ni*u))*ep
 H=em*jmag(h,Z,l,T)-ep*jmag(l,Z,h,T)-off
 Wd=em*jmag(w,Z,l,T,axi)-ep*jmag(V,Z,h,T)
 Wu=em*(jmag(h,Z,l,T)+jmag(w,h,l,T,axi))-ep*jmag(l,Z,h,T)
 if arch=='6T':
  core=H+off
  RL=core-ep*jmag(rw,l,h,T,axi);RH=core-ep*jmag(rw,Z,h,T,axi)
  on=em*jmag(rw,l,h-D1-2*eps,T,axi)-I(m-1)*off
  io=ep*jmag(rw,h,l,T,axi)+I(m-1)*off
  extra=Z;ch=Cb*(D1+eps);cl=Cb*(D0-eps);geom=h-D1-2*eps
 else:
  RL=RH=H;extra=I(m)*CX*V/Cb;z=V/8;geom=V*I('.875')-D1-2*eps-extra
  on=em*imin(jmag(V,z,geom,T),jmag(h,Z,z,T))
  io=ep*ai*(iv.exp((l-vi)/(ni*u))+I(m-1)*iv.exp(-vi/(ni*u)))
  ch=Cb*(D1+eps)+2*I(m)*CX*V;cl=Cb*(D0-eps)-CX*V
 # positive margins; use cross-multiplied timing gap for rigorous pruning
 gap=cl*on-ch*io
 signs=[H,Wd,Wu,RL,RH,on,io,geom,cl,gap]
 # read deadline 1 us and write deadline 100 ns, both as sufficient criteria
 signs += [I('1e-6')*on-ch,I('1e-7')*Wd*Wu-cap*h*(Wd+Wu)]
 ok=all(pos(x) for x in signs) and bool(w.a>=V.b) and bool(w.b<I('.396'))
 tw=cap*h*(1/Wd+1/Wu) if pos(Wd) and pos(Wu) else None
 lo=ch/on if pos(on) else None;hi=cl/io if pos(io) else None
 if ok:
  t=(upper(lo)+min(lower(hi),1e-6))/2
  ok=bool(I(t)>lo.b) and bool(I(t)<hi.a) and bool(I(t)<I('1e-6'))
 else:t=math.nan
 return signs,dict(arch=arch,rows=m,frac=frac,hold_A=lower(H),read_low_A=lower(RL),read_high_A=lower(RH),write_down_A=lower(Wd),write_up_A=lower(Wu),read_lo_ns=upper(lo)*1e9 if lo is not None else math.nan,read_hi_ns=lower(hi)*1e9 if hi is not None else math.nan,read_chosen_ns=t*1e9,write_ns=upper(tw)*1e9 if tw is not None else math.nan,certified=ok)
def pvt2():
 out=[]
 for arch,m,frac,w in [('6T',4,'.15',band('.393','.395')),('8T',8,'.2',band('.388','.392')),('10T',8,'.2',band('.388','.392'))]:
  for k in range(273*4,350*4):
   _,d=cert(band('.309','.311'),band(k/4,(k+1)/4),w,arch,m,frac)
   d.update(Tlo=k/4,Thi=(k+1)/4,Vlo=.309,Vhi=.311,wlo=lower(w),whi=upper(w));out.append(d)
 dump('r02_dynamic_pvt.csv',out)
 for a in ['6T','8T','10T']:
  x=[d for d in out if d['arch']==a];p=[d for d in x if d['certified']];print(a,len(p),len(x),'maxwrite',max((d['write_ns'] for d in p),default=None),'read',min((d['read_chosen_ns'] for d in p),default=None),max((d['read_chosen_ns'] for d in p),default=None))
 return out

def noise2():
 # reflected diffusion, low x=Q, high-complement x=V-QB; threshold uncertainty box.
 # guard band a=.1V, l=.2V. max sum of forward+reverse event-current magnitudes
 # on band: pull-down gate<=V, pull-up gate<=l, access gate=0. all lo>=0.
 V=I('.31');a=V*I('.1');l=V*I('.2');h=V*I('.8');out=[]
 for capf in [1,2,4,8,16,32,64]:
  cap=I(capf)*I('1e-15');worst=0.;kmin=math.inf;dmax=0.;lmin=math.inf
  for k in range(273*4,350*4):
   T=band(k/4,(k+1)/4);u=U(T);em=iv.exp(-rr/(ni*u));ep=1/em
   H=em*jmag(h,Z,a,T)-ep*jmag(l,Z,V-a,T)-ep*axi*iv.exp(-vi/(ni*u))
   # two directional Poisson terms each <= the saturated forward rate
   S=2*ep*(ai*iv.exp((V-vi)/(ni*u))+ai*iv.exp((l-vi)/(ni*u))+axi*iv.exp(-vi/(ni*u)))
   kap=H/cap;D=I('1.602176634e-19')*S/cap**2
   # choose conservative constants as decimal outward-rounded floats then verify inclusion
   kl=I(lower(kap)*.999999999999);du=I(upper(D)*1.000000000001);assert bool(kl<kap.a) and bool(du>D.b) and pos(kl)
   lam=kl/(2*du);rate=kl*lam/(2*(iv.exp(lam*(l-a))-1)**2)
   worst=max(worst,math.nextafter(upper(rate),math.inf));kmin=min(kmin,lower(kl));dmax=max(dmax,upper(du));lmin=min(lmin,lower(lam*(l-a)))
  for sec in [1,3600,86400,31536000]:
   p=min(1.,math.nextafter(upper(I(worst)*I('1.000000000001')*2*1048576*sec),math.inf));out.append(dict(C_fF=capf,Tlo=273,Thi=350,mission_s=sec,per_face_rate_bound_per_s=worst,union_array_exit_bound=p,minimum_inward_V_per_s=kmin,maximum_variance_V2_per_s=dmax,minimum_barrier_exponent=lmin,scope='reflected diffusion, fixed V=.31, temperature within one bin, initially inner box, hold only'))
 dump('r02_noise.csv',out);print('noise 1d',[(d['C_fF'],d['union_array_exit_bound']) for d in out if d['mission_s']==86400]);return out

def tail2():
 # exact rational arithmetic for Chebyshev and fourth moments; subGaussian using interval exp.
 n=I(2**20*8);z=I(8);rows=[]
 for name,p in [('Gaussian Mills',n*iv.sqrt(2/iv.pi)*iv.exp(-z*z/2)/z),('subGaussian',2*n*iv.exp(-z*z/2)),('variance only',n/z**2),('fourth moment <=3 sigma^4',3*n/z**4)]:
  b=min(1.,math.nextafter(upper(p),math.inf));rows.append(dict(model=name,z=8,fail_upper=b,yield_lower=max(0.,math.nextafter(1-b,-math.inf))))
 dump('r02_tails.csv',rows);return rows

def opt2():
 # continuous-global epsilon bracket on declared sufficient-criterion design class (8T, m=8, T=300 K).
 # voltage box represented in integer microvolts. E in fJ = 5*w^2+65*V^2.
 # endpoints integer -> exact rational values. branch bounds by monotonic objective + interval exclusions.
 from fractions import Fraction
 def val(k):return str(k/1e6)
 def evalbox(a,b,c,d):return cert(band(val(a),val(b)),I(300),band(val(c),val(d)),'8T',8,'.2')[0]
 def cost(a,c):return 65*a*a+5*c*c # fJ * 1e12
 def feasible(a,c):return cert(I(val(a)),I(300),I(val(c)),'8T',8,'.2')[1]['certified']
 best=(cost(310000,390000),310000,390000);assert feasible(best[1],best[2]);heap=[];seq=itertools.count();counts=dict(excluded=0,cost=0,split=0,unresolved=0)
 def add(a,b,c,d):
  if c>b or d>=a:pass
  if d<a:return
  lb=cost(a,c)
  if lb>=best[0]:counts['cost']+=1;return
  heapq.heappush(heap,(lb,next(seq),a,b,c,d))
 add(120000,350000,120000,395000)
 # 0.02 fJ absolute epsilon certificate, stop when globally queued bound is close.
 eps=20_000_000_000 # .02 fJ * 1e12
 while heap and heap[0][0]<best[0]-eps:
  lb,_,a,b,c,d=heapq.heappop(heap)
  if d<a:counts['excluded']+=1;continue
  s=evalbox(a,b,c,d)
  # if any strict necessary inequality <=0 throughout, no point can meet declared sufficient constraints.
  if any(bool(x.b<=0) for x in s):counts['excluded']+=1;continue
  for vv,ww in [(a,max(a,c)),((a+b)//2,max((a+b)//2,(c+d)//2)),(b,d),(a,d)]:
   if a<=vv<=b and c<=ww<=d and vv<=ww and cost(vv,ww)<best[0] and feasible(vv,ww):best=(cost(vv,ww),vv,ww)
  if lb>=best[0]-eps:heapq.heappush(heap,(lb,next(seq),a,b,c,d));break
  if b-a>=d-c and b>a:
   mid=(a+b)//2;add(a,mid,c,d);add(mid,b,c,d)
  elif d>c:
   mid=(c+d)//2;add(a,b,c,mid);add(a,b,mid,d)
  else:
   counts['unresolved']+=1;heapq.heappush(heap,(lb,next(seq),a,b,c,d));break
  counts['split']+=1
  if counts['split']>=30000:break
 lb=min(best[0],heap[0][0] if heap else best[0]);out=dict(domain_V=[.12,.35],domain_W=[.12,.395],T_K=300,rows=8,objective='5 W^2 +65 V^2 fJ switched-capacitance proxy',global_lower_fJ=lb/1e12,feasible_upper_fJ=best[0]/1e12,gap_fJ=(best[0]-lb)/1e12,V=best[1]/1e6,W=best[2]/1e6,counts=counts,queued_boxes=len(heap),scope='declared sufficient-criterion feasible set only')
 (DATA/'r02_opt.json').write_text(json.dumps(out,indent=2));print(out);return out
if __name__=='__main__':
 pvt2();noise2();tail2();opt2()

#!/usr/bin/env python3
"""Declared weak-inversion model; not a foundry PDK."""
import csv,json,math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.integrate import solve_ivp,quad
from scipy.special import erfc,ndtr
from mpmath import iv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'; FIG=ROOT/'figures'
KQ=1.380649e-23/1.602176634e-19; N=1.5; VT=.42; A=1e-5; AX=.65*A; C=1e-15; CBL=20e-15; CW=5e-15; SIG=.003

def j(g,s,d,T=300,a=A):
 u=KQ*T;lo=min(s,d);hi=max(s,d)
 return np.sign(d-s)*a*np.exp((g-lo-VT)/(N*u))*(-np.expm1(-(hi-lo)/u))
def f(q,b,V,T,wl=None,bl=0):
 return j(V-b,0,V-q,T)-j(b,0,q,T)+(0 if wl is None else j(wl,q,bl,T,AX))
def vtc(g,V,T,read=False):return brentq(lambda q:f(q,g,V,T,V if read else None,V),0,V,xtol=1e-15)
def hold_snm(V,T):
 u=KQ*T;a=V/(2*u)
 if a<=math.log1p(N):return 0.,V/2
 def h(x):return math.log(-math.expm1(-a-x))-math.log(-math.expm1(-a+x))
 def hp(x):return 1/math.expm1(a+x)+1/math.expm1(a-x)
 x=brentq(lambda x:hp(x)-2/N,0,a*(1-1e-13)); z=brentq(lambda x:h(x)-2*x/N,x,a*(1-1e-13))
 return u*(x-N*h(x)/2),V/2-u*z

def read_snm(V,T):
 g=lambda x:vtc(vtc(x,V,T,True),V,T,True)-x
 xs=np.linspace(0,V,301);rr=[brentq(g,a,b,xtol=1e-13) for a,b in zip(xs[:-1],xs[1:]) if g(a)*g(b)<0]
 if len(rr)!=3:return 0.,len(rr)
 lo,mid,hi=rr
 def inv(x):return brentq(lambda y:f(x,y,V,T,V,V),0,V,xtol=1e-14)
 # In left lobe f is above inverse; axis-aligned square fits iff f(x+s)>=inv(x)+s.
 def size(x):
  lower=inv(x); bound=mid-x
  fun=lambda s:vtc(x+s,V,T,True)-lower-s
  if fun(0)<=0 or bound<=0:return 0.
  return brentq(fun,0,bound,xtol=1e-13) if fun(bound)<0 else bound
 xs=np.linspace(lo+1e-10,mid-1e-10,61); ss=[size(x) for x in xs];i=int(np.argmax(ss));opt=minimize_scalar(lambda x:-size(x),bounds=(xs[max(0,i-1)],xs[min(len(xs)-1,i+1)]),method='bounded',options={'xatol':1e-13})
 return max(0,-opt.fun),len(rr)
# mpmath interval arithmetic, decimal input; interval signs, not an exhaustive physical-process proof.
iv.dps=45
I=lambda x:iv.mpf(str(x)); U=lambda T:I('1.380649e-23')/I('1.602176634e-19')*I(T)
ni=I('1.5');vi=I('.42');ai=I('1e-5');axi=I('6.5e-6');ci=I('1e-15');cbli=I('20e-15')
def ji(g,lo,hi,T,a=ai):
 u=U(T);return a*iv.exp((g-lo-vi)/(ni*u))*(1-iv.exp(-(hi-lo)/u))
def lower(x):return float(x.a)
def upper(x):return float(x.b)
def pos(x):return bool(x.a>0)
def box(V,T,r,boost,arch='8T',b=0.,rows=16):
 v=I(V);rad=I(r);wl=v+I(boost);l=v*I('.2');h=v-l;u=U(T);em=iv.exp(-rad/(ni*u));ep=1/em
 off=axi*iv.exp(-vi/(ni*u))*ep
 hl=em*ji(h,I(0),l,T)-ep*ji(v-h,I(0),v-l,T)-off
 hh=em*ji(v-l,I(0),v-h,T)-ep*ji(l,I(0),h,T)-off
 rl=em*ji(h,I(0),l,T)-ep*(ji(v-h,I(0),v-l,T)+ji(v,l,v,T,axi))
 rh=em*(ji(v-l,I(0),v-h,T)+ji(v,h,v,T,axi))-ep*ji(l,I(0),h,T)
 wd=em*ji(wl,I(b),l,T,axi)-ep*ji(v,I(0),v-l,T)
 wu=em*(ji(v-l,I(0),v-h,T)+ji(wl,h,v,T,axi))-ep*ji(l,I(0),h,T)
 hold=pos(hl) and pos(hh);read=(pos(rl) and pos(rh)) if arch=='6T' else hold;write=pos(wd) and pos(wu)
 tw=ci*((v-l)/wd+h/wu) if write else None
 dhi=I('.04');dlo=I('.015');z=v/8
 on1=em*ji(v,z,v-dhi,T);on2=em*ji(h,I(0),z,T)
 ion=on1 if bool(on1.b<on2.a) else on2 if bool(on2.b<on1.a) else iv.mpf([min(on1.a,on2.a),min(on1.b,on2.b)])
 ioff=ep*ai*iv.exp((l-vi)/(ni*u))+I(rows-1)*ep*ai*iv.exp(-vi/(ni*u))
 tmin=cbli*dhi/ion;tmax=cbli*dlo/ioff
 sense=arch!='6T' and bool(v-dhi>z) and bool(tmin.b<tmax.a)
 t=(upper(tmin)+lower(tmax))/2 if sense else math.nan
 sense=sense and bool(I(t)>tmin.b) and bool(I(t)<tmax.a)
 twsafe=upper(tw)*1.001 if write else math.nan
 if write:assert bool(I(twsafe)>tw.b)
 e=(CW*(V+boost)**2+2*CBL*V**2+CW*V**2+(1 if arch=='8T' else 2)*CBL*V**2) if arch!='6T' else math.nan
 return dict(arch=arch,V=V,T=T,r=r,boost=boost,rows=rows,hold=hold,read_box=read,write=write,sense=sense,feasible=hold and read and write and sense,hold_face_min_A=min(lower(hl),lower(hh)),read_clamped_face_min_A=min(lower(rl),lower(rh)),write_face_min_A=min(lower(wd),lower(wu)),write_time_s=twsafe,read_min_s=upper(tmin),read_max_s=lower(tmax),read_chosen_s=t if sense else math.nan,cap_proxy_J=e)
def dump(name,rows):
 with open(DATA/name,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
 rows=[]
 for V in np.arange(.08,.351,.01):
  V=round(float(V),2);hs,qlo=hold_snm(V,300);rs,nr=read_snm(V,300)
  rows.append(dict(V=V,T=300,hold_snm_V=hs,read6_snm_V=rs,read8_10_ideal_snm_V=hs,hold_low_V=qlo,read_root_count_numerical=nr))
 dump('snm.csv',rows)
 grid=[box(round(float(v),2),T,.024,boost,arch) for arch in ['6T','8T','10T'] for T in [273,300,350] for v in np.arange(.10,.351,.01) for boost in [0.,.04,.08,.12]];dump('interval_grid.csv',grid)
 valid=[x for x in grid if x['feasible'] and x['T']==300 and x['V']+x['boost']<VT-x['r'] and x['write_time_s']<=100e-6 and x['read_chosen_s']<=100e-6]
 if not valid:
  print('No qualifying design; best raw:',[x for x in grid if x['feasible'] and x['T']==300][:4]);raise RuntimeError('No feasible grid point')
 best=min(valid,key=lambda x:(x['cap_proxy_J'],x['V'],x['boost']))
 wm=[]
 for v in [.2,.25,.3,.35,best['V']]:
  for bo in [.04,.08,.12]:
   ok=[i/10000 for i in range(0,int(.2*v*10000)) if box(v,300,.024,bo,b=i/10000)['write']]
   wm.append(dict(V=v,boost=bo,certified_BL_low_V=max(ok) if ok else math.nan,step_V=.0001))
 dump('write_margin_grid.csv',wm)
 v=best['V'];bo=best['boost'];_,lo=hold_snm(v,300);tstop=best['write_time_s']
 def rhs(t,x):
  w=v+bo if t<tstop else None
  return [f(x[0],x[1],v,300,w,0)/C,f(x[1],x[0],v,300,w,v)/C]
 sol=solve_ivp(rhs,[0,2*tstop],[v-lo,lo],method='Radau',rtol=2e-9,atol=1e-11,max_step=tstop/50,dense_output=True);assert sol.success
 ts=np.linspace(0,2*tstop,301);xs=sol.sol(ts);assert xs[0,-1]<.2*v and xs[1,-1]>.8*v
 dump('write_transient.csv',[dict(t_s=t,Q_V=q,QB_V=b) for t,q,b in zip(ts,*xs)])
 cert=[]
 for m in [1024,65536,1048576]:
  for d in [8,10]:
   # Mills upper bound: 2 Phi(-z) <= sqrt(2/pi) exp(-z*z/2)/z; interval evaluated.
   z=I('.024')/I('.003');piv=I(m*d)*iv.sqrt(2/iv.pi)*iv.exp(-z*z/2)/z
   p=min(1.,math.nextafter(upper(piv),math.inf));cert.append(dict(cells=m,devices_per_cell=d,r_V=.024,sigma_V=SIG,gaussian_union_failure_bound=p,yield_lower_bound=math.nextafter(1-p,-math.inf),scope='threshold-box deterministic cell model only'))
 dump('yield_bounds.csv',cert)
 corr=[]
 for rho in [0,.25,.75,.95]:
  if rho==0:y=(1-erfc(3/math.sqrt(2)))**64
  else:
   def integr(z):
    p=ndtr((3-math.sqrt(rho)*z)/math.sqrt(1-rho))-ndtr((-3-math.sqrt(rho)*z)/math.sqrt(1-rho));return math.exp(-z*z/2)/math.sqrt(2*math.pi)*p**64
   y=quad(integr,-12,12,epsabs=1e-12)[0]
  corr.append(dict(rho=rho,devices=64,r_sigma=3,box_probability=y))
 dump('correlated_box.csv',corr)
 summary=dict(model='illustrative weak inversion; no PDK',vcrit_V=2*KQ*300*math.log1p(N),best=best,gaussian_union_1M_8T=cert[-2],hold_snm_at_best_V=hold_snm(v,300)[0],read6_snm_at_best_V=read_snm(v,300)[0],candidates=len(valid))
 (DATA/'summary.json').write_text(json.dumps(summary,indent=2))
 plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160})
 fig,ax=plt.subplots(figsize=(6.6,3.5));ax.plot([x['V'] for x in rows],[1000*x['hold_snm_V'] for x in rows],label='Hold / ideal isolated read');ax.plot([x['V'] for x in rows],[1000*x['read6_snm_V'] for x in rows],label='6T clamped read');ax.set(xlabel='Supply voltage (V)',ylabel='SNM (mV)');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(FIG/'snm.pdf');plt.close(fig)
 fig,ax=plt.subplots(figsize=(4.8,4.5));g=np.linspace(0,v,301)
 for rd,sty,lab in [(False,'-','Hold'),(True,'--','6T clamped read')]:
  fs=np.array([vtc(x,v,300,rd) for x in g]);ax.plot(g,fs,sty,label=lab);ax.plot(fs,g,sty,color=ax.lines[-1].get_color())
 ax.set(xlabel='Q (V)',ylabel='QB (V)',aspect='equal');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(FIG/'butterfly.pdf');plt.close(fig)
 fig,ax=plt.subplots(figsize=(6.6,3.3));ax.plot(ts*1e6,xs[0],label='Q');ax.plot(ts*1e6,xs[1],label='QB');ax.axvline(tstop*1e6,ls=':',color='k',label='Write release');ax.set(xlabel='Time (microseconds)',ylabel='Storage node (V)');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(FIG/'write.pdf');plt.close(fig)
 fig,ax=plt.subplots(figsize=(6.6,3.3));zs=np.linspace(4,10,301);ax.semilogy(zs,np.minimum(1,1048576*8*erfc(zs/np.sqrt(2))));ax.axvline(8,ls=':',color='k');ax.set(xlabel='Threshold radius / marginal sigma',ylabel='Array failure upper bound (exact marginal tail)');ax.grid(alpha=.2,which='both');fig.tight_layout();fig.savefig(FIG/'yield.pdf');plt.close(fig)
 print(json.dumps(summary,indent=2))
if __name__=='__main__':main()

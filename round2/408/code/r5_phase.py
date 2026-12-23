"""Supporting-tangent and caloric stability interval certificate, archived EOS.
IEEE binary64 basic arithmetic; elementary functions via enclosed Taylor series."""
import csv,json
import numpy as np
from pathlib import Path
import eos as e
from continuous import iv,lo,hi,add,sub,mul,div,neg
D=Path(__file__).resolve().parent.parent/'data'
def sq(a):
 l,u=a;return np.maximum(0,lo(np.where((l<=0)&(u>=0),0,np.minimum(l*l,u*u)))),hi(np.maximum(l*l,u*u))
def powi(a,n):
 if n==0:return iv(1.)
 if n==1:return a
 z=sq(powi(a,n//2));return mul(z,a) if n%2 else z
def exppt(x):
 x=np.asarray(x);assert np.all(x<=100);y=np.maximum(x,-100)/256;a=np.ones_like(y);z=a.copy()
 # |y|<=.391, 18th-order remainder <2e-23, roundoff <4e-14.
 for j in range(1,19):a=a*y/j;z=z+a
 b=(np.maximum(0,lo(z-4e-14)),hi(z+4e-14))
 for j in range(8):b=sq(b)
 return np.where(x<-100,0,b[0]),b[1]
def exp(a):return exppt(a[0])[0],exppt(a[1])[1]
def ls(m):
 y=(m-1)/(m+1);z=y.copy();a=y.copy();y2=y*y
 for j in range(1,30):a=a*y2;z=z+a/(2*j+1)
 return 2*z
LN2=ls(np.asarray(2.))
def logpt(x):
 x=np.asarray(x);assert np.all(x>0);m,n=np.frexp(x);m=m*2;n=n-1;z=ls(m)+n*LN2;er=5e-14*(1+np.abs(n));return lo(z-er),hi(z+er)
def log(a):return logpt(a[0])[0],logpt(a[1])[1]
def residual(T,d,thermal=False):
 tau=div(iv(e.TR),T);lt=log(tau);ar=iv(0.);ard=iv(0.);K=iv(1.);cv=iv(3.05956619)
 if thermal:
  for n,y in zip(e.IP,e.IT):
   w=mul(iv(y),tau);q=exp(neg(w));cv=add(cv,mul(iv(n),div(mul(sq(w),q),sq(sub(iv(1.),q)))))
 for n,j,l,y in zip(e.N,e.D,e.L,e.TEXP):
  j,l=int(j),int(l);dl=powi(d,l) if l else iv(0.);u=mul(mul(iv(n),powi(d,j)),exp(sub(mul(iv(y),lt),dl)))
  A=sub(iv(j),mul(iv(l),dl));B=mul(iv(-l*l),dl);ar=add(ar,u);ard=add(ard,mul(u,A));K=add(K,mul(u,add(add(A,sq(A)),B)))
  if thermal:cv=add(cv,mul(iv(y*(1-y)),u))
 for n,j,y,be,ep,et,ga in zip(e.GN,e.GD,e.GT,e.BE,e.EP,e.ET,e.GA):
  j,y=int(j),int(y);de=sub(d,iv(ep));te=sub(tau,iv(ga));u=mul(mul(mul(iv(n),powi(d,j)),powi(tau,y)),exp(neg(add(mul(iv(et),sq(de)),mul(iv(be),sq(te))))))
  A=sub(iv(j),mul(iv(2*et),mul(d,de)));B=mul(iv(-2*et),mul(d,sub(mul(iv(2.),d),iv(ep))));ar=add(ar,u);ard=add(ard,mul(u,A));K=add(K,mul(u,add(add(A,sq(A)),B)))
  if thermal:
   H=sub(iv(y),mul(iv(2*be),mul(tau,te)));J=mul(iv(-2*be),mul(tau,sub(mul(iv(2.),tau),iv(ga))));cv=add(cv,mul(u,sub(sub(H,sq(H)),J)))
 return ar,add(iv(1.),ard),K,cv

def main():
 rows=list(csv.DictReader(open(D/'r4_saturation_cover.csv')));arr=lambda k:np.array([float(r[k]) for r in rows]);T=(arr('T_left'),arr('T_right'))
 dv=div(exp((arr('Vlo'),arr('Vhi'))),iv(e.DR));dl=div(exp((arr('Llo'),arr('Lhi'))),iv(e.DR));av,zv,*_=residual(T,dv);al,*_=residual(T,dl);ps=mul(dv,zv)
 vb=hi(1.35*dv[1]);lb=lo(.90*dl[0]);assert np.all(vb<lb)
 minK=1e9;mincv=1e9;mingap=1e9;cnt=[0,0,0];fail=[];depthmax=0
 def test(i,l,u,kind):
  tt=(T[0][i],T[1][i]);dd=(l,u);ar,z,K,cv=residual(tt,dd,kind!=1)
  if kind==1:
   p=(ps[0][i],ps[1][i]);v=[]
   for d,a in [(dv,av),(dl,al)]:
    rr=(d[0][i],d[1][i]);aa=(a[0][i],a[1][i]);gap=add(sub(add(log(div(dd,rr)),ar),aa),mul(p,sub(div(iv(1.),dd),div(iv(1.),rr))));v.append(gap[0])
   return np.maximum(*v),np.zeros_like(l)
  return K[0],cv[0]
 for kind,(left,right) in enumerate([(np.zeros(len(rows)),vb),(vb,lb),(lb,np.full(len(rows),3.5))]):
  ii=np.arange(len(rows));ll=left;uu=right
  for depth in range(16):
   if not len(ii):break
   depthmax=max(depthmax,depth);ki=[];kl=[];ku=[]
   for a in range(0,len(ii),10000):
    i=ii[a:a+10000];l=ll[a:a+10000];u=uu[a:a+10000];v,w=test(i,l,u,kind);ok=(v>0)&((w>0) if kind!=1 else True);cnt[kind]+=int(ok.sum())
    if ok.any():
     if kind==1:mingap=min(mingap,float(v[ok].min()))
     else:minK=min(minK,float(v[ok].min()));mincv=min(mincv,float(w[ok].min()))
    bad=~ok;ki.append(i[bad]);kl.append(l[bad]);ku.append(u[bad])
   ii=np.concatenate(ki);ll=np.concatenate(kl);uu=np.concatenate(ku);print('region',kind,'depth',depth,'accepted',cnt[kind],'unresolved',len(ii),flush=True)
   if len(ii)==0:break
   if depth==15 or len(ii)>400000:
    fail.append(dict(region=kind,count=len(ii),sample=[float(T[0][ii[0]]),float(ll[0]),float(uu[0])]));break
   m=(ll+uu)/2;ii=np.r_[ii,ii];ll,uu=np.r_[ll,m],np.r_[m,uu]
 z=residual(T,iv(3.5))[1];pmax=mul(mul(mul(iv(e.DR),iv(3.5)),mul(iv(e.R),T)),z)[0].min()
 result=dict(temperature_cells=len(rows),density_region_counts=cnt,minimum_K=minK,minimum_cv_over_R=mincv,minimum_mid_gap=mingap,max_depth=depthmax,fail=fail,pressure_at_upper_density_lower_Pa=float(pmax),scope='0<rho<=3.5 DR; archived R4 branch enclosures')
 (D/'r5_phase.json').write_text(json.dumps(result,indent=2));print(result,flush=True)
if __name__=='__main__':main()

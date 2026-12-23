"""Joint h-T*s enclosures on inherited EOS cells; no new phase claim."""
import numpy as np
from r5_orc import *
# Exact Helmholtz combination, algebraically cancelling the dominant common term.
def helm(T,d):
 tau=div(iv(e.TR),T);lt=log(tau);ar=iv(0.);ard=iv(0.);art=iv(0.);Dt=iv(1.)
 for n,j,l,y in zip(e.N,e.D,e.L,e.TEXP):
  j,l=int(j),int(l);dl=powi(d,l) if l else iv(0.);u=mul(mul(iv(n),powi(d,j)),exp(sub(mul(iv(y),lt),dl)));A=sub(iv(j),mul(iv(l),dl));ar=add(ar,u);ard=add(ard,mul(u,A));art=add(art,mul(u,iv(y)));Dt=add(Dt,mul(mul(u,A),sub(iv(1.),iv(y))))
 for n,j,y,be,ep,et,ga in zip(e.GN,e.GD,e.GT,e.BE,e.EP,e.ET,e.GA):
  j,y=int(j),int(y);de=sub(d,iv(ep));te=sub(tau,iv(ga));u=mul(mul(mul(iv(n),powi(d,j)),powi(tau,y)),exp(neg(add(mul(iv(et),sq(de)),mul(iv(be),sq(te))))));A=sub(iv(j),mul(iv(2*et),mul(d,de)));H=sub(iv(y),mul(iv(2*be),mul(tau,te)));ar=add(ar,u);ard=add(ard,mul(u,A));art=add(art,mul(u,H));Dt=add(Dt,mul(mul(u,A),sub(iv(1.),H)))
 aa=add(add(log(d),sub(iv(11.60865546),iv(17.6081648486994))),add(mul(sub(iv(10.3134499204439),iv(5.29450411)),tau),mul(iv(3.05956619),lt)))
 at=add(mul(sub(iv(10.3134499204439),iv(5.29450411)),tau),iv(3.05956619))
 for n,y in zip(e.IP,e.IT):
  w=mul(iv(y),tau);q=exp(neg(w));a=sub(iv(1.),q);aa=add(aa,mul(iv(n),log(a)));at=add(at,mul(iv(n),div(mul(w,q),a)))
 return add(iv(1.),ard),add(at,art),add(aa,ar),Dt
def comb(T,a,z,B,F):
 return mul(div(iv(e.R),iv(e.M)),add(add(mul(T,z),mul(sub(T,a),B)),mul(a,F)))
def main():
 old=np.load(D/'r5_orc_cells.npz');T=(old['Tlo'],old['Thi']);t3=add(T,iv(3.));d3=(old['den3lo'],old['den3hi']);z,B,F,Dt=helm(t3,d3); _,_,K,cv=residual(t3,d3,True);tm=iv((t3[0]+t3[1])/2);dm=iv((d3[0]+d3[1])/2);zm,Bm,Fm,_=helm(tm,dm);dT=sub(t3,tm);dD=sub(d3,dm)
 T0,dl0,dv0=sat_cover();dv=covering(T,T0,dv0);p,_,_=state(T,dv)
 _,_,v=point_sat(s.TC);pc=v[0];p4=add(pc,iv(10000.));dp=sub(add(p,iv(10000.)),pc)
 # use superheated supporting enthalpy tangents only; retain older bound too.
 work=np.full_like(T[0],np.inf)
 tr=np.arange(305.,346.,.25);vv=covering((tr,tr),T0,dv0)[0];dd=density_bracket(iv(tr),p4,np.full_like(tr,.0001),vv,28);za,Ba,Fa,_=helm(iv(tr),dd);ca=comb(iv(tr),iv(tr),za,Ba,Fa)[0]
 for j,a in enumerate(tr):
  aa=iv(a);Rs=div(iv(e.R),iv(e.M));fT=mul(Rs,add(mul(sub(iv(1.),div(aa,t3)),cv),Dt));fD=mul(div(Rs,d3),sub(mul(t3,K),mul(sub(t3,aa),Dt)));mv=add(add(comb(tm,aa,zm,Bm,Fm),mul(fT,dT)),mul(fD,dD))[1];c=np.minimum(comb(t3,aa,z,B,F)[1],mv);work=np.minimum(work,sub(iv(c),iv(ca[j]))[1])
 # add lower pump work bound already used by R5
 wpmin=div((np.maximum(0,dp[0]),np.maximum(0,dp[1])),mul(mul(mul(iv(e.DR),iv(3.5)),iv(e.M)),iv(s.ETA_P)))[0]
 g=np.maximum(0,sub(mul(mul(add(iv(s.ETA_G),iv(s.FAN)),iv(s.ETA_T)),iv(work)),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),iv(wpmin)))[1]);g=np.minimum(old['g'],g)
 out={k:old[k] for k in old.files};out['g']=g;np.savez(D/'r6_orc_cells.npz',**out)
 print('cells',len(g),'improved',np.sum(g<old['g']),'gain max reduction',np.max(old['g']-g),'at 326.15',g[np.searchsorted(T[1],326.15)],flush=True)
 # group using ratio directly: same temperature may govern numerator and denominator; never combine separate extrema unnecessarily
 G=[];i=0
 rq=div(iv(g),iv(old['qlo']))[1];rd=div(iv(g),iv(old['dlo']))[1]
 while i<len(g):
  j=i+1
  while j<len(g) and T[1][j]-T[0][i]<=.251:j+=1
  G.append([T[0][i],T[1][j-1],rq[i:j].max(),rd[i:j].max()]);i=j
 np.save(D/'r6_orc_ratios.npy',np.array(G))
if __name__=='__main__':main()

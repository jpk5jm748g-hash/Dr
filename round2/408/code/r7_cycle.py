"""Parametric saturation-centre contraction, thermodynamic derivatives and
mean-value enclosures for the R6 archived continuous cycle class."""
from r5_orc import *
from r6_cycle import helm,comb
from continuous import isum

def pack(a):return np.asarray(a[0]),np.asarray(a[1])
def zstate(T,d):
 ar,Z,K,cv=residual(T,d,True);z,B,F,Dt=helm(T,d);return Z,K,cv,Dt

def center_sat(T,dL,dV):
 # Krawczyk map in log density; centers are proposals from archived R4.
 X=np.stack([dL,dV]);X=iv(X);r=2e-7
 box=(lo(X[0]-r),hi(X[1]+r));DD=exp(box);D0=exp(X)
 def F(T,D):
  ar,z,K,cv=residual(T,D,True);p=mul(mul(mul(iv(e.DR),D),mul(iv(e.R),T)),z);mu=add(add(log(D),ar),z)
  ff=(sub((p[0][0],p[1][0]),(p[0][1],p[1][1])),sub((mu[0][0],mu[1][0]),(mu[0][1],mu[1][1])))
  ff=(div(ff[0],iv(1e6)),ff[1]);Jp=div(mul(mul(mul(iv(e.DR),D),mul(iv(e.R),T)),K),iv(1e6));return ff,[[ (Jp[0][0],Jp[1][0]),neg((Jp[0][1],Jp[1][1])) ],[ (K[0][0],K[1][0]),neg((K[0][1],K[1][1])) ]]
 f,j0=F(T,D0);_,j=F(T,DD)
 m=np.array([[(v[0]+v[1])/2 for v in row] for row in j0]).transpose(2,0,1);C=np.linalg.inv(m).transpose(1,2,0);rat=[];contr=[]
 for i in range(2):
  cf=add(mul(iv(C[i,0]),f[0]),mul(iv(C[i,1]),f[1]));E=[sub(iv(float(i==k)),add(mul(iv(C[i,0]),j[0][k]),mul(iv(C[i,1]),j[1][k]))) for k in range(2)];norm=add(iv(np.maximum(abs(E[0][0]),abs(E[0][1]))),iv(np.maximum(abs(E[1][0]),abs(E[1][1]))))[1];err=add(div(iv(np.maximum(abs(cf[0]),abs(cf[1]))),iv(r)),iv(norm))[1];rat.append(err);contr.append(norm)
 assert np.max(rat)<1 and np.max(contr)<1,(np.max(rat),np.max(contr));return DD,float(np.max(rat)),float(np.max(contr))

def derivative(T,d,dp):
 Z,K,cv,Dt=zstate(T,d);assert np.min(K[0])>0 and np.min(cv[0])>0
 Rs=div(iv(e.R),iv(e.M));v=div(iv(1.),mul(mul(iv(e.DR),iv(e.M)),d));dd=div(sub(div(dp,mul(iv(e.DR),iv(e.R))),mul(d,Dt)),mul(T,K))
 dh=mul(Rs,add(add(cv,Dt),div(mul(mul(T,sub(K,Dt)),dd),d)))
 return dh,v

def main():
 old=np.load(D/'r6_orc_cells.npz');T=(old['Tlo'],old['Thi']);rows=list(csv.DictReader(open(D/'r4_saturation_cover.csv')));a=lambda k:np.array([float(r[k]) for r in rows]);sel=(a('T_right')>=303.15)&(a('T_left')<=340.179);assert sel.sum()==len(T[0]);tm=(a('T_left')[sel]+a('T_right')[sel])/2
 # The center is the archived cell center, including the two clipped boundary cells.
 TT=(np.minimum(T[0],tm),np.maximum(T[1],tm));tt=iv(tm);dt=sub(T,tt)
 DD,rat,ctr=center_sat(tt,sub(iv(a('xL')[sel]),log(iv(e.DR)))[0],sub(iv(a('xV')[sel]),log(iv(e.DR)))[0]);dlm=(DD[0][0],DD[1][0]);dvm=(DD[0][1],DD[1][1]);pm,hlm,_=state(tt,dlm);pvm,hvm,_=state(tt,dvm);pm=(np.maximum(pm[0],pvm[0]),np.minimum(pm[1],pvm[1]));assert np.all(pm[0]<=pm[1]);T0,dl0,dv0=sat_cover();dl=covering(TT,T0,dl0);dv=covering(TT,T0,dv0);_,hl,_=state(TT,dl);p,hv,_=state(TT,dv)
 assert np.all(dlm[0]>dl[0]) and np.all(dlm[1]<dl[1]) and np.all(dvm[0]>dv[0]) and np.all(dvm[1]<dv[1]);vL=div(iv(1.),mul(mul(iv(e.DR),iv(e.M)),dl));vV=div(iv(1.),mul(mul(iv(e.DR),iv(e.M)),dv));dp=div(sub(hv,hl),mul(TT,sub(vV,vL)));assert np.min(dp[0])>0
 t3=add(TT,iv(3.));t3m=add(tt,iv(3.));d3=density_bracket(t3,p,np.full_like(tm,.0001),covering(t3,T0,dv0)[0]);d3m=density_bracket(t3m,pm,np.full_like(tm,.0001),covering(t3m,T0,dv0)[0],31);_,h3m,s3m=state(t3m,d3m);zm,Bm,Fm,_=helm(t3m,d3m);dh3,v3=derivative(t3,d3,dp);dhl,_=derivative(TT,dl,dp)
 _,_,v=point_sat(s.TC);pc=v[0];p4=add(pc,iv(10000.));t1=iv(s.TC-3);d1=density_bracket(t1,pc,np.asarray(2.40),np.asarray(2.8));_,h1,s1=state(t1,d1);v1=div(iv(1.),mul(mul(iv(e.DR),iv(e.M)),d1));p=add(pm,mul(dp,dt));dpp=sub(add(p,iv(10000.)),pc)
 # g upper: fixed exhaust-pressure supporting tangent, with a centered
 # derivative of h3-a*s3 along the continuous saturation curve.
 tr=np.arange(305.,346.,.25);vv=covering((tr,tr),T0,dv0)[0];dd=density_bracket(iv(tr),p4,np.full_like(tr,.0001),vv,28);za,Ba,Fa,_=helm(iv(tr),dd);ca=comb(iv(tr),iv(tr),za,Ba,Fa)[0];work=np.full_like(tm,np.inf)
 for j,t in enumerate(tr):
  aa=iv(t);slope=add(mul(sub(iv(1.),div(aa,t3)),dh3),mul(mul(div(aa,t3),v3),dp));u=add(comb(t3m,aa,zm,Bm,Fm),mul(slope,dt))[1];work=np.minimum(work,sub(iv(u),iv(ca[j]))[1])
 density_ceiling=2.45; ptest=state(T0,iv(density_ceiling))[0][0].min();pmax=add(state(T0,dv0)[0],iv(10000.))[1].max();assert ptest>pmax and np.max(dl0[1])<density_ceiling;wpmin=div((np.maximum(0,dpp[0]),np.maximum(0,dpp[1])),mul(mul(mul(iv(e.DR),iv(density_ceiling)),iv(e.M)),iv(s.ETA_P)))[0];wpmax=div(mul(v1,dpp),iv(s.ETA_P))[1]
 g=np.maximum(0,sub(mul(mul(add(iv(s.ETA_G),iv(s.FAN)),iv(s.ETA_T)),iv(work)),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),iv(wpmin)))[1]);g=np.minimum(old['g'],g)
 qlo=np.maximum(old['qlo'],sub(sub(add(h3m,mul(dh3,dt)),h1),iv(wpmax))[0]);dlo=np.maximum(old['dlo'],add(sub(h3m,hlm),mul(sub(dh3,dhl),dt))[0]);assert qlo.min()>0 and dlo.min()>0
 # Necessary pinch at the superheater inlet: smaller enthalpy requirement
 # at Te with vapor, dominated by bubble pinch; exact hot endpoint imposes H+C(x-Te-3-Delta)>=0.
 # Retain cellwise correlation in ratios, and form groups no wider than 0.09 K.
 rq=div(iv(g),iv(qlo))[1];rd=div(iv(g),iv(dlo))[1];groups=[];i=0
 while i<len(g):
  j=i+1
  while j<len(g) and T[1][j]-T[0][i]<=.091:j+=1
  groups.append([T[0][i],T[1][j-1],rq[i:j].max(),rd[i:j].max()]);i=j
 np.save(D/'r7_orc_ratios.npy',np.array(groups));np.savez(D/'r7_orc_cells.npz',Tlo=T[0],Thi=T[1],g=g,qlo=qlo,dlo=dlo,dp_lo=dp[0],dp_hi=dp[1]);res=dict(pump_density_ceiling_reduced=density_ceiling,pump_pressure_ceiling_Pa=float(pmax),pressure_at_density_ceiling_lower_Pa=float(ptest),cells=len(g),groups=len(groups),point_inclusion_ratio=rat,point_contraction=ctr,improved_gain=int(np.sum(g<old['g'])),gain_reduction_max=float(np.max(old['g']-g)),minimum_dp_dT=float(dp[0].min()),improved_heat=int(np.sum(qlo>old['qlo'])),improved_bubble=int(np.sum(dlo>old['dlo'])));(D/'r7_cycle.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
if __name__=='__main__':main()

"""Largest ratio R_j/r of Theorem F.40 over free positions: quasi-random layouts of three devices in a disc, then local ascent.
usage: site_radius shard shards minutes N"""
import sys,time,numpy as np,capytaine as cpt,layout as L
from scipy.stats import qmc
R,sh,ns,mins,N=float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]);T0=time.time();ph=[1.]*7
def ratios(pos,r0=None):
    """R_j per period: mechanical impedance at generator j with the other generators locked"""
    n=len(pos);bd,nb=L.body(pos,N);S=cpt.BEMSolver();nm=['b%d'%i for i in range(nb)];out=[]
    for T in L.Ts:
        w=2*np.pi/T;A=np.zeros((nb,nb));B=A.copy()
        for i in range(nb):
            r=S.solve(cpt.RadiationProblem(body=bd,radiating_dof=nm[i],omega=w,water_depth=L.h,rho=L.rho,g=L.g),keep_details=False)
            A[:,i]=[r.added_masses[m] for m in nm];B[:,i]=[r.radiation_dampings[m] for m in nm]
        Z=(B+B.T)/2-1j*w*((A+A.T)/2+np.diag(np.tile(L.M,n)))+1j*np.diag(np.tile(L.K,n))/w
        C=np.kron(np.eye(n),[[1.],[-1.]]);out.append(np.diag(np.linalg.inv(C.T@np.linalg.inv(Z)@C)).real)
    out=np.array(out);return out if r0 is None else out/r0
iso=ratios([(0.,0.)]);print('ISO',iso.ravel().round(2).tolist(),flush=True)
def ok(p): return max(np.hypot(*q) for q in p)<=R+1e-9 and min(np.hypot(*(p[a]-p[b])) for a,b in((0,1),(0,2),(1,2)))>=25.99
rng=qmc.Sobol(5,seed=7+sh);best=[];n=0;worst=9
while time.time()-T0<60*mins*.6:
    for u in rng.random(64):
        p=np.array([[R*u[0]**.5,0.]]+[[R*u[1+2*i]**.5*np.cos(2*np.pi*u[2+2*i]),R*u[1+2*i]**.5*np.sin(2*np.pi*u[2+2*i])] for i in range(2)])
        if n%3==0: p[0]*=R/max(np.hypot(*p[0]),1e-9)
        if not ok(p): continue
        q=ratios([tuple(x) for x in p],iso);n+=1;best.append((q.max(),p));worst=min(worst,q.min())
        if time.time()-T0>60*mins*.6: break
best.sort(key=lambda t:-t[0]);print('GLOBAL R %g layouts %d max %.4f min %.4f quantiles'%(R,n,best[0][0],worst),np.quantile([b[0] for b in best],[.5,.9,.99]).round(4).tolist(),np.round(best[0][1],2).tolist(),flush=True)
g=np.random.default_rng(sh);b=best[sh%min(3,len(best))];s=3.;m=0
while time.time()-T0<60*mins:
    p=b[1]+s*g.normal(size=(3,2))
    h=np.hypot(*p.T);p=p*np.minimum(1,R/np.maximum(h,1e-9))[:,None]
    if not ok(p): continue
    q=ratios([tuple(x) for x in p],iso).max();m+=1
    if q>b[0]: b=(q,p)
    else: s=max(.15,s*.93)
f=ratios([tuple(x) for x in b[1]],iso);print('LOCAL R %g evals %d max %.4f'%(R,m,b[0]),np.round(b[1],2).tolist(),'by period',f.max(1).round(4).tolist())

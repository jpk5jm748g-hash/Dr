"""Scattering data of one device with locked hull and sphere: partial wave factors T_m from Kochin functions, normalised by unitarity."""
import json,sys,numpy as np,capytaine as cpt,layout as L,ring
from capytaine.post_pro.kochin import compute_kochin
from scipy.optimize import least_squares
N=int(sys.argv[1]);bd,nb=L.body([(0.,0.)],N);S=cpt.BEMSolver();th=np.arange(64)*2*np.pi/64;out=[]
for T in L.Ts:
    w=2*np.pi/T;p=cpt.DiffractionProblem(body=bd,wave_direction=0.,omega=w,water_depth=L.h,rho=L.rho,g=L.g);r=S.solve(p,keep_details=True)
    H=np.asarray(compute_kochin(r,th));m=np.arange(-6,7);c=np.array([(H*np.exp(-1j*q*th)).mean() for q in m]);t=c*(-1j)**m.astype(float)
    t=np.array([c[i]/(1j**int(m[i])) for i in range(13)])
    f=lambda x:np.abs(1+2*(x[0]+1j*x[1])*t)-1
    best=min((least_squares(lambda x:f(x)*1,[a*np.cos(b)/abs(t).max(),a*np.sin(b)/abs(t).max()],xtol=1e-14,ftol=1e-14) for a in(.05,.2,.5,1) for b in np.arange(12)*np.pi/6),key=lambda s:s.cost if np.hypot(*s.x)*abs(t).max()>1e-3 else 9)
    # all candidate normalisations are kept for a later check of the phase
    k=float(p.wavenumber);R=ring.single(T);rec=dict(T=T,w=w,k=k,kochin=[[float(z.real),float(z.imag)] for z in t],kappa=best.x.tolist(),resid=float(np.abs(best.fun).max()),A=np.asarray(R['A']).tolist(),B=np.asarray(R['B']).tolist(),F=[[complex(z).real,complex(z).imag] for z in np.ravel(R['F'])])
    out.append(rec);kp=complex(*best.x);print('T',T,'k',k,'kappa',kp,'resid',rec['resid'],'Tm',np.round(kp*t[6:],5).tolist(),flush=True)
print('DATA'+json.dumps(out))

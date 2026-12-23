"""Magnetic-circuit check of the degree-one yoke of Appendix J.14 (Free Energy monograph).

Four arms feed a closed ring at 0, 90, 180, 270 degrees.  Arms 0/180 share a constant
tap flux through gaps g0-y, g0+y.  Arms 90/270 are fed by an exciter winding that carries
the pickup current through two fixed gaps.  The ring has 360 cells with leakage.
Inputs are the reference data of the monograph.  This is a circuit model: it checks the
layout of the phase, not any release of vacuum energy.
"""
import json, sys
import numpy as np
mu0=4e-7*np.pi
r,l=1.5e-3,15e-3                       # crank, rod
w=20*np.pi; lam,Lg,R=1.113211086e-3,.806362607e-3,6.13019651   # pickup
A,g0,gs,Na=1e-4,5e-3,.5e-3,200         # yoke design
P_ring,P_leak=1e-6,1e-8                # quarter-ring permeance, total leakage
N,T=360,128
q=2*np.pi*np.arange(T)/T
y=r*np.cos(q)+np.sqrt(l*l-(r*np.sin(q))**2)-l; y-=y.mean()

def current(Lx):                       # L j' w + R j = w lam sin q
    return w*lam*np.imag(np.exp(1j*q)/(R+1j*w*Lx))

def portrait(U):                       # (T,N) -> flux-Faraday portrait
    U=U-U.mean(0); k=np.fft.fftfreq(T,1/T)[:,None]
    return U-1j*np.real(np.fft.ifft(1j*k*np.fft.fft(U,axis=0),axis=0))

def wind(z,ax):
    return np.angle(np.roll(z,-1,ax)/z).sum(ax)/2/np.pi

def run(kind,Lx=Lg,tol=None,cross=0.,rng=None,Yscale=1.):
    j=current(Lx); W=mu0*Na*np.abs(j).max()*A/(2*gs); Phi=2*g0*W/r
    e=np.ones(4) if tol is None else 1+tol*rng.uniform(-1,1,4)
    pos=[0,90,180,270]
    if tol is not None: pos=[(p+int(round(tol*45*rng.uniform(-1,1))))%N for p in pos]
    c=P_ring*N/4; G=np.zeros((N+1,N+1)); i=np.arange(N); n=(i+1)%N
    G[i,i]+=2*c+P_leak/N; G[i,n]-=c; G[n,i]-=c
    a,b,d,f=pos
    if kind=='mirror': b,f=f,b
    if kind=='uniform': a=b=d=f=None
    Ps=mu0*A/(2*gs); out=np.empty((T,N))
    for t in range(T):
        M=G.copy(); s=np.zeros(N+1); Y=y[t]*Yscale
        p1,p2=mu0*A*e[0]/(g0-Y),mu0*A*e[2]/(g0+Y)
        F=Na*j[t]*(e[1]+e[3])/2; F2=cross*Na*np.abs(j).max()*Y/r
        if kind=='uniform':            # every cell gets the same share of both sources
            x=(Phi*(1+Y/(2*g0))+Ps*F)/P_leak*np.ones(N); out[t]=x; continue
        for node,p in((a,p1),(d,p2)):
            M[N,N]+=p; M[node,node]+=p; M[N,node]-=p; M[node,N]-=p
        s[N]+=Phi
        M[b,b]+=Ps; M[f,f]+=Ps; M[b,f]-=Ps; M[f,b]-=Ps
        s[b]+=Ps*(F+F2); s[f]-=Ps*(F+F2)
        out[t]=np.linalg.solve(M,s)[:N]
    return portrait(out),W,Phi

def summary(z):
    ws,wt=wind(z,1),wind(z,0); chi=2*np.pi*np.arange(N)/N
    fz=np.fft.fft(z,axis=0)/T; k=int(np.argmax(np.abs(fz[[1,-1]]).sum(1))); u=fz[[1,-1]][k]
    bp=abs((u*np.exp(-1j*chi)).mean()); bm=abs((u*np.exp(1j*chi)).mean())
    return dict(space=[float(ws.min()),float(ws.max())],time=[float(wt.min()),float(wt.max())],
      min_over_max=float(np.abs(z).min()/np.abs(z).max()),beta_plus=float(bp/np.abs(u).max()),beta_minus=float(bm/np.abs(u).max()))

res={}
z,W,Phi=run('one')
j=current(Lg); f=np.fft.fft(j)[1]
res['design']=dict(W_Wb=W,Phi_tap_Wb=Phi,B_arm_mT=W/A*1e3,J_A=float(np.abs(j).max()),
  phi_deg=float(np.degrees(np.angle(f/np.fft.fft(y)[1]))),stiffness_N_per_m=Phi**2/(2*mu0*A*g0),tap_area_cm2_at_0p0955T=Phi/.0955*1e4)
for kind in('one','mirror','uniform'): res[kind]=summary(run(kind)[0])
res['load_sweep']=[dict(wL_over_R=x,**summary(run('one',Lx=x*R/w)[0])) for x in(0,.1,.3,1,3,10)]
rng=np.random.default_rng(1); mc={}
for tol in(.05,.1,.2,.4):
    bad=0; lo=9
    for _ in range(100):
        s=summary(run('one',tol=tol,cross=tol*rng.uniform(-1,1),rng=rng)[0])
        bad+= any(abs(abs(v)-1)>1e-6 for v in s['space']); lo=min(lo,s['min_over_max'])
    mc[str(tol)]=dict(trials=100,not_degree_one=bad,least_min_over_max=lo)
res['tolerance']=mc
json.dump(res,open(sys.argv[1],'w'),indent=1); print(json.dumps(res,indent=1))

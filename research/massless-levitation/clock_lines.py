"""Clock exchange of a matched branch pair with one winding flux of several lines: solution without averaging against the bound of Theorem 35.117.
K internal levels, coupling X_k, line frequencies w_k; the transfer time pi/2g contains no mass.  usage: clock_lines.py"""
import json,numpy as np
rng=np.random.default_rng(5)
def run(K,g,w,r,phase,steps):
    """r_k=|X_k|; flux sum_j Phi_j cos(w_j t-phase_j) with X_j Phi_j=2g; amplitudes (a,b) of every internal level in the frame of the free energies"""
    T=np.pi/2/g;y=np.zeros((K,2),complex);y[:,0]=1;dt=T/steps;Ph=2*g/r
    def f(t,y):
        F=(Ph*np.cos(w*t-phase)).sum();c=r*F*np.exp(1j*w*t);return np.stack([-1j*np.conj(c)*y[:,1],-1j*c*y[:,0]],1)
    t=0.
    for _ in range(steps):
        k1=f(t,y);k2=f(t+dt/2,y+dt/2*k1);k3=f(t+dt/2,y+dt/2*k2);k4=f(t+dt,y+dt*k3);y=y+dt/6*(k1+2*k2+2*k3+k4);t+=dt
    tgt=-1j*np.exp(1j*phase);e=np.sqrt(np.abs(y[:,0])**2+np.abs(y[:,1]-tgt)**2);return float(e.max()),float(abs((np.conj(tgt)*y[:,1]).mean())**2),y
def bound(K,g,w,r):
    B=0
    for k in range(K):
        S=sum(r[k]/r[j]*g/abs(w[k]-w[j]) for j in range(K) if j!=k)+sum(r[k]/r[j]*g/(w[k]+w[j]) for j in range(K));rho=sum(2*r[k]/r[j] for j in range(K));B=max(B,S*(2+np.pi/2*(1+rho)))
    return float(B)
w=2*np.pi*np.array([1.00,1.06,1.13,1.21]);r=np.array([1.,.8,1.15,.93]);ph=rng.uniform(0,2*np.pi,4)       # unit: 1/(first line frequency)
for q in(300,1000,3000,10000,30000):
    g=2*np.pi/q
    for st in(1,2):
        e,F_,y=run(4,g,w,r,ph,int(q/4*160*st));print('LINES',json.dumps(dict(ratio=q,g=g,error=e,bound=bound(4,g,w,r),fidelity=F_,steps_per_period=160*st)),flush=True)

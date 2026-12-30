"""Tests of Q.18-Q.23 (book: From the atom to the city)."""
import numpy as np, math
r=np.random.default_rng(7);bad=0
def rep(n,ok,i):
    global bad; bad+=not ok; print('PASS' if ok else 'FAIL',n,i,flush=True)
# Q.18: integrate hardening law, solve jump rates for the force, compare with (Q.7)
w=0
for _ in range(2000):
    kT,eps,rr,lam,k0,E0,n=np.exp(r.uniform(-1,1,7));th=r.uniform(0,5)
    N=2000;h=th/N;E=E0
    for _ in range(0): pass
    f=lambda E:rr*math.exp(-(E-E0)/eps)
    for _k in range(200):
        h=th/200;a=f(E);b=f(E+h*a/2);c=f(E+h*b/2);d=f(E+h*c);E+=h*(a+2*b+2*c+d)/6
    F=r.uniform(.01,5);s=lam*k0*math.exp(-E/kT)*(math.exp(F*lam/2/kT)-math.exp(-F*lam/2/kT))
    C=math.exp(E0/kT)/(2*lam*k0)*(1+th*rr/eps)**(eps/kT);w=max(w,abs(2*n*kT/lam*math.asinh(C*s)/(n*F)-1))
    kp,km=k0*math.exp(-E/kT+F*lam/2/kT),k0*math.exp(-E/kT-F*lam/2/kT);w=max(w,abs(n*kT*(kp-km)*math.log(kp/km)/(n*F*s)-1))
rep('Q.18 Q.19',w<1e-5,w)
# Q.20
w=9
for _ in range(20000):
    k=int(r.integers(2,6));E=r.normal(0,2,k);d=r.uniform(0,1);E2=E+r.uniform(-d,d,k);occ=r.random(k)<.6
    if occ.all() or not occ.any(): continue
    p=np.exp(-E);p/=p.sum();q=np.exp(-E2);q/=q.sum();a,b=p[occ].sum(),q[occ].sum();w=min(w,b/a-1/(a+(1-a)*math.exp(2*d)))
rep('Q.20',w>-1e-12,w)
# Q.21: double-well Langevin in 2 coordinates with forcing, kT=1; empirical sup against bound
npath=200000;dt=.002;T=3.;c=.3;kT=.2;q=np.zeros((npath,2))+[1.,0];v=np.zeros((npath,2));V=lambda q:.25*(q[:,0]**2-1)**2+.5*q[:,1]**2+.3*q[:,0]*q[:,1]
E0=V(q)[0];sup=np.full(npath,-9.);th=.5;A=0
for k in range(int(T/dt)):
    t=k*dt;F=np.array([.4*math.sin(3*t),.3*math.cos(2*t)]);A+=(F@F)/c*dt/(4*(1-th))
    g=np.c_[(q[:,0]**2-1)*q[:,0]+.3*q[:,1],q[:,1]+.3*q[:,0]]
    v+=dt*(-g-c*v+F)+math.sqrt(2*kT*c*dt)*r.standard_normal((npath,2));q+=dt*v;sup=np.maximum(sup,.5*(v**2).sum(1)+V(q))
m=-9
for x in (.5,1,1.5,2,3,4):
    e=(sup>=E0+A+x).mean();b=min(1,math.exp(-th*x/kT+th*T*2*c));m=max(m,e-b);print('  x',x,'empirical',e,'bound',b)
rep('Q.21',m<=.002,m)
# Q.22 (i): random layered profile, random pulse, spectral response
w=0
for _ in range(300):
    n=int(r.integers(1,8));Z=np.sort(np.exp(r.normal(0,1,n+1)));tau=r.uniform(.01,.3,n);N=4096;d=.01;om=2*np.pi*np.fft.rfftfreq(N,d)
    a=np.zeros(N);a[:400]=r.standard_normal(400);v=np.ones(len(om),complex);s=np.zeros(len(om),complex)
    for j in range(n): co,si=np.cos(om*tau[j]),np.sin(om*tau[j]);v,s=v*co+1j*s/Z[j]*si,s*co+1j*v*Z[j]*si
    H=1/(v+s/Z[-1]);w=max(w,(np.abs(np.fft.irfft(np.fft.rfft(a)*H,N))**2).sum()/(a**2).sum()/(Z[-1]/Z[0])**2)
rep('Q.22i',w<=1+1e-9,w)
# Q.23
w=0
for _ in range(300):
    n=6;L=r.standard_normal((n,n));M=L@L.T+n*np.eye(n);Mi=np.linalg.inv(np.linalg.cholesky(M));P,_x=np.linalg.qr(r.standard_normal((n,n)));Phi=Mi.T@P # M-orthonormal
    lam=r.uniform(1,5,n);MP=M@Phi;K=MP@np.diag(lam)@MP.T;S=np.zeros((n,n));G=r.standard_normal((n-1,n-1));S[1:,1:]=G@G.T;C=MP@S@MP.T;B=MP[:,1:]@r.standard_normal((n-1,2))
    q=r.standard_normal(n);vv=r.standard_normal(n);f=r.standard_normal(2);acc=np.linalg.solve(M,-K@q-C@vv+B@f);y=Phi[:,0]
    w=max(w,abs(y@M@acc+lam[0]*(y@M@q)))
rep('Q.23',w<1e-8,w)
# Q.24: damped layers
w=0
for _ in range(20000):
    n=int(r.integers(1,7));Z=np.exp(r.normal(0,.8,n+1))
    if _%2: Z=np.sort(Z)
    h=r.uniform(.01,3,n);de=r.uniform(0,1.2,n)*(r.random()<.9);v,s=1+0j,0j;kap=0;Q=1.
    for j in range(n):
        zc=Z[j]*np.exp(1j*de[j]/2);k=h[j]*np.exp(-1j*de[j]/2) # rho=Z, |G|=Z, c=1, omega=1
        v,s=v*np.cos(k)+1j*s/zc*np.sin(k),s*np.cos(k)+1j*v*zc*np.sin(k);kap+=h[j]*(1-math.cos(de[j]));Q*=max(Z[j+1]/Z[j],Z[j]/Z[j+1])
    a=abs(v+s/Z[-1])/2;b=abs(v-s/Z[-1])/2;assert b<=a*(1+1e-9)
    w=max(w,1/(2*a)**2/(Z[-1]/Z[0]*Q*math.exp(kap)))
rep('Q.24',w<=1+1e-9,w)
print('failed',bad);raise SystemExit(bad>0)

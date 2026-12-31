# Checks for the theorems "vacuum film from one response film" and "number of gates of the direct film" (Section 104).
import numpy as np, sys, math, json
part=sys.argv[1]; rng=np.random.default_rng(20261231)
if part=='gates':   # error probability of the two readings; variance 1 against 1+r (homodyne), vacuum against 1-eps (counting)
    for r in (.4,.2,.1,.05,.025):
        eps=1-1/math.sqrt(1+r/2)
        def err_h(N,M=20000):   # sum of squares is chi^2; best threshold
            a=rng.chisquare(N,M); b=(1+r)*rng.chisquare(N,M); t=np.quantile(np.r_[a,b],np.linspace(.01,.99,197)); return min((a>x).mean()+(b<=x).mean() for x in t)
        def solve(f,lo,hi):
            while hi/lo>1.02:
                m=math.sqrt(lo*hi); lo,hi=(lo,m) if f(m)<.1 else (m,hi)
            return hi
        Nh=solve(lambda N:err_h(max(1,int(N))),1,1e7); Nc=math.log(10)/-math.log1p(-eps)
        mc=(rng.random((4000,int(math.ceil(Nc))))<eps).any(1).mean() if Nc<4000 else float('nan')
        print('VAC GATES r %.3f eps %.5f homodyne %.0f (lower bound %.0f) counting %.1f (lower bound %.1f) detected by counting %.3f'%(r,eps,Nh,4/r**2*math.log(1/.2),Nc,2*math.log(1/(2*math.sqrt(.05)))/-math.log1p(-eps),mc),flush=True)
if part=='fock':    # eps of the signal mode from the density matrix, independent of the formula
    from math import lgamma
    for r in (.4,.1,.02):
        n=60; x,w=np.polynomial.hermite.hermgauss(80); p=np.zeros(n)
        for xi,wi in zip(x,w):   # random displacement along one quadrature with variance r/4 (vacuum variance 1/4)
            a2=(math.sqrt(2*r/4)*xi)**2; p+=wi/math.sqrt(math.pi)*np.array([math.exp(-a2+(k*math.log(a2) if a2>0 else (0 if k==0 else -1e9))-lgamma(k+1)) for k in range(n)])
        print('VAC FOCK r %.2f 1-p0 %.8f formula %.8f mean number %.8f r/4 %.8f'%(r,1-p[0],1-1/math.sqrt(1+r/2),p@np.arange(n),r/4))
if part=='floor':   # body coupled to a bath of oscillators: smallest S^s/(hbar chi'') and loss of positivity if noise is removed
    M=400; W=np.linspace(.01,4,M); dW=W[1]-W[0]; J=W*np.exp(-W); g=np.sqrt(2*W*J*dW/math.pi); eta=.01
    K=np.zeros((M+1,M+1)); K[0,0]=1+eta*np.sum(g**2/W**2); K[1:,1:]=np.diag(W**2); K[0,1:]=K[1:,0]=-math.sqrt(eta)*g
    e,U=np.linalg.eigh(K); O=np.sqrt(e)
    for t in (5.,20.,60.,150.):
        C=(U*np.cos(O*t))@U.T; S=(U*(np.sin(O*t)/O))@U.T; D=-(U*(np.sin(O*t)*O))@U.T
        X=np.array([[C[0,0],S[0,0]],[D[0,0],C[0,0]]]); V0q=np.r_[0,1/(2*W)]; V0p=np.r_[0,W/2]
        A=np.vstack([np.r_[C[0]],np.r_[D[0]]]); B=np.vstack([np.r_[S[0]],np.r_[C[0]]]); Y=(A*V0q)@A.T+(B*V0p)@B.T
        om=np.array([[0,1],[-1,0]]); Z=om-X@om@X.T
        lo=np.linalg.eigvalsh(Y+.5j*Z)[0]; l2=np.linalg.eigvalsh(.9*Y+.5j*Z)[0]
        v=np.linalg.eigvals(X@(np.eye(2)/2)@X.T@(1j*om)); print('VAC FLOOR t %g damping %.4f smallest eigenvalue with the vacuum noise %.3e, with 0.9 of it %.3e; uncertainty product without noise %.4f of the smallest allowed one'%(t,1-np.linalg.det(X),lo,l2,2*abs(v).max()),flush=True)
if part=='film':    # film of the vacuum of gravity at 100 Hz from one response record
    c=1.; f0=1.; om=np.linspace(.2,1.8,161); do=om[1]-om[0]; g=np.exp(-((om-1)/.25)**2)   # units: omega_0, c/omega_0
    mu,wm=np.polynomial.legendre.leggauss(80); ph=(np.arange(160)+.5)*2*np.pi/160; MU,PH=np.meshgrid(mu,ph,indexing='ij'); w=np.repeat(wm[:,None],160,1)/320
    n=np.stack([np.sqrt(1-MU**2)*np.cos(PH),np.sqrt(1-MU**2)*np.sin(PH),MU]); e=np.diag([.5,-.5,0.])     # interferometer (hxx-hyy)/2
    en=np.einsum('ij,jab->iab',e,n); nen=(n*en).sum(0); Pe=(e**2).sum()-2*(en**2).sum(0)+.5*nen**2      # e:P(n):e
    print('VAC FILM mean of e:P:e %.6f, 2/5 of 1/2 = %.6f'%((w*Pe).sum(),.2))
    def kern(r,o): return (w*Pe*np.cos(o*(n[0]*r[0]+n[1]*r[1]+n[2]*r[2]))).sum()
    s=np.linspace(-12,12,97); tau=np.linspace(-12,12,97)
    Kz=np.array([[kern((0,0,z),o) for o in om] for z in s]); Kz/=.2
    weight=g*om; C=lambda a,K: np.einsum('zo,ot->zt',K*(weight*a)*do,np.cos(np.outer(om,tau))); C0=(weight*do).sum()
    ex=C(np.ones_like(om),Kz)/C0
    m=16; edge=np.linspace(om[0],om[-1]+1e-9,m+1); ib=np.digitize(om,edge)-1; amp=np.sqrt(np.array([weight[ib==j].sum() for j in range(m)])); sn=80*amp/np.sqrt((amp**2).sum())
    worst=[]
    for k in range(200):
        d=rng.normal(size=m)/sn; a=1+d[ib]; er=np.abs(C(a,Kz)/C0-ex).max(); bd=(weight*abs(d[ib])*do).sum()/C0; worst.append((er,bd))
        if k==0: one=C(a,Kz)/C0
    worst=np.array(worst); print('VAC FILM one record with signal-to-noise ratio 80: largest error over all points, median %.4f, 95%% %.4f; bound violated %d of 200; median bound %.4f'%(np.median(worst[:,0]),np.quantile(worst[:,0],.95),(worst[:,0]>worst[:,1]*(1+1e-9)).sum(),np.median(worst[:,1])))
    q=np.linspace(-9,9,73); XZ=np.array([[sum(weight[i]*do*kern((x,0,z),om[i]) for i in range(0,161,8)) for x in q] for z in q]); XY=np.array([[sum(weight[i]*do*kern((x,y,0),om[i]) for i in range(0,161,8)) for x in q] for y in q]); XZ/=XZ[36,36]; XY/=XY[36,36]
    np.savez_compressed('film.npz',s=s,tau=tau,ex=ex,one=one,q=q,XZ=XZ,XY=XY); print('VAC FILM saved')
    print('VAC DATA '+json.dumps(dict(ex=np.rint(ex[::2,::2]*999).astype(int).tolist(),one=np.rint(one[::2,::2]*999).astype(int).tolist()),separators=(',',':'))); print('VAC DATB '+json.dumps(dict(XZ=np.rint(XZ[::2,::2]*999).astype(int).tolist(),XY=np.rint(XY[::2,::2]*999).astype(int).tolist()),separators=(',',':')))
if part=='planck':  # any probe: 1-F <= (int |h| dt * E/2)^2, hbar=1; random Hamiltonians, couplings of norm E, entangled partners, random h(t)
    from numpy.linalg import eigh
    def ex(H,t): e,U=eigh(H); return (U*np.exp(-1j*e*t))@U.conj().T
    worst=0
    for trial in range(400):
        n=int(rng.integers(2,7)); R=lambda: (lambda X: X+X.conj().T)(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))
        H0=R()*rng.uniform(0,3); J=R(); J/=abs(np.linalg.eigvalsh(J)).max(); psi=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); psi/=np.linalg.norm(psi)
        h=rng.normal(size=40)*rng.uniform(.01,1.5); dt=1/40; a=psi.copy(); b=psi.copy(); U0=ex(H0,dt)
        for q in h: a=U0@a; b=ex(H0-.5*q*J,dt)@b
        F=abs(np.vdot(a,b))**2; worst=max(worst,(1-F)/(abs(h).sum()*dt/2)**2)
    print('VAC PLANCK largest (1-F)/bound in 400 random probes %.4f'%worst)
    th=1e-2; print('VAC PLANCK superposition of both arms: (1-F)/bound %.6f'%(math.sin(th)**2/th**2))
    hb,G,c=1.054571817e-34,6.6743e-11,299792458.; EP=math.sqrt(hb*c**5/G)
    for E in (1e3,7.5e3,1e6): e=4*math.pi/5*(E/EP)**2; print('VAC PLANCK E %.1e J: largest probability per gate %.2e, gates %.2e, years at 10 ms %.3g'%(E,e,1/e,1e-2/e/3.156e7))
    print('VAC PLANCK energy %.4e J'%EP)
if part=='pair':    # Proposition: partner with x-x', p+p' sharp; the uncertainty relation of the output gives Y+-(i hbar/2)(Omega-X Omega X^T)>=0
    om=np.array([[0,1],[-1,0.]]); bad=0; good=0
    for t in range(4000):
        X=rng.normal(size=(2,2)); A=rng.normal(size=(2,2)); Y=A@A.T*rng.uniform(0,2); r=9.; ch,sh=math.cosh(2*r)/2,math.sinh(2*r)/2; Z=np.diag([1,-1.])
        V=np.block([[X@X.T*ch+Y,X@Z*sh],[Z@X.T*sh,np.eye(2)*ch]]); O=np.block([[om,0*om],[0*om,om]])
        w=np.block([np.eye(2),-X@Z]); S=w@V@w.T; C=w@O@w.T     # combinations R_T - X Z R'
        ok1=np.linalg.eigvalsh(S+.5j*C)[0]>-1e-6; ok2=np.linalg.eigvalsh(Y+.5j*(om-X@om@X.T))[0]>-1e-6; good+=ok1==ok2; bad+=ok1!=ok2
    print('VAC PAIR agreement of both criteria %d, disagreement %d'%(good,bad))

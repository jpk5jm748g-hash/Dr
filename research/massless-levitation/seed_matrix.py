"""4x4 seed matrix [Z;P] of the annular-sector device (Table 9.4 geometry).
Z: first Fourier harmonic of B_z on the seam circle (2 rows).
P: first variation of the mean far |B|^2 with respect to the two trim currents (2 rows).
Unknowns: main current, uniform bias field, trim x, trim y.  Grid refined to test convergence."""
import numpy as np, json, sys
m=int(sys.argv[1])
MU=1e-7
def seg(p):
    p=np.vstack([p,p[:1]]); return .5*(p[1:]+p[:-1]), p[1:]-p[:-1]
def sector(ri,ro,a,b,z,n,k):
    f=np.linspace(a,b,n);r=np.linspace(ro,ri,k)
    c=lambda R,F:np.c_[R*np.cos(F),R*np.sin(F),np.full(np.broadcast(R,F).shape,z)]
    return seg(np.vstack([c(ro*np.ones(n),f),c(r,b*np.ones(k))[1:],c(ri*np.ones(n),f[::-1])[1:],c(r[::-1],a*np.ones(k))[1:-1]]))
def field(x,s):
    q,d=s;R=x[:,None]-q[None];r=np.linalg.norm(R,axis=2)
    return MU*(np.cross(d[None],R)/r[...,None]**3).sum(1)
D=np.deg2rad;w=D(16.)
S=lambda c:sector(.182,.228,c-w,c+w,0.,30*m,10*m)
def cols(x):
    M=392*(field(x,sector(.235,.300,D(-60),D(120),.075,56*m,12*m))-field(x,sector(.235,.300,D(-240),D(-60),-.075,56*m,12*m)))
    U=np.zeros_like(x);U[:,2]=1e-4
    X=84*(field(x,S(np.pi))-field(x,S(0.)));Y=84*(field(x,S(np.pi/2))-field(x,S(-np.pi/2)))
    return [M,U,X,Y]                      # per ampere, per 1e-4 T
f=np.arange(240*m)*2*np.pi/(240*m)
ring=np.c_[.155*np.cos(f),.155*np.sin(f),0*f]
g,h=np.polynomial.legendre.leggauss(12);ph=np.arange(24)*2*np.pi/24
far=np.array([[.48*np.sqrt(1-c*c)*np.cos(p),.48*np.sqrt(1-c*c)*np.sin(p),.48*c] for c in g for p in ph]);W=np.repeat(h,24)/48
A=cols(ring);F=cols(far)
Z=np.array([[2*np.mean(a[:,2]*np.cos(f)) for a in A],[2*np.mean(a[:,2]*np.sin(f)) for a in A]])
P=np.array([[2*(W[:,None]*F[k]*a).sum() for a in F] for k in(2,3)])
K=np.vstack([Z/np.abs(Z).max(),P/np.abs(P).max()])
sc=np.abs(K).max(0);N=K/sc
out=dict(refine=m,Z=Z.tolist(),P=P.tolist(),trim_singular=np.linalg.svd(Z[:,2:],compute_uv=False).tolist(),det_scaled=float(np.linalg.det(N)),sv_scaled=np.linalg.svd(N,compute_uv=False).tolist())
# seed for each target angle: currents, drive share
seeds=[]
for t in range(0,360,45):
    try:
        u=np.linalg.solve(np.vstack([Z,P]),[1e-3*np.cos(D(t)),1e-3*np.sin(D(t)),0,0]);B=sum(a*b for a,b in zip(u,F))
        seeds.append([t,*u.tolist(),float((W[:,None]*B*B).sum())])
    except np.linalg.LinAlgError:seeds.append([t,None])
out['seeds']=seeds
json.dump(out,open(f'seed_{m}.json','w'),indent=1);print(json.dumps(out,indent=1))

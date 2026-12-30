"""Orthogonal coils: outer compensation pair for the annular-sector device, and the field null of configuration B.
"""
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

def ring(R,z,n):
    f=np.linspace(0,2*np.pi,n,endpoint=False);return seg(np.c_[R*np.cos(f),R*np.sin(f),0*f+z])
def turn(s,k):                       # quarter turns about z
    Q=np.linalg.matrix_power(np.array([[0,-1,0],[1,0,0],[0,0,1.]]),k);return s[0]@Q.T,s[1]@Q.T
def pair(x,ri,ro):
    a=sector(ri,ro,np.pi-w,np.pi+w,0.,30*m,10*m)
    X=84*(field(x,a)-field(x,turn(a,2)));Y=84*(field(x,turn(a,3))-field(x,turn(a,1)));return X,Y
f=np.arange(240*m)*2*np.pi/(240*m)
rp=np.c_[.155*np.cos(f),.155*np.sin(f),0*f]
g,h=np.polynomial.legendre.leggauss(12);ph=np.arange(24)*2*np.pi/24
far=np.array([[.48*np.sqrt(1-c*c)*np.cos(p),.48*np.sqrt(1-c*c)*np.sin(p),.48*c] for c in g for p in ph]);W=np.repeat(h,24)/48
G=lambda a,b:float((W[:,None]*a*b).sum())
H=lambda a:[float(2*np.mean(a[:,2]*np.cos(f))),float(2*np.mean(a[:,2]*np.sin(f)))]
inn,out_=pair(far,.182,.228),pair(far,.235,.300);si,so=pair(rp,.182,.228),pair(rp,.235,.300)
D0=392*(field(far,ring(.2675,.075,360*m))-field(far,ring(.2675,-.075,360*m)));Ds=392*(field(rp,ring(.2675,.075,360*m))-field(rp,ring(.2675,-.075,360*m)))
V=[inn[0],inn[1],out_[0],out_[1],D0]
gram=[[G(a,b) for b in V] for a in V];G0,dl,et=gram[0][0],gram[0][2],gram[2][2];k=-G0/dl
res=dict(refine=m,gram=gram,ratio=k,seam_inner=H(si[0]),seam_outer=H(so[0]),seam_comp=H(si[0]+k*so[0]),seam_drive=H(Ds),far_fraction=G0*et/dl**2-1)
# configuration B: null of counter-wound pair R=.12,z=+-.04 plus trim pairs r=.11 at +-.03 (co-wound), one turn each
def loopx(R,d,n):
    f=np.linspace(0,2*np.pi,n,endpoint=False);return seg(np.c_[0*f+d,R*np.cos(f),R*np.sin(f)])
def B(x,q):
    x=np.atleast_2d(x);b=field(x,ring(.12,.04,720*m))-field(x,ring(.12,-.04,720*m))
    for d in(.03,-.03):
        l=loopx(.11,d,720*m);b=b+q[0]*field(x,l)+q[1]*field(x,turn(l,1))
    return (b+q[2]*(field(x,ring(.12,.04,720*m))+field(x,ring(.12,-.04,720*m))))[0]
nul=[]
for q in((.02,0,0),(.1,0,0),(.1,.1,0),(.2,.1,.05),(.4,0,0),(0,0,.1)):
    x=np.zeros(3)
    for _ in range(30):
        J=np.array([(B(x+e,q)-B(x-e,q))/2e-5 for e in 1e-5*np.eye(3)]).T;x=x-np.linalg.solve(J,B(x,q))
    nul.append([q,x.tolist(),float(np.linalg.norm(B(x,q)))])
res['null']=nul;res['grad']=[float(v) for v in ((B([0,0,1e-5],(0,0,0))-B([0,0,-1e-5],(0,0,0)))/2e-5)];res['trim']=[float(v) for v in B([0,0,0],(1,0,0))];res['zco']=[float(v) for v in B([0,0,0],(0,0,1))]
print(json.dumps(res,indent=1))

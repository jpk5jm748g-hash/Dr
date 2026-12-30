"""Interval evaluation of the bounds of Sections 103.3 and 104.5.  The finite-element coefficients and the moments of the ring sources are fixed binary
numbers; they define the trial field exactly.  Here the defects of this field are integrated again: every number carries a radius that contains its rounding
error, and the error of each Gauss rule is bounded with the supremum of the integrand on a Bernstein ellipse,
|I-Q_N| <= (64/15) M rho^(2-2N)/(1-rho^-2)  (Trefethen, Approximation Theory and Approximation Practice, Theorem 19.3).
Outside, the field of continuous rings of electric and magnetic dipoles with the azimuthal factor exp(i phi) is an exact outgoing solution."""
import sys,os,json,math,time,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); C0=os.path.join(H,'..','qlens-cell-metal'); sys.path[:0]=[H,C0]; os.chdir(C0)
import certm as cm, cell
from ball import *
from elem import sincos1,exp1
try: from numba import njit,prange
except ImportError: njit=None; prange=range
K0=cell.K0; NG=int(os.environ.get('NG','16')); PIECE=float(os.environ.get('PIECE','1.5')); G4=1/(4*math.pi)
gx,gw=gauss(NG); GX,GW=np.array(gx.m),np.array(gw.m)
def _ring(r,z,rs,zs,P,M,k,s,out,rad):
    """field amplitudes (E_r,E_phi,E_z,H_r,H_phi,H_z) at phi=0 of the rings; radius = rounding + trapezoidal error"""
    u=2.0**-53; ak=math.sqrt(1+s*s)
    for i in prange(len(r)):
        S=np.zeros(6,np.complex128); A=0.; T=0.; r0=r[i]
        for j in range(len(rs)):
            q=rs[j]; dz=z[i]-zs[j]; sq=r0*r0+q*q+dz*dz; rq=2*r0*q; am=math.acosh(max(sq/rq,1.0)) if rq>0 else 5.; al=min(.7*am,.3); ea=exp1(al); ch=.5*(ea+1/ea); sh=.5*(ea-1/ea)
            m2=(sq-rq*ch)*(1-1e-9); m=math.sqrt(m2); im=min(q*sh,rq*sh/(2*m)) ; n=int(math.ceil((40+im)/al))+4; pn=0.
            for a in range(3): pn+=abs(P[j,a])+abs(M[j,a])
            v=1/m; ker=(2*ak*ak+4*ak*v+4*v*v)*(1+2*q*q*sh*sh/m2)+ak*(ak+v)*(1+2*q*q*sh*sh/m2); T+=2*2*math.pi*pn*exp1(2*al)*2*ker*exp1(ak*im)*v*0.0795775/(exp1(al*n)-1)
            w=2*math.pi/n; B0=np.zeros(6,np.complex128)
            for t in range(n):
                f=2*math.pi*(t+.5)/n; d,c=sincos1(f); e=complex(c,d)*w
                p0=(P[j,0]*c-P[j,1]*d)*e; p1=(P[j,0]*d+P[j,1]*c)*e; p2=P[j,2]*e; m0=(M[j,0]*c-M[j,1]*d)*e; m1=(M[j,0]*d+M[j,1]*c)*e; m_2=M[j,2]*e
                a=r0-q*c; b=-q*d; R=math.sqrt(a*a+b*b+dz*dz); a/=R; b/=R; g=dz/R; y=1/R
                sR,cR=sincos1(R); G=exp1(-s*R)*complex(cR,sR)*y*0.07957747154594767; kk=k*k; ik=1j*k; X=G*(kk+ik*y-y*y); Y=G*(-kk-3*ik*y+3*y*y); Z=ik*G*(ik-y)
                h=(a*p0+b*p1+g*p2)*Y; l=(a*m0+b*m1+g*m_2)*Y
                B0[0]+=X*p0+a*h+Z*(b*m_2-g*m1); B0[1]+=X*p1+b*h+Z*(g*m0-a*m_2); B0[2]+=X*p2+g*h+Z*(a*m1-b*m0)
                B0[3]+=X*m0+a*l-Z*(b*p2-g*p1); B0[4]+=X*m1+b*l-Z*(g*p0-a*p2); B0[5]+=X*m_2+g*l-Z*(a*p1-b*p0)
                # rounding of one term: relative error of all factors, including the phase k R and the difference r0-q cos f divided by R
                A+=w*pn*y*0.0796*(2*ak*ak+4*ak*y+4*y*y+ak*(ak+y))*u*(n+len(rs)+80+4*R+12*(r0+q+abs(dz))*y*(2+R))
            for a_ in range(6): S[a_]+=B0[a_]
        for a_ in range(6): out[i,a_]=S[a_]
        rad[i]=(A*2+T)*1.000001
if njit: _ring=njit(parallel=True)(_ring)
elif os.environ.get('FAKE'): _ring=lambda r,z,rs,zs,P,M,k,s,out,rad:None
class Rings:
    def __init__(s,c):
        """ring amplitudes read off from the point dipoles of Cert.sources (fixed binary numbers from here on)"""
        n=c.nphi; m=len(c.S)//n; q=n//8; ph=2*np.pi*(q+.5)/n; co,si=math.cos(ph),math.sin(ph); w=2*np.pi/n; cuts=[]; idx=[]; o=0
        # blocks: cap, side for z>0, then z<0; inside a block the azimuth runs first
        N=[6*26,6*7]*2
        for k in N: idx+=list(range(o+q*k,o+(q+1)*k)); o+=k*n
        assert o==len(c.S); S,Q,M=c.S[idx],c.Q[idx],c.M[idx]; s.r,s.z=np.hypot(S[:,0],S[:,1]),S[:,2].copy(); assert np.allclose(np.arctan2(S[:,1],S[:,0]),ph)
        cy=lambda V:(V[:,0]*co+V[:,1]*si,-V[:,0]*si+V[:,1]*co,V[:,2]); P,Mm=cy(Q),cy(M)
        s.P=np.stack([P[0]/(2j*si),P[1]/(2*co),P[2]/(2j*si)],1)/w; s.M=np.stack([Mm[0]/(2*co),Mm[1]/(2j*si),Mm[2]/(2*co)],1)/w
        s.P=np.ascontiguousarray(s.P); s.M=np.ascontiguousarray(s.M); s.k=c.k; s.s=c.s; s.n=np.abs(s.P).sum(1)+np.abs(s.M).sum(1)
    def at(s,r,z):
        r,z=ball(r),ball(z); o=np.zeros((len(r.m),6),complex); e=np.zeros(len(r.m)); _ring(r.m,z.m,s.r,s.z,s.P,s.M,s.k,s.s,o,e)
        # a shift of the point by its radius: derivative bounded by the kernel with one more power
        d=np.hypot(r.m[:,None]-s.r,z.m[:,None]-s.z); d=np.maximum(d-1e-9,1e-3); v=1/d; g=2*math.pi*((8+16*v+16*v*v)*(1.1+4*v)*v*G4)@s.n
        return [B(o[:,a],(e+g*(r.r+z.r))*UP) for a in range(6)]
    def sup(s,x0,x1,z0,z1,Y):
        """bound of |E|+|H| for real parts in the box, imaginary displacement <= Y (arrays over arcs)"""
        dx=np.maximum(np.maximum(x0[:,None]-s.r,s.r-x1[:,None]),0); dz=np.maximum(np.maximum(z0[:,None]-s.z,s.z-z1[:,None]),0); m2=(dx*dx+dz*dz-Y[:,None]**2)*(1-1e-9)
        if np.min(m2)<=1e-3: return np.inf
        v=1/np.sqrt(m2); h=1+2*Y[:,None]**2/m2; a=1.001; return float(np.max((((2*a*a+4*a*v+4*v*v)*h+a*(a+v)*h)*el.exp(1.001*Y)[:,None]*v*G4)@s.n)*2*math.pi*1.0001)
ARC=np.linspace(0,math.pi,97); AM=(ARC[1:]+ARC[:-1])/2; DA=(ARC[1]-ARC[0])/2
def ellipse(xc,h,rho):
    a,b=(rho+1/rho)/2,(rho-1/rho)/2; m=a*h*DA+1e-12; X=xc+h*a*el.cos(AM); return X-m,X+m,h*b*np.minimum(1,el.sin(AM)+DA)
def par(x0,h,E,bb):   # smallest E' with the sub-ellipse inside the parent ellipse of parameter E'
    if x0==0 and h==1: return E
    z=x0+h*(E*el.cos(ARC)+1j*bb*el.sin(ARC)); return max(1.,float(np.max(np.abs(z-1)+np.abs(z+1)))/2+h*E*DA*2)
RHO=(1.15,1.25,1.4,1.6,1.8,2.1,2.5,3.,3.6,4.3,5.2,6.5,9.,14.,25.)
def rem(M,rho,N=NG): return 64/15*M*rho**(2-2*N)/(1-rho**-2)*1.000001
class Eval:
    def __init__(e,c):
        e.c=c; e.k=B(np.array(c.k)); e.ik=1j*e.k; e.kc=cell.cs.c; e.kx=cell.cs.x; e.Kz=sqrtb(e.k*e.k-B(c.bq)*c.bq); e.nu=cell.nuw; e.rg=Rings(c); a=np.abs(c.ba); e.A=float(a.sum())*(1+1e-12); e.qm=float(c.bq.max())
        e.minspline()
    def minspline(e):   # density not negative on [0,30]: Bernstein coefficients of each piece
        for i in range(len(e.kx)-1):
            a,b=max(e.kx[i],0.),min(e.kx[i+1],30.)
            if b<=a: continue
            c3,c2,c1,c0=e.kc[:,i]; t=a-e.kx[i]; h=b-a; p=[((c3*t+c2)*t+c1)*t+c0,((3*c3*t+2*c2)*t+c1)*h,(3*c3*t+c2)*h*h,c3*h**3]; q=[p[0],p[0]+p[1]/3,p[0]+2*p[1]/3+p[2]/3,sum(p)]
            assert min(q)>-1e-12*max(e.kc[3]),('density',i,q)
    # incident beam: finite sum of cones, exact solution of Maxwell's equations.  amplitudes on the grid r x z
    def beam(e,r,z):
        c=e.c; q=B(c.bq); a=B(c.ba); K,k=e.Kz,e.k; x=B(np.outer(r.m,c.bq),np.outer(r.r,c.bq)+2*U*np.outer(r.m,c.bq)); j0,j1,jd=bessel01(x); y=K.resh(-1,1)*z.resh(1,-1); E=expi(y)
        col=lambda J,w:matmul(B(J.m*w.m,(np.abs(J.m)*w.r+J.r*(np.abs(w.m)+w.r)+4*U*np.abs(J.m*w.m))*UP),E); iK=1j*K
        psi=col(j0,a); cc=col(j1,a*q/iK); psz=col(j0,a*iK); psr=-col(j1,a*q); c_r=col(jd,a*q*q/iK); ccr=col(j0-jd,a*q*q/iK)   # c_r = cc/r, ccr = d cc/dr
        ik=e.ik; return [psi*(-.5j),psi*.5,cc*(-.5j),(c_r*.5-psz*.5)/ik,((psz-ccr)*(-.5j))/ik,psr*.5/ik]
    def beam_sup(e,Yr,Yz): return e.A*2.2*float(el.exp(e.qm*Yr+1.001*Yz))
    def poly(e,xr,xz,hr,hz,q):   # element fields: value of E(3), H(3), curlE(3), curlH(3) for the coefficient vector (one parity); r-factor supplied
        pass
    def tabs(e,x): return shapes(e.c.p,x)
    def fields(e,i,j,Sr,Sz,r,hr,hz):
        """[parity] -> 12 balls on the grid"""
        c=e.c; p=c.p; n1,n0=p+1,p; q=c.maps[i,j]; h=len(q)//2; Fr,Dr,Pr=Sr; Fz,Dz,Pz=Sz; ih,iz=1/hr,1/hz; o={}; R=r.resh(-1,1); T=lambda A,W,Bz:matmul(matmul(A.T(),B(W)),Bz)
        for s in (1,-1):
            x=c.sol[s][q]; V=[];Cu=[]
            for y in (x[:h],x[h:]):
                w=y[:n1*n1].reshape(n1,n1); a=y[n1*n1:n1*n1+n0*n1].reshape(n0,n1); z=y[n1*n1+n0*n1:].reshape(n1,n0)
                wF,wD=matmul(Fr.T(),B(w)),matmul(Dr.T(),B(w)); aP=matmul(Pr.T(),B(a)); zF,zD=matmul(Fr.T(),B(z)),matmul(Dr.T(),B(z))
                aPF=matmul(aP,Fz)*ih; zFP=matmul(zF,Pz)*iz
                V+=[(matmul(wD,Fz)*ih+R*aPF)*(-1j),matmul(wF,Fz)/R,(matmul(wF,Dz)*iz+R*zFP)*(-1j)]
                Cu+=[zFP,(R*(matmul(aP,Dz)*(ih*iz))-zFP-R*(matmul(zD,Pz)*(ih*iz)))*(-1j),-aPF]
            o[s]=V+Cu
        return o
    def sups(e,i,j,Er,Ez,rmax,rmin,hr,hz,axis):
        """suprema of the 12 components (sum over both parities) when |P_j|,.. are taken on ellipses Er, Ez (1 = real interval)"""
        c=e.c; p=c.p; n1,n0=p+1,p; q=c.maps[i,j]; h=len(q)//2; fr,dr,pr=shapes_sup(p,Er); fz,dz,pz=shapes_sup(p,Ez); o=np.zeros(12); sq=2.  # derivative functions g_0,g_1 = 1/2
        for t,(lo,hi) in enumerate(((0,h),(h,2*h))):
            y=np.abs(c.sol[1][q[lo:hi]])+np.abs(c.sol[-1][q[lo:hi]]); w=y[:n1*n1].reshape(n1,n1); a=y[n1*n1:n1*n1+n0*n1].reshape(n0,n1); z=y[n1*n1+n0*n1:].reshape(n1,n0)
            aPF=pr@a@fz/hr; zFP=fr@z@pz/hz; o[3*t:3*t+3]=[dr@w@fz/hr+rmax*aPF,fr@w@fz/rmin,fr@w@dz/hz+rmax*zFP]; o[6+3*t:9+3*t]=[zFP,rmax*pr@a@dz/(hr*hz)+zFP+rmax*dr@z@pz/(hr*hz),aPF]
        return o*1.000001
    def chi(e,i,j,a,b,r,z):   # r-factor and z-factor lists of the susceptibility on one cell; a,b: r-interval in mm
        c=e.c; zm=(c.ze[j]+c.ze[j+1])/2; rm=(a+b)/2; L=[]; pl=None
        if c.plasma and rm<30 and zm<5:
            i0=min(max(np.searchsorted(e.kx,rm)-1,0),len(e.kx)-2); t=r/K0-e.kx[i0]; c3,c2,c1,c0=e.kc[:,i0]; d=((c3*t+c2)*t+c1)*t+c0; f=(-math.pi/2)*inp(1.)/(e.k*(e.k+1j*e.nu)); w=B(el.sin(np.pi*(5-z.m/K0)/10),(z.r/K0+20*U)*UP); pl=(d,w*f,i0)
        const=0.
        if zm>5 and zm<10.13 and rm<48: const=cell.EPS_W-1
        if zm<5 and 30<rm<62: const=(6.+.3j if (c.metal and 32.69<rm<35.31 and zm>3.27) else cell.EPS_R)-1
        return const,pl
    def cells(e,i):
        """sub-intervals in r: spline knots of the density; pieces of at most 2.6 mm (they matter where the outer field enters)"""
        a,b=e.c.re[i],e.c.re[i+1]; cut=[a]+[x for x in e.kx if a+1e-7<x<b-1e-7]+[b] if (e.c.plasma and b<=30.0001) else [a,b]; return [(u,v,a,b,False) for u,v in zip(cut[:-1],cut[1:])]
    def pieces(e,a,b): n=max(1,int(math.ceil((b-a)/PIECE-1e-6))); return [(a+(b-a)*t/n,a+(b-a)*(t+1)/n) for t in range(n)]
    def theta(e,r,z,i,j):
        c=e.c; one=lambda x:B(np.ones(len(x.m)))
        def st(x,lo,hi,on): 
            if not on: return one(x),B(np.zeros(len(x.m)))
            t=(x-inp(lo)*K0)/(inp(hi-lo)*K0); return 1-t*t*(3-2*t),-6*t*(1-t)/(inp(hi-lo)*K0)
        A,dA=st(r,c.R1,c.R2,c.re[i+1]>c.R1+1e-9); Bz,dB=st(z,c.Z1,c.Z2,c.ze[j+1]>c.Z1+1e-9); A,dA=A.resh(-1,1),dA.resh(-1,1); Bz,dB=Bz.resh(1,-1),dB.resh(1,-1); return A*Bz,dA*Bz,A*dB
    def run(e,eta=None):
        c=e.c; k,ik=e.k,e.ik; g6=[1,1,-1,-1,-1,1]; Q2=0.; R2=0.; mn=1e9; cor=B(np.array(0j)); co_r=0.; sf=0.; r1=0.; r1r=0.; etam=0.; t0=time.time(); npt=0; ak=abs(c.k)*(1+1e-12); worst=[]
        SH,NS=[int(v) for v in os.environ.get('SHARD','0/1').split('/')]
        for i in range(c.nr):
            if i%NS!=SH: continue
            a,b=c.re[i],c.re[i+1]; kn=[x for x in e.kx if a+1e-7<x<b-1e-7] if (c.plasma and b<=30.0001) else []; kn=[a]+kn+[b]
            jobs=[]
            for j in range(c.nz):
                if c.pec(i,j): continue
                shell=c.re[i+1]>c.R1+1e-9 or c.ze[j+1]>c.Z1+1e-9
                if shell: jobs+=[(j,u,v,s0,s1) for u,v in e.pieces(a,b) for s0,s1 in e.pieces(c.ze[j],c.ze[j+1])]
                else: jobs+=[(j,u,v,c.ze[j],c.ze[j+1]) for u,v in zip(kn[:-1] if c.ze[j]<5 else [a],kn[1:] if c.ze[j]<5 else [b])]
            memo={}
            for j,u,v,z0,z1 in jobs:
                    Z0,Z1=c.ze[j],c.ze[j+1]; hr=inp((b-a)/2)*K0; hz=inp((Z1-Z0)/2)*K0; hs=(v-u)/(b-a); ht=(z1-z0)/(Z1-Z0)
                    if (u,v) not in memo: r=(inp((v-u)/2)*(gx+1)+inp(u))*K0; memo[u,v]=(r,e.tabs(gx if (u,v)==(a,b) else (r/inp(K0)-inp(a))/inp((b-a)/2)-1))
                    r,Sr=memo[u,v]; sz=e.__dict__.setdefault('sz',{})
                    if (z0,z1,j) not in sz: z=(inp((z1-z0)/2)*(gx+1)+inp(z0))*K0; sz[z0,z1,j]=(z,e.tabs(gx if (z0,z1)==(Z0,Z1) else (z/inp(K0)-inp(Z0))/inp((Z1-Z0)/2)-1))
                    z,Sz=sz[z0,z1,j]
                    f=e.fields(i,j,Sr,Sz,r,hr,hz); const,pl=e.chi(i,j,u,v,r,z); shell=c.re[i+1]>c.R1+1e-9 or c.ze[j+1]>c.Z1+1e-9
                    W=(gw.resh(-1,1)*r.resh(-1,1))*gw.resh(1,-1)*(inp((v-u)/2)*K0*(inp((z1-z0)/2)*K0))*inp(math.pi); eps=1+const
                    X=eps if pl is None else pl[0].resh(-1,1)*pl[1].resh(1,-1)+eps
                    mn=min(mn,float(np.min(((k*X).m.imag if isinstance(X,B) else (c.k*X).imag)))/c.s)
                    if shell:
                        th,tr,tz=e.theta(r,z,i,j); rr=B(np.repeat(r.m,NG),np.repeat(r.r,NG)); zz=B(np.tile(z.m,NG),np.tile(z.r,NG)); npt+=2*NG*NG
                        ou=[[x.resh(NG,NG)+y for x,y in zip(e.rg.at(rr,zz if sg>0 else -zz),e.beam(r,z if sg>0 else -z))] for sg in (1,-1)]
                    Rs=[];Vs=[]; dd=0.
                    for sd in (0,1):
                        g12=g6+[-1,-1,1,1,1,-1]; F=[(f[1][a_]+f[-1][a_]) if sd==0 else g12[a_]*(f[1][a_]-f[-1][a_]) for a_ in range(12)]
                        q=[F[6+a_]/ik-F[3+a_] for a_ in range(3)]; g=[-(F[9+a_]/ik)-X*F[a_] for a_ in range(3)]; V=F[:6]
                        if shell:
                            o=ou[sd]; d=[F[a_]-o[a_] for a_ in range(6)]; dz=tz if sd==0 else -tz; cr=lambda D:[-dz*D[1],dz*D[0]-tr*D[2],tr*D[1]]; x,y=cr(d[:3]),cr(d[3:]); q=[th*q[a_]+x[a_]/ik for a_ in range(3)]; g=[th*g[a_]-y[a_]/ik for a_ in range(3)]; V=[th*F[a_]+(1-th)*o[a_] for a_ in range(6)]
                        dd+=usum(4*W.up()*upsq(q+g)); Rs.append((q,g)); Vs.append(V)
                    sg=[1,1,-1]; se=[-4,4,-4]; shm=[4,-4,4]
                    for sd in (0,1):
                        o=1-sd
                        for a_ in range(3): cor=cor+(W*(shm[a_]*(Rs[sd][0][a_]*(-sg[a_]*Vs[o][3+a_]))-se[a_]*(Rs[sd][1][a_]*(sg[a_]*Vs[o][a_])))).sum()
                    Q2+=dd
                    # remainder of the two Gauss rules
                    best=[1e300,1e300]; bc=[1e300,1e300]; be=[1e300,1e300]; rm_=v*K0; hu=(v-u)/2*K0; rc=(u+v)/2*K0; zc=(z0+z1)/2*K0; hzf=(z1-z0)/2*K0
                    for ax in (0,1):
                        for rho in RHO:
                            E=(rho+1/rho)/2; bb=(rho-1/rho)/2
                            if ax==0:
                                rmx=rc+hu*E; rmn=rc-hu*E
                                if a==0 and u==a: rmn=max(hu*(E-1),1e-9)     # w/r is a polynomial here: maximum principle on the ellipse
                                if rmn<=1e-3: continue
                                Ee=par(((u+v)-(a+b))/(b-a),hs,E,bb)
                                s12=e.sups(i,j,Ee,1.,rmx,rmn,float(hr.m),float(hz.m),a==0); Y=(hu*bb,0.)
                            else: Ez_=par(((z0+z1)-(Z0+Z1))/(Z1-Z0),ht,E,bb); rmx=v*K0; rmn=max(u*K0,1e-9) if a>0 else None; s12=None; Y=(0.,hzf*bb)
                            if ax==1:
                                if a==0:   # |w/r| on the first element: |w/r| <= sup |d(w)/dr| type bound through an ellipse in r
                                    s12=e.sups(i,j,2.,Ez_,(b+.5*(b-a))*K0,.5*(b-a)*K0,float(hr.m),float(hz.m),True)
                                else: s12=e.sups(i,j,1.,Ez_,rmx,rmn,float(hr.m),float(hz.m),False)
                            Xs=abs(eps)
                            if pl is not None:
                                c3,c2,c1,c0=np.abs(e.kc[:,pl[2]]); t=(v-e.kx[pl[2]])+(v-u)*E; Xs+=(((c3*t+c2)*t+c1)*t+c0)*(math.pi/2)*(float(el.cosh(math.pi/10*hzf/K0*bb)) if ax else 1.)*1.0001
                            sq=[s12[6+a_]/1.+s12[3+a_] for a_ in range(3)]; sg_=[s12[9+a_]+Xs*s12[a_] for a_ in range(3)]; sV=sum(s12[:6])
                            if shell:
                                A,b0=(ellipse(rc,hu,rho),(zc-hzf,zc+hzf)) if ax==0 else (ellipse(zc,hzf,rho),(rc-hu,rc+hu)); n=np.ones(len(AM))
                                so=max(e.rg.sup(A[0],A[1],sgz*b0[0]*n if sgz>0 else -b0[1]*n,sgz*b0[1]*n if sgz>0 else -b0[0]*n,A[2]) if ax==0 else e.rg.sup(b0[0]*n,b0[1]*n,A[0] if sgz>0 else -A[1],A[1] if sgz>0 else -A[0],A[2]) for sgz in (1,-1))+e.beam_sup(*Y)
                                tt=(1+max(0,(E-1)))*1.; wd=(c.R2-c.R1)*K0 if c.re[i+1]>c.R1 else 1e9; wz=(c.Z2-c.Z1)*K0 if c.ze[j+1]>c.Z1 else 1e9; ex=max(hu*E*2/wd,hzf*E*2/wz)+1.; ths=(1+ex*ex*(3+2*ex)); dth=6*ex*(1+ex)*ths*(1/wd+1/wz); D=sV+so
                                sq=[ths*x+2*dth*D for x in sq]; sg_=[ths*x+2*dth*D for x in sg_]; sV=ths*sV+(1+ths)*so
                            J=2*math.pi*hu*hzf*rmx*4*2; M=J*(sum(x*x for x in sq)+sum(x*x for x in sg_)); Mc=J*(sum(sq)+sum(sg_))*sV
                            if eta is not None:
                                ye=np.abs(eta[0][eta[1][i,j]]).reshape(c.p+1,c.p+1); fr_,dr_,_=shapes_sup(c.p,Ee if ax==0 else 1.); fz_,dz_,_=shapes_sup(c.p,1. if ax==0 else Ez_); hS=fr_@ye@fz_; gS=dr_@ye@fz_/float(hr.m)+fr_@ye@dz_/float(hz.m)
                                be[ax]=min(be[ax],2*rem(J*(sum((hS*x+2*gS*sV)**2 for x in sq)+sum((hS*x+2*gS*sV)**2 for x in sg_)),rho))
                            best[ax]=min(best[ax],2*rem(M,rho)); bc[ax]=min(bc[ax],2*rem(Mc,rho))
                    R2+=sum(best); co_r+=sum(bc); worst.append((sum(best),float(u),float(z0)))
                    # metal faces: |H_t|^2
                    if c.metal:
                        for di,dj,side in ((1,0,1),(-1,0,-1),(0,1,1),(0,-1,-1)):
                            a2,b2=i+di,j+dj
                            if 0<=a2<c.nr and 0<=b2<c.nz and c.pec(a2,b2):
                                pt=B(np.array([float(side)])); 
                                if di: rf=B(np.array([(b if side>0 else a)]))*K0; ff=e.fields(i,j,e.tabs(pt),Sz,rf,hr,hz); w=gw.resh(1,-1)*hz*rf.resh(-1,1); t1,t2=4,5
                                else: ff=e.fields(i,j,Sr,e.tabs(pt),r,hr,hz); w=gw.resh(-1,1)*(hr*hs)*r.resh(-1,1); t1,t2=4,3
                                for s_ in (1,-1): F=[ff[1][t]+s_*ff[-1][t] for t in (t1,t2)]; sf+=usum(4*math.pi*w.up()*upsq(F))   # polynomials of degree < 2 NG up to 1/r; remainder negligible, see below
                                sf+=1e-12*sf
                    if eta is not None and np.any(eta[0][eta[1][i,j]]!=0):
                        ye=B(eta[0][eta[1][i,j]].reshape(c.p+1,c.p+1)); m1,m2=matmul(Sr[0].T(),ye),matmul(Sr[1].T(),ye); h_=matmul(m1,Sz[0]); h_r=matmul(m2,Sz[0])/hr; h_z=matmul(m1,Sz[1])/hz
                        for sd in (0,1):
                            hz_=h_z if sd==0 else -h_z; V=Vs[sd]; q,g=Rs[sd]; cr=lambda D:[-hz_*D[1],hz_*D[0]-h_r*D[2],h_r*D[1]]; x,y=cr(V[:3]),cr(V[3:])
                            r1+=usum(4*W.up()*upsq([h_*q[t]+x[t]/ik for t in range(3)]+[h_*g[t]-y[t]/ik for t in range(3)]))
                        r1r+=sum(be)
        worst.sort(reverse=True); print('   points',npt,'remainders',worst[:3],'%.0fs'%(time.time()-t0),flush=True)
        # normalization w: overlap of the beam with its mirror image in the disk r<100 mm of the plane z=0
        g2,w2=gauss(160); L=100*K0/2; r=(g2+1)*L; I=[x[:,0] for x in e.beam(r,B(np.zeros(1)))]; Et=[I[0],I[1],-I[2]]; Ht=[-I[3],-I[4],I[5]]; cz=lambda p,h:(-4*(p[0]*h[1]))-(4*(p[1]*h[0])); w=(w2*L*r*(cz(I[:3],Ht)-cz(Et,I[3:]))).sum()*inp(math.pi)
        rh=3.; wr=2*rem(math.pi*L*2*L*rh*16*e.beam_sup(L*(rh-1/rh)/2,0.)**2,rh,160); w=B(w.m,w.r+wr)
        # flux of the ring sources against the test beam
        G=e.rg; fl=B(np.array(0j))
        for zs in np.unique(G.z):
            sel=np.where(G.z==zs)[0]; I=[x[:,0] for x in e.beam(B(G.r[sel]),B(np.array([-zs])))]; P,M=[B(G.P[sel,t]) for t in range(3)],[B(G.M[sel,t]) for t in range(3)]
            fl=fl+(-4*(P[0]*I[0])+4*(P[1]*I[1])+4*(P[2]*I[2])).sum()-(-4*(M[0]*I[3])+4*(M[1]*I[4])+4*(M[2]*I[5])).sum()
        T0=1-ik*inp(math.pi)*fl/w; cor=B(cor.m,cor.r+co_r)
        if NS>1: return dict(shard=[SH,NS],Q2=Q2,R2=R2,cor=[float(cor.m.real),float(cor.m.imag),float(cor.r)],T0=[float(T0.m.real),float(T0.m.imag),float(T0.r)],W=[float(w.m.real),float(w.m.imag),float(w.r)],metalH2=sf,passivity_min=mn,r1=r1,r1r=r1r,s=c.s,metal=bool(c.metal),points=npt,sec=time.time()-t0),0.
        T=T0-ik*cor/w; aW=float(w.lo()); D2=Q2+R2; base=ak*ak/(c.s*aW)*(1+1e-12)
        o=dict(T=[float(T.m.real),float(T.m.imag)],T_radius=float(T.r),T_uncorrected=[float(T0.m.real),float(T0.m.imag)],defect2=Q2,remainder2=R2,W=[float(abs(w.m)),float(w.r)],bound=base*D2+float(T.r),metalH2=sf,passivity_min=mn,points=npt,sec=time.time()-t0)
        if c.metal: o['bound_with_metal_3e-3']=o['bound']+ak/aW*3.4143*3e-3*sf*(1+1e-9)
        if eta is not None: o.update(r1_2=r1,r1_rem=r1r)
        return o,base
def volume_start(kw,t):
    """converged start field from the program with electric dipoles in the materials (research/qlens-m9-certificate)"""
    import importlib.util as iu; sp_=iu.spec_from_file_location('cert',os.path.join(H,'..','qlens-m9-certificate','cert.py')); ct=iu.module_from_spec(sp_); sp_.loader.exec_module(ct)
    a={q:v for q,v in kw.items() if q!='metal'}; a['nphi']=140; c=ct.Cert(**a); C,e=ct.galerkin(c); f=ct.interp(C,e,c); del C
    for it in range(1): x=c.ext(f); c.solve(x); f=c.at; r=c.evaluate(x); print('VOLUME',json.dumps(dict(T=r['T'],bound=r['bound'])),'%.0fs'%(time.time()-t),flush=True)
    return lambda r,z:cm.Cert.at(c,r,z)+c.inc(r,z)
def prepare(kw,iters=2):
    t=time.time(); c=cm.Cert(**kw)
    if os.environ.get('START')=='volume': f=volume_start(kw,t)
    else: C,e=cm.galerkin(c); f=cm.interp(C,e,c); del C
    for it in range(iters):
        x=c.ext(f); c.solve(x); r=c.evaluate(x); print('FLOAT',json.dumps({q:r[q] for q in ('T','T_uncorrected','q2','g2','bound','metalH2','W')}),'%.0fs'%(time.time()-t),flush=True)
        if it<iters-1: f=c.at
    return c
def save(c,f,**kw): np.savez_compressed(f,sp=c.sol[1],sm=c.sol[-1],S=c.S,Q=c.Q,M=c.M,re=c.re,ze=c.ze,bq=c.bq,ba=c.ba,Z=[c.Z1,c.Z2],**kw)
def load(f,kw):
    d=np.load(f); c=cm.Cert(**kw); c.sol={1:d['sp'],-1:d['sm']}; c.S,c.Q,c.M,c.re,c.ze,c.bq,c.ba=[d[q] for q in ('S','Q','M','re','ze','bq','ba')]; c.Z1,c.Z2=[float(q) for q in d['Z']]; c.bk=np.sqrt(c.k**2-c.bq**2); m,c.nr,c.nz=c.dofs(); N=c.N; assert len(c.sol[1])==2*N; c.maps={}
    for i in range(c.nr):
        for j in range(c.nz): q=m(i,j); c.maps[i,j]=np.concatenate([q,q+N])
    return c,d
def combine(P):
    """sums of the shards; same formulas as at the end of Eval.run"""
    n=P[0]['shard'][1]; assert sorted(p['shard'][0] for p in P)==list(range(n)) and all(abs(complex(*p['T0'][:2])-complex(*P[0]['T0'][:2]))<=p['T0'][2]+P[0]['T0'][2] and abs(p['W'][0]-P[0]['W'][0])<=p['W'][2]+P[0]['W'][2] for p in P)     # each shard encloses T0 and w; the first enclosure is used
    p=P[0]; k=1+1j*p['s']; ak=abs(k)*(1+1e-12); w=complex(*p['W'][:2]); aW=abs(w)-p['W'][2]; cor=sum(complex(*q['cor'][:2]) for q in P); cr=sum(q['cor'][2] for q in P)*(1+1e-12)+1e-15*abs(cor); Q2=sum(q['Q2'] for q in P)*(1+1e-14); R2=sum(q['R2'] for q in P)*(1+1e-14); base=ak*ak/(p['s']*aW)*(1+1e-12)
    T=complex(*p['T0'][:2])-1j*k*cor/w; Tr=p['T0'][2]+ak*(cr+abs(cor)*p['W'][2]/aW)/aW*(1+1e-12)+1e-14; sf=sum(q['metalH2'] for q in P); o=dict(T=[T.real,T.imag],T_radius=Tr,defect2=Q2,remainder2=R2,bound=base*(Q2+R2)+Tr,W=aW,metalH2=sf,passivity_min=min(q['passivity_min'] for q in P),points=sum(q['points'] for q in P))
    if p['metal']: o['bound_with_metal_3e-3']=o['bound']+ak/aW*3.4143*3e-3*sf*(1+1e-9)
    r=sum(q['r1'] for q in P); rr=sum(q['r1r'] for q in P)
    if r: o.update(cut2=r,cut_remainder=rr,change_inner=2*base*(r+rr),base=base)
    return o
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='solve': kw=json.loads(sys.argv[2]); c=prepare(dict(kw),int(os.environ.get('IT','2'))); save(c,sys.argv[3])
    if mode=='refine':     # further iterations of the outer field, starting from a stored field
        import copy; kw=json.loads(sys.argv[2]); c,_=load(sys.argv[3],kw)
        for it in range(int(sys.argv[5])): d=copy.copy(c); f=d.at; x=c.ext(f); c.solve(x); r=c.evaluate(x); print('FLOAT',json.dumps({q:r[q] for q in ('T','q2','g2','bound')}),flush=True)
        save(c,sys.argv[4])
    if mode=='eval': kw=json.loads(sys.argv[2]); c,_=load(sys.argv[3],kw); o,_=Eval(c).run(); print('PART',json.dumps(o),flush=True); json.dump(o,open(sys.argv[4],'w'))
    if mode=='sum': print('INTERVAL',sys.argv[2],json.dumps(combine([json.load(open(f)) for f in sys.argv[3:]])),flush=True)

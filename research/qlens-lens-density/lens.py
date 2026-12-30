"""780-nm lens with the density profile of a real capillary discharge, any time dependence, any wall.
Trial field: paraxial wave of the measured/computed density (Dirichlet at r=a) with a smooth cut before the wall; free beam outside.
Output: 4-mode transfer (pulse average) and the bound 1.772 k omega0 sigma |g_i||g_j|."""
import numpy as np, json
from math import factorial
from numpy.polynomial import legendre as Lg
from scipy.integrate import solve_ivp
from scipy.special import gammaincc
k=2*np.pi/780e-9; b=5.45721575e-5; a=.5e-3; kap=np.sqrt(b)/a; w0=np.sqrt(2/(k*kap)); zR=k*w0**2/2; L=.01; c0=299792458.; om=k*c0; sig=.5e-6/1.665; W=w0**2/a**2; Q=1/(2*k*a*a)
# heat-conduction profile  (xU')'/x=-Lam U^(3/7), n/n0=U^(-2/7)
Lam=4.67015
sol=solve_ivp(lambda x,y:[y[1],-Lam*max(y[0],0)**(3/7)-(y[1]/x if x>1e-9 else -Lam/2*0+0)],(1e-8,1.),[1.,-Lam/2*1e-8],rtol=1e-11,atol=1e-13,dense_output=True)
U=lambda x:np.maximum(sol.sol(x)[0],1e-9)
nprof=lambda x:U(x)**(-2/7); lam14=Lam/14; chi0=-b/lam14      # chi(0) so that the curvature is that of the design
xc=.995; NB=56; xg,wg=Lg.leggauss(700); r=(xg+1)/2*3.5; wr=wg/2*3.5*r       # transverse grid for the wave (the medium beyond xc is continued by a parabola; the trial field vanishes there)
xh,wh=Lg.leggauss(200); rc=(xh+1)/2*xc; wrc=wh/2*xc*rc
from scipy.special import eval_genlaguerre
def u(m,n,x): N2=.5*W/2*(W/2)**0; y=2*x*x/W; from math import lgamma,exp; return exp(.5*(lgamma(n+1)-lgamma(n+m+1)))*np.sqrt(4/W)*y**(m/2)*np.exp(-y/2)*eval_genlaguerre(n,m,y)
def du(m,n,x): return (u(m,n,x+1e-4)-u(m,n,x-1e-4))/2e-4
def beam(m,z,x):
    q=1+1j*z/zR; N2=.5*factorial(m)*(W/2)**(m+1); return x**m*np.exp(-x*x/(W*q))/q**(m+1)/np.sqrt(N2)
def cutfun(m,shape):
    """phi_1 (value 1, slope 0) and phi_2 (value 0, slope 1) at xc with the smallest norm of the transverse operator, orthogonal to the beam"""
    n=22; s=2*(rc/xc)**2-1; q=4*rc/xc**2; A=[];b1=[];b2=[];V=[];Lp=[]
    for j in range(n):
        c=np.zeros(j+1);c[j]=1;p=Lg.legval(s,c);d1=Lg.legval(s,Lg.legder(c)) if j else 0*s;d2=Lg.legval(s,Lg.legder(c,2)) if j>1 else 0*s
        lap=rc**m*(4/xc**2*d1+q*q*d2+(2*m+1)*4/xc**2*d1); Lp.append(lap); V.append(rc**m*p); A.append(lap-(4/W**2*(shape(rc)-shape(np.array([1e-6])))/lam14-4*(m+1)/W)*rc**m*p); b1.append(xc**m); b2.append((m*xc**(m-1) if m else 0)+xc**m*4/xc*(Lg.legval(1.,Lg.legder(c)) if j else 0.))
    A=np.array(A).T*np.sqrt(wrc)[:,None]; V=np.array(V); Lp=np.array(Lp); Cn=np.array([b1,b2,list(V@(wrc*rc**m*np.exp(-rc*rc/W)))]); Z=np.linalg.svd(Cn)[2][3:].T; o=[]
    for rhs in ([1.,0,0],[0,1.,0]):
        c0_=np.linalg.lstsq(Cn,np.array(rhs),rcond=None)[0]; y=np.linalg.lstsq(A@Z,-A@c0_,rcond=None)[0]; cc=c0_+Z@y; o.append((cc@V,cc@Lp))
    return o
def case(name,scale,shape,taper,nu=0.,nt=1):
    ts=np.linspace(-2.2,2.2,nt)*sig if nt>1 else np.array([0.]); gw=np.exp(-ts**2/sig**2); gw/=gw.sum(); zz=np.linspace(-18e-3,18e-3,1441); dz=zz[1]-zz[0]
    ax=lambda z:.5*(np.tanh((z+L/2)/(taper/4))-np.tanh((z-L/2)/(taper/4)))
    e=1e-4; sc=float(shape(np.array([xc]))[0]); s1=float((shape(np.array([xc]))-shape(np.array([xc-e])))[0]/e); full=np.where(r<xc,shape(np.minimum(r,xc)),sc+s1*(r*r-xc*xc)/(2*xc)); res=[]
    for m in (0,1,2):
        P=np.array([u(m,n,r) for n in range(NB)]); ev=(4/W)*(2*np.arange(NB)+m+1); R2=(P*wr*r*r)@P.T; K=np.diag(ev)-4/W**2*R2; X=(P*wr*full)@P.T; F=cutfun(m,shape); val=np.array([u(m,n,np.array([xc]))[0] for n in range(NB)]); slo=np.array([du(m,n,np.array([xc]))[0] for n in range(NB)])
        kv,KV=np.linalg.eigh(K*Q); st=(KV*np.exp(-1j*dz/2*kv))@KV.T; xv,XV=np.linalg.eigh(X); T=0j; g2=0.; per=[]
        for t_,w in zip(ts,gw):
            f=scale(t_); psi=(P*wr)@beam(m,-18e-3,r); V=[psi]
            for z in zz[:-1]: psi=st@psi; psi=XV@(np.exp(1j*k/2*chi0*f*ax(z+dz/2)*(1-1j*nu)*dz*xv)*(XV.T@psi)); psi=st@psi; V.append(psi)
            V=np.array(V); v=V@val; s=V@slo; dv=np.gradient(v,zz,edge_order=2); ds=np.gradient(s,zz,edge_order=2); q=np.clip((abs(zz)-8e-3)/10e-3,0,1); S=q*q*(3-2*q); dS=6*q*(1-q)/10e-3*np.sign(zz)
            tl=(P*wr*(r>=xc))@P.T; tail=np.einsum('ia,ab,ib->i',V.conj(),tl,V).real; G=np.zeros(len(zz)); sh=shape(rc)
            for i,z in enumerate(zz):
                pot=-k*k*chi0*f*ax(z)*sh*(1-1j*nu)*a*a; C=(sum(-F[j][1]*y+pot*F[j][0]*y-2j*k*a*a*F[j][0]*dy for j,(y,dy) in enumerate(((v[i],dv[i]),(s[i],ds[i])))))/a**2; ph=F[0][0]*v[i]+F[1][0]*s[i]
                G[i]=np.sum(wrc*abs(-(1-S[i])*C+2j*k*dS[i]*ph)**2)+(2*k*dS[i])**2*tail[i]
            T1=((P*wr)@beam(m,18e-3,r)).conj()@V[-1]; per.append(T1); T+=w*T1; g2+=w*np.trapezoid(G,zz)/k**4
        res.append((T,g2,per))
    T=np.array([x[0] for x in res]); g=np.array([x[1] for x in res]); B=1.772*k*om*sig*g*1.05
    rel=[max(abs(np.angle(np.array(x[2])/np.array(res[0][2])/(x[0]/res[0][0])))) for x in res]
    rm=[1-abs(sum(w*x[2][i]*np.conj(res[0][2][i]) for i,w in enumerate(gw)))/sum(w*abs(x[2][i]*res[0][2][i]) for i,w in enumerate(gw)) for x in res]
    o=dict(name=name,T_abs=[float(abs(x)) for x in T],phase=[float(np.angle(x)) for x in T],rel_phase=[float(np.angle(x/T[0])) for x in T],coherence_loss_with_mode_1=[float(x) for x in rm],bound=[float(x) for x in B],frobenius=float(B[0]+2*B[1]+B[2])); print(json.dumps(o),flush=True); return o
par=lambda x:-(x*x)*lam14*0+x*x*lam14   # parabola without the uniform part
if __name__=='__main__':
    print('check profile: n/n0 at 0.5, mean',float(nprof(np.array([.5]))[0]),float(2*np.sum(wrc*nprof(rc))))
    R=[case('design parabola',lambda t:1.,par,.2e-3),
       case('discharge profile',lambda t:1.,nprof,.5e-3),
       case('discharge profile, ends 1 mm',lambda t:1.,nprof,1e-3),
       case('discharge profile, absorption',lambda t:1.,nprof,1e-3,nu=2.5e-8/1.6e-4),
       case('density rises by 10 percent during the pulse',lambda t:1+.1*t/(.5e-6),nprof,1e-3,nt=23),
       case('density bump of 10 percent',lambda t:1-.1*(t/(.5e-6))**2,nprof,1e-3,nt=23)]
    json.dump(R,open('lens.json','w'),indent=1)

"""Ten-tonne N42 magnet on a wide synchronous orbit, with the real material inside the loop.
Field: mode-two rotating source of Eq. (28.248) (parameters b, alpha) plus the affine anti-Helmholtz field with current i, di/dt = control.
Static part: frozen remanence + recoil chi (exact polynomial quadrature); b, alpha, Omega are solved so that the orbit is exact with recoil.
Uncertain part, both blocks of gain <= 1:
  (1) magnetization response: any causal passive law with static susceptibility <= chi;
  (2) eddy currents with any self-inductance and conductivity <= sigma (upper bound of the dissipation matrix by polynomial gauges).
usage: wide_orbit.py scan SHARD NSHARD | one LA DA HA
"""
import sys,json,itertools,numpy as np
from scipy.linalg import solve_continuous_are as care, eigvals
mu0=4e-7*np.pi;Br=1.315;rho=7500.;g=9.80665;chi=.05;sig=1/1.8e-6;M=1e4;Hc=mu0*955e3
def quad(a,L,n=(6,20,6)):
    gr,wr=np.polynomial.legendre.leggauss(n[0]);gz,wz=np.polynomial.legendre.leggauss(n[2]);r=a*(gr+1)/2;ph=2*np.pi*(np.arange(n[1])+.5)/n[1];z=L/2*gz
    X=np.array([(ri*np.cos(t),ri*np.sin(t),zi) for ri in r for t in ph for zi in z]);W=np.array([wi*a/2*ri*2*np.pi/n[1]*wj*L/2 for ri,wi in zip(r,wr) for t in ph for wj in wz]);return X,W
def basis(P): # fields of alpha, b and of the affine pair
    x,y,z=P.T;q=x*x-y*y;r2=x*x+y*y
    Fa=np.stack([x,-y,0*x],1)
    s=r2/6-z*z;Fb=np.stack([s*x+q*x/6,-s*y+q*y/6,-z*q],1)
    return Fa,Fb,np.stack([-x/2,-y/2,z],1)
def rot(e):
    n=np.array([e[0],e[1],np.sqrt(1-e[0]**2-e[1]**2)]);v=np.cross([0,0,1.],n);K=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]]);return np.eye(3)+K+K@K/(1+n[2])
def sqrtm(S):
    w,V=np.linalg.eigh((S+S.T)/2);return (V*np.sqrt(np.clip(w,0,None)))@V.T
class Orbit:
    def __init__(o,LA,DA,HA,chi=chi,n=(6,20,6)):
        a=(M/rho/np.pi/LA)**(1/3);L=LA*a;d=DA*a;h=HA*a;J=(3*a*a+L*L)/12;D=(L*L-3*a*a)/12;V=M/rho;p=Br/mu0*V;l=np.sqrt(J);X,W=quad(a,L,n)
        o.a,o.L,o.d,o.h,o.J,o.l=a,L,d,h,J,l;q0=np.array([0,d,-h]);o.k,o.u,o.v,o.ka=D/J,d*d/J,h*h/J,a*a/2/J
        def BB(y):
            R=rot(y[3:]);return [f@R for f in basis(X@R.T+q0+l*np.asarray(y[:3]))]
        E=np.eye(5);e=.02
        st={}
        def S(*k):
            if k not in st:st[k]=BB(np.array(k,float)*e)
            return st[k]
        z0=(0,)*5
        def d1(j,w): # 6th order central difference: fields are smooth, step .02
            v=lambda m:S(*[m*(i==j) for i in range(5)])[w];return (45*(v(1)-v(-1))-9*(v(2)-v(-2))+(v(3)-v(-3)))/60/e
        def d2(i,j,w):
            if i==j:
                v=lambda m:S(*[m*(q==j) for q in range(5)])[w];return (270*(v(1)+v(-1))-27*(v(2)+v(-2))+2*(v(3)+v(-3))-490*v(0))/180/e**2
            v=lambda s,t:S(*[s*(q==i)+t*(q==j) for q in range(5)])[w]
            f=lambda m:(v(m,m)-v(m,-m)-v(-m,m)+v(-m,-m))/4/(m*e)**2;return (15*f(1)-6*f(2)+f(3))/10
        F0=S(*z0);F1=[[d1(j,w) for j in range(5)] for w in range(3)];F2=[[[d2(min(i,j),max(i,j),w) for j in range(5)] for i in range(5)] for w in range(3)]
        dot=lambda A,B:float((W[:,None]*A*B).sum());Mz=Br/mu0;c=chi/mu0
        # balance: grad W_y + M Om^2 d l =0, grad W_z = M g l, grad W_e2 = 0 with W = frozen + recoil
        def parts(al,b):
            B0=al*F0[0]+b*F0[1];B1=[al*F1[0][j]+b*F1[1][j] for j in range(5)];return B0,B1
        def gr(al,b):
            B0,B1=parts(al,b);return np.array([Mz*float((W*B1[j][:,2]).sum())+c*dot(B0,B1[j]) for j in range(5)])
        b=M*g/(p*d*d);al=b*(h*h+3*D-d*d/3)
        for _ in range(60):
            r=gr(al,b);res=np.array([r[2]-M*g*l,r[4]]);s=1e-6
            Jc=np.array([(gr(al+s*abs(b),b)-r)[[2,4]]/(s*abs(b)),(gr(al,b*(1+s))-r)[[2,4]]/(s*b)]).T;dx=np.linalg.solve(Jc,-res);al+=dx[0];b+=dx[1]
            if abs(dx[1]/b)<1e-14:break
        r=gr(al,b);Om2=-r[1]/(M*d*l);o.ok=Om2>0 and abs(r[2]/(M*g*l)-1)<1e-9 and b>0
        if not o.ok:return
        Om=np.sqrt(Om2);U=M*Om2*J;o.b,o.al,o.Om,o.U=b,al,Om,U;o.res=[float(x) for x in (r[0]/U,(r[2]-M*g*l)/U,r[3]/U,r[4]/U)]
        B0,B1=parts(al,b);beta=M*Om2*l/p;Bi=beta*F0[2];Bi1=[beta*F1[2][j] for j in range(5)]
        H=np.array([[Mz*float((W*(al*F2[0][i][j]+b*F2[1][i][j])[:,2]).sum())+c*(dot(B1[i],B1[j])+dot(B0,al*F2[0][i][j]+b*F2[1][i][j])) for j in range(5)] for i in range(5)])/U
        f=np.array([Mz*float((W*Bi1[j][:,2]).sum())+c*(dot(B1[j],Bi)+dot(B0,Bi1[j])) for j in range(5)])/U
        ka=o.ka;kin=np.diag([1,1,0,1-ka,1-ka]);G=np.zeros((5,5));G[0,1]=2;G[1,0]=-2;G[3,4]=2-ka;G[4,3]=ka-2
        o.Ay=H+kin;o.G=G;o.f=f
        T=B1+[Bi];o.G1=np.array([[dot(x,y) for y in T] for x in T])*c/U
        # eddy matrix for (y', i')
        tq,tw=np.polynomial.legendre.leggauss(8);tq=(tq+1)/2;tw=tw/2;sv=X.copy();As=[0]*6
        for t,w in zip(tq,tw):
            Xt=t*sv;b0=lambda y:[ff@rot(y[3:]) for ff in basis(Xt@rot(y[3:]).T+q0+l*np.asarray(y[:3]))]
            for j in range(5):
                v=[b0(m*e*E[j]) for m in(1,-1,2,-2,3,-3)];dv=[(45*(v[0][q]-v[1][q])-9*(v[2][q]-v[3][q])+(v[4][q]-v[5][q]))/60/e for q in range(2)]
                As[j]=As[j]+w*t*np.cross(al*dv[0]+b*dv[1],sv)
            As[5]=As[5]+w*t*np.cross(beta*b0(np.zeros(5))[2],sv)
        Y=sv/a;pw=lambda c_,n_:c_**n_ if n_>=0 else 0*c_;gs=[]
        for i,j,m in itertools.product(range(6),repeat=3):
            if 0<i+j+m<=5:gs.append(np.stack([i*pw(Y[:,0],i-1)*Y[:,1]**j*Y[:,2]**m,j*Y[:,0]**i*pw(Y[:,1],j-1)*Y[:,2]**m,m*Y[:,0]**i*Y[:,1]**j*pw(Y[:,2],m-1)],1))
        sw=np.sqrt(W)[:,None];Gm=np.array([(sw*x).ravel() for x in gs]).T;Am=np.array([(sw*x).ravel() for x in As]).T;Am=Am-Gm@np.linalg.lstsq(Gm,Am,rcond=None)[0];o.D=sig*Am.T@Am*Om/U
        o.rev=b*(h+L/2)*(d+a)**2;o.dem=Br*(.5+.5*(1-L/np.sqrt(L*L+a*a)))
    def system(o):
        A=np.zeros((11,11));A[:5,5:10]=np.eye(5);A[5:10,:5]=o.Ay;A[5:10,5:10]=o.G;A[5:10,10]=o.f;B=np.zeros((11,1));B[10]=1
        g1=sqrtm(o.G1);g2=sqrtm(o.D);y1=sqrtm(o.G1[:5,:5]);y2=sqrtm(o.D[:5,:5]);E1=np.zeros((11,5));E1[5:10]=y1;E2=np.zeros((11,5));E2[5:10]=y2
        C1=np.zeros((6,11));C1[:,:5]=g1[:,:5];C1[:,10]=g1[:,5];C2=np.zeros((6,11));C2[:,5:10]=g2[:,:5];D2=g2[:,5:]
        return A,B,E1,E2,C1,C2,D2
def synth(s,gam,lam,rho_=1e-10):
    A,B,E1,E2,C1,C2,D2=s;C=np.vstack([C1,np.sqrt(lam)*C2]);DD=np.vstack([np.zeros((6,1)),np.sqrt(lam)*D2]);E=np.hstack([E1,E2/np.sqrt(lam)])
    R=np.diag([float((DD.T@DD)[0,0])+rho_]+[-gam**2]*10);S=np.hstack([C.T@DD,np.zeros((11,10))])
    try:P=care(A,np.hstack([B,E]),C.T@C+1e-9*np.eye(11),R,s=S)
    except Exception:return None
    P=(P+P.T)/2
    if np.linalg.eigvalsh(P).min()<=0:return None
    K=(B.T@P+DD.T@C)/R[0,0]
    if eigvals(A-B@K).real.max()>=0:return None
    return K,P
def best(o):
    s=o.system();r=(1e9,None,None)
    for lam in 10.**np.arange(-3,3.1,.5):
        hi=1e4
        if synth(s,hi,lam) is None:continue
        lo=1e-3
        for _ in range(28):
            m=(lo*hi)**.5
            if synth(s,m,lam) is None:lo=m
            else:hi=m
        if hi<r[0]:r=(hi,lam,None)
    if r[1] is None:return r
    q=synth(s,r[0]*1.1,r[1]);return r[0],r[1],q and q[0]
def rec(LA,DA,HA):
    o=Orbit(LA,DA,HA)
    if not o.ok:return dict(LA=LA,DA=DA,HA=HA,gamma=None)
    gm,lam,K=best(o);A,B=o.system()[:2]
    return dict(LA=LA,DA=DA,HA=HA,gamma=gm,lam=lam,Om=o.Om,a=o.a,d=o.d,h=o.h,rev=o.rev,dem=o.dem,total=o.rev+o.dem,head=Hc-o.rev-o.dem,g1=float(np.linalg.norm(o.G1[:5,:5],2)),d5=float(np.linalg.norm(o.D[:5,:5],2)),di=float(o.D[5,5]),res=max(map(abs,o.res)),decay=None if K is None else float(-eigvals(A-B@K).real.max()),K=None if K is None else K.ravel().tolist())
if __name__=='__main__':
    if sys.argv[1]=='one':print(json.dumps(rec(*map(float,sys.argv[2:5]))))
    else:
        s,n=map(int,sys.argv[2:4]);pts=list(itertools.product([.5,.75,1,1.25,1.5,1.75,2,2.5],[.3,.5,.75,1,1.5,2,3],[.4,.7,1,1.5,2,3]))
        for q in pts[s::n]:print('SCAN',json.dumps(rec(*q)),flush=True)

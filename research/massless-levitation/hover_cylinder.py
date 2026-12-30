"""Hover of a solid N42 cylinder of height sqrt(3) times its radius (isotropic second moments), same mass as the ball;
force and couple are volume integrals over the body, no dipole approximation.
Based on hover_control.py: six-coordinate hover of an N42 ball in the coil devices with sampled output feedback.
A uniformly magnetized ball in a field of outer sources feels exactly the force and couple of a point dipole at its centre
(mean value property of harmonic functions), so the nonlinear model below uses the full Biot-Savart field at the centre.
Measured: position and direction of the moment, with noise. Sampling 1 ms, one sample of delay, integral action, current limits."""
import numpy as np, json, sys
from scipy.linalg import solve_discrete_are, expm
from scipy.optimize import fsolve
MU0=4e-7*np.pi;MU=1e-7;g0=9.80665;RHO=7500.;MAG=1.315/MU0;D=np.deg2rad;m=int(sys.argv[2]) if len(sys.argv)>2 else 1
def seg(p):p=np.vstack([p,p[:1]]);return .5*(p[1:]+p[:-1]),p[1:]-p[:-1]
def sector(ri,ro,a,b,z,n,k):
    f=np.linspace(a,b,n);r=np.linspace(ro,ri,k);c=lambda R,F:np.c_[R*np.cos(F),R*np.sin(F),np.full(np.broadcast(R,F).shape,z)]
    return seg(np.vstack([c(ro*np.ones(n),f),c(r,b*np.ones(k))[1:],c(ri*np.ones(n),f[::-1])[1:],c(r[::-1],a*np.ones(k))[1:-1]]))
def loop(R,d,ax,n=240):
    f=np.linspace(0,2*np.pi,n*m,endpoint=False);p=np.c_[R*np.cos(f),R*np.sin(f),0*f+d];return seg(np.roll(p,{'z':0,'x':1,'y':2}[ax],axis=1))
def comb(*L):return np.vstack([s[0] for _,s in L]),np.vstack([w*s[1] for w,s in L])
w=D(16.);S=lambda c,n=28:sector(.182,.228,c-w,c+w,0.,n*m,10*m)
trX=comb((84,S(np.pi)),(-84,S(0.)));trY=comb((84,S(np.pi/2)),(-84,S(-np.pi/2)))
P=sector(.235,.300,D(-60),D(120),.075,90*m,12*m);Q=sector(.235,.300,D(-240),D(-60),-.075,90*m,12*m)
full=lambda N:comb((N,loop(.2675,.075,'z')),(-N,loop(.2675,-.075,'z')));h=.2/2**.5/2;hg=.17/2**.5/2
uni=lambda R,a,ax:comb((1,loop(R,a,ax)),(1,loop(R,-a,ax)))
DEV=dict(A=(comb((392,P),(-392,Q)),trX,trY,.05,3.),B=(comb((1,loop(.12,.04,'z')),(-1,loop(.12,-.04,'z'))),uni(.11,.03,'x'),uni(.11,.03,'y'),.03,None),
  CD=(full(392),trX,trY,.05,3.),E=(full(960),trX,trY,.05,3.),N=(comb((1,loop(.17,hg,'z')),(-1,loop(.17,-hg,'z'))),uni(.2,h,'x'),uni(.2,h,'y'),(.5/RHO*3/4/np.pi)**(1/3),None))
nm=sys.argv[1];sys.argv=(sys.argv+['0','0.5'])[:max(5,len(sys.argv))] if len(sys.argv)<5 else sys.argv;d0,a1,a2,r,lim=DEV[nm];lim=float(sys.argv[3]) if len(sys.argv)>3 and lim else lim;C=[d0,a1,a2];off=np.cumsum([0]+[len(c[0]) for c in C]);q=np.vstack([c[0] for c in C]);dl=np.vstack([c[1] for c in C])
Mb=RHO*4/3*np.pi*r**3;mom=MAG*4/3*np.pi*r**3;J=.4*Mb*r*r
def BG(x):                                         # field (3,3coils) and gradient dB_i/dx_j (3,3,3coils), per ampere
    R=x-q;n2=(R*R).sum(1);n=np.sqrt(n2);c=np.cross(dl,R);b=MU*c/(n2*n)[:,None]
    G=-3*b[:,:,None]*(R/n2[:,None])[:,None,:];k=MU/(n2*n)
    e=np.zeros((len(q),3,3));e[:,0,1]=-dl[:,2];e[:,0,2]=dl[:,1];e[:,1,0]=dl[:,2];e[:,1,2]=-dl[:,0];e[:,2,0]=-dl[:,1];e[:,2,1]=dl[:,0];G+=k[:,None,None]*e
    return np.add.reduceat(b,off[:-1],0).T,np.moveaxis(np.add.reduceat(G,off[:-1],0),0,2)
S0=BG(np.zeros(3))[1][:,:,0];ev,V=np.linalg.eigh((S0+S0.T)/2);k=np.abs(ev).argmax();p=V[:,k];up=np.sign(ev[k])*p;delta=.1*r;z0=delta*np.sign(ev[k])*p
e1=V[:,(k+1)%3];e2=V[:,(k+2)%3];I0=Mb*g0/(mom*abs(ev[k]))
RC=r*(4/(3*3**.5))**(1/3);HC=3**.5*RC;J=Mb*RC*RC/2
gz,wz=np.polynomial.legendre.leggauss(2+m);gr,wr=np.polynomial.legendre.leggauss(2+m);nf=6+2*m;pf=2*np.pi*np.arange(nf)/nf
ND=np.array([[a_*np.cos(f),a_*np.sin(f),c*HC/2] for c in gz for a_ in RC*np.sqrt((gr+1)/2) for f in pf]);WN=np.array([u_*v_/4/nf for u_ in wz for v_ in wr for f in pf])
def BGn(X):
    R=X[:,None,:]-q[None];n2=(R*R).sum(2);n=np.sqrt(n2);dx,dy,dz=dl.T;c=np.stack([dy*R[...,2]-dz*R[...,1],dz*R[...,0]-dx*R[...,2],dx*R[...,1]-dy*R[...,0]],2);k=MU/(n2*n);b=c*k[...,None]
    Bk=np.add.reduceat(b,off[:-1],1);G=np.empty((len(X),3,3,3));e=[[0*dx,-dz,dy],[dz,0*dx,-dx],[-dy,dx,0*dx]]
    for i in range(3):
        for j in range(3):G[:,:,i,j]=np.add.reduceat(-3*b[...,i]*R[...,j]/n2+k*e[i][j],off[:-1],1)
    return Bk,G
def wrench(x,u,I,s=1.):
    a=np.cross(u,[1.,0,0] if abs(u[0])<.9 else [0,1.,0]);a/=np.linalg.norm(a);b=np.cross(u,a);Rn=ND@np.stack([a,b,u]);Bk,G=BGn(x+Rn)
    B=np.einsum('nki,k->ni',Bk,I);F=np.einsum('nkij,k,i->nj',G,I,u)
    return s*mom*(WN@F)-Mb*g0*up,s*mom*(np.cross(u,WN@B)+WN@np.cross(Rn,F))
unit=lambda a,b:(lambda v:v/np.linalg.norm(v))(p+a*e1+b*e2)
def eq(y):
    F,T=wrench(z0+y[0]*r*e1+y[1]*r*e2,unit(y[2],y[3]),np.array([I0*y[4],0,0]));return [F@e1/(Mb*g0),F@e2/(Mb*g0),F@up/(Mb*g0),T@e1/(Mb*g0*r),T@e2/(Mb*g0*r)]
y=fsolve(eq,[0,0,0,0,1],xtol=1e-13);x0=z0+y[0]*r*e1+y[1]*r*e2;u0=unit(y[2],y[3]);Ie=np.array([I0*y[4],0,0]);res=np.abs(eq(y)).max()
t1=np.cross(u0,np.cross(e1,u0));t1/=np.linalg.norm(t1);t2=np.cross(u0,t1);E=np.stack([t1,t2])        # tilt frame
def acc(X,I,s=1.):
    x,v,a,o=X[:3],X[3:6],X[6:8],X[8:10];u=u0+a@E;u/=np.linalg.norm(u);F,T=wrench(x0+x,u,I,s);om=T/J;return np.r_[v,F/Mb,o,(np.cross(om,u)@E.T)]
A=np.zeros((10,10));Bm=np.zeros((10,3))
for i in range(10):
    e=np.zeros(10);e[i]=1e-6;A[:,i]=(acc(e,Ie)-acc(-e,Ie))/2e-6
for j in range(3):
    e=np.zeros(3);e[j]=1e-3*Ie[0];Bm[:,j]=(acc(np.zeros(10),Ie+e)-acc(np.zeros(10),Ie-e))/(2e-3*Ie[0])
open_=np.linalg.eigvals(A);dt=1e-3;Z=expm(np.block([[A,Bm],[np.zeros((3,13))]])*dt);Ad,Bd=Z[:10,:10],Z[:10,10:]
ctr=np.linalg.svd(np.hstack([np.linalg.matrix_power(A/10,i)@(Bm*Ie[0]) for i in range(10)]),compute_uv=False)
# augmented: state, previous input (delay), integral of position
n=10;Aa=np.zeros((16,16));Aa[:n,:n]=Ad;Aa[:n,n:13]=Bd;Aa[13:,13:]=np.eye(3);Aa[13:,:3]=dt*np.eye(3);Ba=np.zeros((16,3));Ba[n:13]=np.eye(3)
al=lim or .05*Ie[0];Qc=np.diag([1/2e-3**2]*3+[1/4e-2**2]*3+[1/.03**2]*2+[1/.6**2]*2+[0]*3+[1/2e-4**2]*3);Rc=np.diag([1/(.03*Ie[0])**2,1/(.3*al)**2,1/(.3*al)**2])
X_=solve_discrete_are(Aa,Ba,Qc,Rc);K=np.linalg.solve(Rc+Ba.T@X_@Ba,Ba.T@X_@Aa)
H=np.zeros((5,10));H[:3,:3]=np.eye(3);H[3:,6:8]=np.eye(2);W=np.diag([0]*3+[(2e-3)**2]*3+[0]*2+[(2e-2)**2]*2)+1e-14*np.eye(10);sx,sa=1e-5,1e-4;Vn=np.diag([sx**2]*3+[sa**2]*2)
Y_=solve_discrete_are(Ad.T,H.T,W,Vn);L=Y_@H.T@np.linalg.inv(H@Y_@H.T+Vn)
AK=Aa-Ba@K;rho=float(np.abs(np.linalg.eigvals(AK)).max());rhoL=float(np.abs(np.linalg.eigvals(Ad-Ad@L@H)).max())
def run(amp,sc=1.,T=6.,push=0.,seed=0):
    R=np.random.default_rng(seed);x=x0+amp*(e1+e2+up)/3**.5;v=np.zeros(3);u=u0+amp/r*.1*(t1-t2);u/=np.linalg.norm(u);o=np.zeros(3);xh=np.zeros(10);xi=np.zeros(3);uc=np.zeros(3);pk=np.zeros(3);tr=[]
    f=lambda x,v,u,o,I,t:(v,(lambda w:w[0])(wrench(x,u,I,sc))/Mb+(push*g0*e1 if 4<t<4.2 else 0),np.cross(o,u),wrench(x,u,I,sc)[1]/J)
    for i in range(int(T/dt)):
        yv=np.r_[x-x0,E@(u-u0)]+np.r_[R.normal(0,sx,3),R.normal(0,sa,2)];xh=xh+L@(yv-H@xh)
        new=-K@np.r_[xh,uc,xi];new[0]=np.clip(new[0],-.5*Ie[0],.5*Ie[0])
        if lim:new[1:]=np.clip(new[1:],-lim,lim)
        I=Ie+uc;pk=np.maximum(pk,np.abs(uc));h_=dt/2;t=i*dt
        for _ in range(2):                                       # RK2 with two substeps
            a=f(x,v,u,o,I,t);b=f(x+h_/2*a[0],v+h_/2*a[1],u+h_/2*a[2],o+h_/2*a[3],I,t);x,v,u,o=x+h_*b[0],v+h_*b[1],u+h_*b[2],o+h_*b[3];u/=np.linalg.norm(u)
        xi=xi+dt*xh[:3];xh=Ad@xh+Bd@uc;uc=new
        dist=np.linalg.norm(x-x0)
        if i%10==0:tr.append([dist*1e3,float(np.degrees(np.arccos(np.clip(u@u0,-1,1))))])
        if dist>.4*r+.01 or u@u0<.7:return dict(ok=False,t=t)
    tr=np.array(tr);return dict(ok=True,peak=pk.tolist(),final_mm=float(tr[-100:,0].mean()),final_deg=float(tr[-100:,1].mean()),max_mm=float(tr[:,0].max()),trace=[round(float(z),4) for z in tr[::4,0]])
out=dict(trim_limit=lim,refine=m,device=nm,mass=Mb,I_eq=float(Ie[0]),offset_mm=delta*1e3,eq_residual=float(res),open_loop=float(open_.real.max()),ctrl_min_sv=float(ctr[-1]/ctr[0]),rho_control=rho,rho_filter=rhoL)
out['shape']=dict(R_mm=RC*1e3,H_mm=HC*1e3,nodes=len(ND))
c0=BG(x0);Fd=mom*(c0[1]@Ie).T@u0;out['lift_ratio_to_dipole']=float((wrench(x0,u0,Ie)[0]+Mb*g0*up)@up/(Fd@up))
out['runs']={};out['remanence']={}
for a in [float(z) for z in sys.argv[4].split(',')]:
    for b in([float(z) for z in sys.argv[5].split(',')] if len(sys.argv)>5 else (0,.02,.05)):
        w_=run(a*1e-3,push=b);w_.pop('trace',None);out['runs'][f'{a}/{b}']=w_
        if not w_['ok']:break
print(json.dumps(out,indent=1))

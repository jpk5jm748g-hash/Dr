"""Payload of ordinary matter in each coil device: gradient that balances the weight of an N42 body
element by element, residual acceleration inside the body, and the diamagnetic share for water and graphite.
All fields are Biot-Savart fields of the stated windings. SI units."""
import numpy as np, json, sys, base64
from scipy.special import ellipk, ellipe
m=int(sys.argv[1]);MU0=4e-7*np.pi;MU=1e-7;g0=9.80665;RHO=7500.;BR=1.315;MAG=BR/MU0
D=np.deg2rad
def loop(x,R,z0):                                   # coaxial loop, unit current, exact
    r=np.hypot(x[:,0],x[:,1])+1e-12;z=x[:,2]-z0;a=(R+r)**2+z*z;b=(R-r)**2+z*z;k=4*R*r/a;K,E=ellipk(k),ellipe(k);c=MU0/(2*np.pi*np.sqrt(a))
    bz=c*(K+E*(R*R-r*r-z*z)/b);br=c*z/r*(-K+E*(R*R+r*r+z*z)/b)
    return np.c_[br*x[:,0]/r,br*x[:,1]/r,bz]
def seg(p):
    p=np.vstack([p,p[:1]]);return .5*(p[1:]+p[:-1]),p[1:]-p[:-1]
def sector(ri,ro,a,b,z,n,k):
    f=np.linspace(a,b,n);r=np.linspace(ro,ri,k);c=lambda R,F:np.c_[R*np.cos(F),R*np.sin(F),np.full(np.broadcast(R,F).shape,z)]
    return seg(np.vstack([c(ro*np.ones(n),f),c(r,b*np.ones(k))[1:],c(ri*np.ones(n),f[::-1])[1:],c(r[::-1],a*np.ones(k))[1:-1]]))
def bs(x,s):
    out=np.zeros_like(x);q,d=s
    for i in range(0,len(x),400):
        R=x[i:i+400,None]-q[None];r=np.linalg.norm(R,axis=2);out[i:i+400]=MU*(np.cross(d[None],R)/r[...,None]**3).sum(1)
    return out
pair=lambda R,a:lambda x:loop(x,R,a)-loop(x,R,-a)
P=sector(.235,.300,D(-60),D(120),.075,112*m,24*m);Q=sector(.235,.300,D(-240),D(-60),-.075,112*m,24*m)
sect=lambda x:bs(x,P)-bs(x,Q)
off=17*(np.arange(31)-15)/1500        # turn pitch of the packs
def AH(x):
    B=np.zeros_like(x)
    for dr in off:
        for dz in off:B+=219.267*loop(x,1.10+dr,.88+dz)+59.678*loop(x,1.10+dr,-.88+dz)     # both physical currents positive
    return B
def grad(F,x,h):
    return np.stack([(F(x+h*e)-F(x-h*e))/(2*h) for e in np.eye(3)],2)       # dB_i/dx_j
def ball(c,r,n):
    u=np.linspace(-r,r,n);X=np.array(np.meshgrid(u,u,u,indexing='ij')).reshape(3,-1).T;return X[(X**2).sum(1)<=r*r]+c
b64=lambda a:base64.b64encode(np.asarray(a,np.float16).tobytes()).decode()
DEV=[('A_annular_sectors',sect,392*22.,.05,.14),('B_orthogonal_loops',pair(.12,.04),None,.03,.09),
     ('CD_full_drive_rings',pair(.2675,.075),392*22.,.05,.14),('E_full_drive_rings',pair(.2675,.075),960*14.1,.05,.14),
     ('nine_channel',pair(.17,.17/np.sqrt(2)/2),None,(0.5/RHO*3/4/np.pi)**(1/3),.05)]
res=dict(refine=m,G_star=RHO*g0/MAG)
for nm,F,NI,r,bore in DEV:
    S=grad(F,np.zeros((1,3)),1e-4)[0];S0=S;w,V=np.linalg.eigh((S+S.T)/2);k=np.abs(w).argmax();p=V[:,k]
    X=ball(0,r,8*m+5);J=grad(F,X,1e-4)@p;up=S@p/np.linalg.norm(S@p);need=RHO*g0/(MAG*np.mean(J@up))      # ampere-turns, unit field per A-turn
    A=MAG*need*J/RHO-g0*up;e=np.linalg.norm(A,axis=1)
    tq=np.cross(MAG*p,need*F(X))
    d=dict(S=S.tolist(),axis=p.tolist(),up=up.tolist(),per_AT=float(np.linalg.norm(S@p)),ampere_turns_N42=float(need),rated=NI,payload_radius=float(r),payload_mass=float(RHO*4/3*np.pi*r**3),
        rms_residual=float(np.sqrt((e**2).mean())),max_residual=float(e.max()),mean_vec=float(np.linalg.norm(A.mean(0))),max_couple=float(np.linalg.norm(tq,axis=1).max()),net_couple=float(np.linalg.norm(tq.mean(0))))
    h=2e-3;Fz=lambda s:np.mean((grad(F,X+s*up,1e-4)@p)@up)*MAG*need/RHO;d['stiffness_per_kg']=float(-(Fz(h)-Fz(-h))/(2*h))
    use=NI or need;Y=ball(0,bore,16*m+9);B=F(Y)*use;GB=2*np.einsum('ni,nij->nj',B,grad(F,Y,1e-4)*use);t=np.linalg.norm(GB,axis=1)/(2*MU0*g0)
    d['max_share_water']=float(9.05e-9*t.max());d['max_share_graphite']=float(4e-4/2200*t.max());d['maxB_bore']=float(np.linalg.norm(B,axis=1).max())
    # maps in the plane spanned by p and up (or p and a normal)
    q=np.cross(up,[0,1.,0]) if abs(up[1])<.9 else np.cross(up,[1.,0,0]);q/=np.linalg.norm(q)
    n=41;u=np.linspace(-r,r,n);U,W=np.meshgrid(u,u);Z=U.reshape(-1,1)*q+W.reshape(-1,1)*up;E=MAG*need*(grad(F,Z,1e-4)@p)/RHO-g0*up
    d['map_residual']=b64((np.linalg.norm(E,axis=1)/g0).reshape(n,n));res[nm]=d
# ten-tonne device: static part of the field, the magnet at z=0.25 m
a=.5964668193;c=np.array([0,0,.25]);n=12*m+1
gr,wr=np.polynomial.legendre.leggauss(6*m);gz,wz=np.polynomial.legendre.leggauss(8*m);R=a*np.sqrt((gr+1)/2);Zz=a*gz
X=np.array([[ri,0,zi+.25] for ri in R for zi in Zz]);WW=np.array([x*y for x in wr for y in wz]);WW/=WW.sum()
J=grad(AH,X,1e-3)[:,:,2];s=np.sign((WW*J[:,2]).sum());f=MAG*s*J/RHO
u=np.linspace(-a,a,41);U,W=np.meshgrid(u,u);Z=np.c_[np.abs(U).ravel()+1e-9,0*U.ravel(),W.ravel()+.25];E=MAG*s*grad(AH,Z,1e-3)[:,:,2]/RHO-np.array([0,0,g0])
A=f-np.array([0,0,g0]);e=np.linalg.norm(A,axis=1)
res['ten_tonne']=dict(mean_gradient=float(s*(WW*J[:,2]).sum()),mean_acc=float((WW*f[:,2]).sum()),force=float(1e4*(WW*f[:,2]).sum()),rms_residual=float(np.sqrt((WW*e**2).sum())),max_residual=float(np.linalg.norm(E,axis=1).max()),min_residual=float(e.min()),map_residual=b64((np.linalg.norm(E,axis=1)/g0).reshape(41,41)),
   map_vertical=b64(((E[:,2])/g0).reshape(41,41)))
B=AH(X);GB=2*np.einsum('ni,nij->nj',B,grad(AH,X,1e-3));t=np.linalg.norm(GB,axis=1)/(2*MU0*g0);res['ten_tonne'].update(max_share_water=float(9.05e-9*t.max()),max_share_graphite=float(4e-4/2200*t.max()))
# diamagnetic bound: smallest mean square residual gradient, 3 mu0 g^2/(2|chi_m|B^2), checked on the axis of a solenoid
def sol(x,NI=1.):return sum(loop(x,.03,z) for z in np.linspace(-.1,.1,81*m))/(81*m)
z=np.linspace(.05,.14,300);x=np.c_[0*z,0*z,z];bz=sol(x)[:,2];db=np.gradient(bz,z);chi=9.05e-9;k=z[np.abs(bz*db).argmax()];x0=np.array([[0,0,k]])
b=sol(x0)[0,2];G=grad(sol,x0,1e-4)[0];I=np.sqrt(MU0*g0/(chi*abs(b*G[2,2])));h=1e-3
def acc(x):
    Bv=sol(x)*I;return -chi/MU0*np.einsum('ni,nij->nj',Bv,grad(sol,x,1e-4)*I)
T=np.stack([(acc(x0+h*e)-acc(x0-h*e))[0]/(2*h) for e in np.eye(3)],1)
res['water']=dict(B=float(abs(b*I)),BdB=float(abs(b*G[2,2])*I*I),trace=float(np.trace(T)),bound=float(-1.5*MU0*g0**2/(chi*(b*I)**2)),acc=acc(x0)[0].tolist(),tensor=T.tolist())
print(json.dumps(res,indent=1))

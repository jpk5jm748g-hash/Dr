"""Forces that a real N42 magnet adds on the rotating orbits of Sections 28.18 and 28.40.
Units of the book: length sqrt(J), force M Omega^2 sqrt(J), torque M Omega^2 J.
usage: material_force.py NR NPHI NZ
Recoil: magnetization chi B/mu0 (upper bound for every passive law with static susceptibility chi).
Eddy: resistance-limited currents, J = -sigma dA/dt with the best polynomial gauge (upper bound for the dissipation matrix)."""
import sys,json,numpy as np
NR,NP,NZ=map(int,sys.argv[1:4]);mu0=1.257e-6;Br=1.315;rho=7500.;g=9.80665;chi=.05;sig=1/1.8e-6
gr,wr=np.polynomial.legendre.leggauss(NR);gz,wz=np.polynomial.legendre.leggauss(NZ)
def field(P,al,b):                                   # co-rotating frame, Q=diag(1,-1): Psi=-(al-b z^2+b r^2/6)(x^2-y^2)/2, B=-grad Psi
    x,y,z=P.T;q=x*x-y*y;s=al-b*z*z+b*(x*x+y*y)/6
    return np.stack([s*x+b*x*q/6,-s*y+b*y*q/6,-b*z*q],1)
def rot(e):                                          # director tilt: n=(e1,e2,..), minimal rotation taking ez to n
    n=np.array([e[0],e[1],np.sqrt(1-e@e)]);v=np.cross([0,0,1.],n);K=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]]);return np.eye(3)+K+K@K/(1+n[2])
out={}
for nm,k,u,v,La in(('28.18',1/7,1/16,20.,2.),('28.40',-1/7,.19,24.5,1.5)):
    V=1e4/rho;a=(V/np.pi/La)**(1/3);L=La*a;J=(3*a*a+L*L)/12;D=(L*L-3*a*a)/12;M=1e4;p=Br/mu0*V
    d=np.sqrt(u*J);h=np.sqrt(v*J);Om=np.sqrt(2*g*h/(u*J));b=M*Om**2/(2*p*h);al=b*(h*h+3*D-d*d/3);l=np.sqrt(J);F0=M*Om**2*l
    r=a*(gr+1)/2;ph=2*np.pi*(np.arange(NP)+.5)/NP;z=L/2*gz
    X=np.array([(ri*np.cos(t),ri*np.sin(t),zi) for ri in r for t in ph for zi in z]);W=np.array([wi*a/2*ri*2*np.pi/NP*wj*L/2 for ri,wi in zip(r,wr) for t in ph for wj in wz])
    q0=np.array([0,d,-h])
    def Bb(y):R=rot(y[3:]);return field(X@R.T+q0+l*y[:3],al,b)@R      # body axes
    I=lambda f,g_:float((W[:,None]*f*g_).sum());eps=2e-3;E=np.eye(5);B0=Bb(np.zeros(5));Bp=[Bb(eps*e) for e in E];Bm=[Bb(-eps*e) for e in E]
    dB=[(p_-m)/2/eps for p_,m in zip(Bp,Bm)]
    ene=lambda y:(lambda f:I(f,f))(Bb(y));e0=I(B0,B0)
    G=np.array([[I(f,g_) for g_ in dB] for f in dB]);S=np.zeros((5,5))
    for i in range(5):
        for j in range(i,5):S[i,j]=S[j,i]=(ene(eps*(E[i]+E[j]))-ene(eps*(E[i]-E[j]))-ene(eps*(E[j]-E[i]))+ene(-eps*(E[i]+E[j])))/(4*eps**2)/2
    U=M*Om**2*J;rec=chi/mu0/U
    Mz=Br/mu0;C=lambda y:Mz*float((W*Bb(y)[:,2]).sum());F=[(C(eps*e)-C(-eps*e))/2/eps for e in E]   # check: frozen forces on the orbit
    # eddy: A in body frame; A for unit motion and for slip spin, Poincare gauge minus best gradient (polynomials up to degree 6)
    tq,tw=np.polynomial.legendre.leggauss(8);tq=(tq+1)/2;tw=tw/2
    def Apo(fun):return sum(w*t*np.cross(fun(t*X),X) for t,w in zip(tq,tw))
    def Bat(y,P):R=rot(y[3:]);return field(P@R.T+q0+l*y[:3],al,b)@R
    As=[Apo(lambda P,e=e:(Bat(eps*e,P)-Bat(-eps*e,P))/2/eps) for e in E]
    def spin(P):
        c,s=np.cos(eps),np.sin(eps);R=np.array([[c,-s,0],[s,c,0],[0,0,1.]]);f=lambda R:field(P@R.T+q0,al,b)@R;return (f(R)-f(R.T))/2/eps
    As.append(Apo(spin));mon=[(i,j,m) for i in range(7) for j in range(7) for m in range(7) if 0<i+j+m<=6];Y=X/a;gs=[]
    pw=lambda c,n:c**n if n>=0 else 0*c
    for i,j,m in mon:gs.append(np.stack([i*pw(Y[:,0],i-1)*Y[:,1]**j*Y[:,2]**m,j*Y[:,0]**i*pw(Y[:,1],j-1)*Y[:,2]**m,m*Y[:,0]**i*Y[:,1]**j*pw(Y[:,2],m-1)],1))
    sw=np.sqrt(W)[:,None];Gm=np.array([(sw*x).ravel() for x in gs]).T;Am=np.array([(sw*x).ravel() for x in As]).T
    Am-=Gm@np.linalg.lstsq(Gm,Am,rcond=None)[0];Dd=sig*Am.T@Am*Om/U
    n2=lambda m:float(np.linalg.norm(m,2));face=np.abs(B0[:,2]).max()
    out[nm]=dict(a=a,Omega=Om,b=b,alpha=al,frozen_force_units=[f/U for f in F],expected_force_units=[0,-M*Om**2*d*l/U,M*g*l/U,0,0],
        recoil_gram=n2(G)*rec,recoil_hessian=n2(S)*rec,recoil_bound=(n2(G)+n2(S-G))*rec,recoil_orbit_force=float(np.linalg.norm([(ene(eps*e)-ene(-eps*e))/4/eps for e in E]))*rec,
        recoil_hessian_matrix=(S*rec).tolist(),eddy_5=n2(Dd[:5,:5]),eddy_spin=float(Dd[5,5]),eddy_all=n2(Dd),eddy_eig=np.linalg.eigvalsh(Dd).tolist(),max_reverse_Bz=float(-B0[:,2].min()),Pi=mu0*sig*Om*a*a)
print(json.dumps(out,indent=1))

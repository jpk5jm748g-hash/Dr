"""Annual energy of three devices at arbitrary positions inside a circular site, one common local controller (D,I) or one per device.
Same device, accounting and limits as wave-array-3. Floating-point optimum (grid + random refinement), not an interval enclosure."""
import sys,json,time,numpy as np,capytaine as cpt,hydro3 as H,ring
g,rho,h=9.81,1025.,25.
cnt=np.array([[279,4321,891,0,0],[197,3258,1460,108,0],[102,1733,914,220,26],[32,615,327,103,13],[2,190,118,32,19],[0,97,21,8,8],[0,16,2,0,2]]); tot=17225
Ts=[4.5,5.5,6.5,7.5,8.5,9.5,10.5]; HG=np.array([.25,1,2,3,4]); M=np.array([113809.,24589.]); K=np.array([947685.,2066974.]); Yst=.175; NH=72
def body(pos,N):
    V=[];F=[];ids=[];o=0;b=0
    for c in pos:
        for v,f,k in H.device(0.,N): F.append(H.orient(v,f,k,0.)+o);V.append(v+np.array([c[0],c[1],0.]));ids+=[b]*len(f);o+=len(v);b+=1
    ids=np.array(ids); return cpt.FloatingBody(mesh=cpt.Mesh(vertices=np.vstack(V),faces=np.vstack(F)),dofs={'b%d'%i:np.stack([0*ids,0*ids,(ids==i)*1.],1) for i in range(b)},name='a'),b
def solve(pos,N,heads):
    bd,nb=body(pos,N); S=cpt.BEMSolver(); nm=['b%d'%i for i in range(nb)]; out=[]
    for T in Ts:
        w=2*np.pi/T; A=np.zeros((nb,nb))
        for i in range(nb):
            r=S.solve(cpt.RadiationProblem(body=bd,radiating_dof=nm[i],omega=w,water_depth=h,rho=rho,g=g),keep_details=False); A[:,i]=[r.added_masses[n] for n in nm]
        X=[]
        for d in heads:
            p=cpt.DiffractionProblem(body=bd,wave_direction=d,omega=w,water_depth=h,rho=rho,g=g); r=S.solve(p,keep_details=False); fk=cpt.bem.airy_waves.froude_krylov_force(p); X.append([complex(r.forces[n]+fk[n]) for n in nm])
        out.append(((A+A.T)/2,np.array(X)))
    return out
def model(pos,N,iso):
    n=len(pos); R=solve(pos,N,np.arange(NH)*2*np.pi/NH); mod=[]
    for i,T in enumerate(Ts):
        r=ring.single(T); A0,X0=iso[i]; c=np.tile(r['F']/X0[0],n); A,X=R[i]; A=A+np.kron(np.eye(n),r['A']-A0); X=X*c
        w=2*np.pi/T;k=r['k'];cg=w/k/2*(1+2*k*h/np.sinh(2*k*h)); B=k/(4*rho*g*cg)*(X.T@X.conj()/NH).real
        Z=B-1j*w*(A+np.diag(np.tile(M,n)))+1j*np.diag(np.tile(K,n))/w; G=np.linalg.inv(Z); C=np.kron(np.eye(n),[[1.],[-1.]]); Y=C.T@G@C
        mod.append(dict(w=w,G=G,C=C,Ye=np.linalg.inv(Y),U0=X@G.T,wt=cnt[i]/tot,r=(1/(C[:2,:1].T@np.linalg.inv(Z0(r,w))@C[:2,:1]))[0,0].real))
    return mod
def Z0(r,w): return r['B']-1j*w*(r['A']+np.diag(M))+1j*np.diag(K)/w
def annual(mod,D,I):
    n=len(D); E=0; park=-500.*n; cap=(.92*125000-1880)*n
    for f in mod:
        w=f['w']; z=np.diag(D-1j*w*I); v0=f['U0']@f['C']; v=np.linalg.solve(f['Ye']+z,f['Ye']@v0.T).T; Fg=v*(D-1j*w*I); U=f['U0']-Fg@(f['G']@f['C']).T
        rat=max((.88*D*abs(v)**2).max()/250000,(abs(v)**2).max()/min(2.25,1.44*w*w),(abs(Fg)**2).max()/1.44e12,(abs(U[:,::2])**2).max()/w**2/1.44,(abs(U[:,1::2])**2).max()/w**2/Yst**2); P=.5*(D*abs(v)**2).sum(1).mean()
        a2=HG**2/8; net=np.where(rat*a2>1,park,np.maximum(park,np.minimum(.8096*a2*P-1880*n,cap))); E+=(net*f['wt']).sum()
    return (E+park*(1-cnt.sum()/tot))*.00876
def optimum(mod,n,sep=False):
    rg=np.random.default_rng(1); lo,hi=np.array([5e4,0.]),np.array([1e6,2e6]); f=lambda x:annual(mod,np.full(n,x[0]),np.full(n,x[1])); best=(-1e9,None)
    for D in np.linspace(5e4,1e6,39):
        for I in np.linspace(0,2e6,81):
            e=f((D,I)); best=max(best,(e,(D,I)),key=lambda t:t[0])
    def refine(f,b,lo,hi,m):
        for k in range(m):
            s=10**(-1-4.*k/m); x=np.clip(np.array(b[1])+(hi-lo)*s*rg.normal(size=len(lo)),lo,hi); e=f(x)
            if e>b[0]: b=(e,x)
        return b
    best=refine(f,best,lo,hi,5000)
    if not sep: return best
    F=lambda x:annual(mod,np.array(x[:n]),np.array(x[n:])); b=(best[0],np.r_[np.full(n,best[1][0]),np.full(n,best[1][1])]); L,U=np.repeat(lo,n),np.repeat(hi,n)
    for _ in range(3): b=refine(F,b,L,U,6000)
    return best,b
def layouts(rs):
    """all inequivalent triples on the rim in steps of 15 degrees, one device in the centre with two on the rim, spacing at least 26 m"""
    L=[]
    for a in range(1,24):
        for b in range(a,24):
            c=24-a-b
            if c>=b and 2*rs*np.sin(np.pi*a/24)>=25.99: t=[0,a*15,(a+b)*15]; L.append(('rim %d %d %d'%(a*15,b*15,c*15),[(rs*np.cos(np.radians(x)),rs*np.sin(np.radians(x))) for x in t]))
    if rs>=25.99:
        for a in range(1,13):
            if 2*rs*np.sin(np.pi*a/24)>=25.99: L.append(('centre %d'%(a*15),[(0.,0.),(rs,0.),(rs*np.cos(np.radians(15*a)),rs*np.sin(np.radians(15*a)))]))
    return L
if __name__=='__main__':
    rs,N,sh,ns=float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); iso=solve([(0.,0.)],N,[0.]); m1=model([(0.,0.)],N,iso); e1=optimum(m1,1); print('ISO %.4f D %.0f I %.0f'%(e1[0],*e1[1]),flush=True)
    for name,pos in layouts(rs)[sh::ns]:
        t=time.time(); m=model(pos,N,iso); a,b=optimum(m,3,True); R=np.array([np.diag(f['Ye']).real/f['r'] for f in m])
        print('LAYOUT R %g N %d %s common %.4f D %.0f I %.0f q %.4f separate %.4f q %.4f D %s I %s Rjj/r max %.4f by T %s t %.0f'%(rs,N,name,a[0],*a[1],a[0]/3/e1[0],b[0],b[0]/3/e1[0],b[1][:3].round().astype(int).tolist(),b[1][3:].round().astype(int).tolist(),R.max(),R.max(1).round(4).tolist(),time.time()-t),flush=True)

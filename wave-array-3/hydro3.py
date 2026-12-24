"""Heave radiation and diffraction of one device or of three at the corners of an equilateral triangle (half-torus hull + submerged sphere) in 25 m of water.
Capytaine BEM. Body order: hull 0, sphere 0, hull 1, ... Device 0 lies on the x axis. Headings 0..180 deg in steps of 5 deg."""
import sys,json,time,numpy as np,capytaine as cpt
cpt.set_logging('ERROR') if hasattr(cpt,'set_logging') else None
g,rho,h=9.81,1025.,25.
def grid(X,Y,Z):
    n,m=X.shape; v=np.stack([X.ravel(),Y.ravel(),Z.ravel()],1); f=[]
    for i in range(n-1):
        for j in range(m-1): f.append([i*m+j,(i+1)*m+j,(i+1)*m+j+1,i*m+j+1])
    return v,np.array(f)
def device(x0,N):
    p=np.linspace(0,2*np.pi,4*N+1); s=np.linspace(0,1,N+1); t=-np.pi+np.pi*(s-.45*np.sin(2*np.pi*s)/(2*np.pi))
    P,T=np.meshgrid(p,t,indexing='ij')
    c=1.5; v1,f1=grid(x0+(5+c*np.cos(T))*np.cos(P),(5+c*np.cos(T))*np.sin(P),c*np.sin(T))
    M=2*N; p=np.linspace(0,2*np.pi,M+1); q=np.linspace(0,np.pi,M//2+1); P,Q=np.meshgrid(p,q,indexing='ij')
    v2,f2=grid(x0+3*np.sin(Q)*np.cos(P),3*np.sin(Q)*np.sin(P),-8+3*np.cos(Q)); return [(v1,f1,0),(v2,f2,1)]
def orient(v,f,kind,x0):
    a,b,c,d=[v[f[:,k]] for k in range(4)]; n=np.cross(c-a,d-b); m=(a+b+c+d)/4; e=m-np.array([x0,0,0])
    if kind==0:
        rr=np.hypot(e[:,0],e[:,1])[:,None]; core=np.concatenate([e[:,:2]/rr*5,np.zeros((len(e),1))],1); out=e-core
    else: out=e-np.array([0,0,-8.])
    s=(n*out).sum(1)<0; f=f.copy(); f[s]=f[s][:,::-1]; return f
def build(pitch,N):
    V=[];F=[];ids=[];o=0;b=0
    for c0 in ([(0.,0.)] if pitch==0 else [(pitch/3**.5*np.cos(2*np.pi*j/3),pitch/3**.5*np.sin(2*np.pi*j/3)) for j in range(3)]):
        for v,f,k in device(0.,N): F.append(orient(v,f,k,0.)+o);V.append(v+np.array([c0[0],c0[1],0.]));ids+= [b]*len(f);o+=len(v);b+=1
    ids=np.array(ids); mesh=cpt.Mesh(vertices=np.vstack(V),faces=np.vstack(F)); dofs={'b%d'%i:np.stack([0*ids,0*ids,(ids==i)*1.],1) for i in range(b)}
    return cpt.FloatingBody(mesh=mesh,dofs=dofs,name='array'),b,len(ids)
def main(pitch,N,periods):
    print('capytaine',cpt.__version__); body,nb,np_=build(pitch,N); S=cpt.BEMSolver(); names=['b%d'%i for i in range(nb)]
    heads=np.arange(0,181,5) if nb==6 else np.array([0])
    for T in periods:
        t0=time.time(); w=2*np.pi/T; A=np.zeros((nb,nb));B=A.copy()
        for i in range(nb):
            r=S.solve(cpt.RadiationProblem(body=body,radiating_dof=names[i],omega=w,water_depth=h,rho=rho,g=g),keep_details=False)
            A[:,i]=[r.added_masses[n] for n in names]; B[:,i]=[r.radiation_dampings[n] for n in names]
        X=[]
        for d in heads:
            p=cpt.DiffractionProblem(body=body,wave_direction=np.radians(d),omega=w,water_depth=h,rho=rho,g=g); r=S.solve(p,keep_details=False); fk=cpt.bem.airy_waves.froude_krylov_force(p)
            X.append([complex(r.forces[n]+fk[n]) for n in names])
        X=np.array(X); k=float(p.wavenumber); cg=w/k/2*(1+2*k*h/np.sinh(2*k*h))
        if nb==6:   # rotate headings: device j at heading b equals device 0 at heading b-120j; device 0 is even in b
            f0=np.concatenate([X[:,:2],X[1:-1][::-1,:2]]); full=np.concatenate([np.roll(f0,24*j,axis=0) for j in range(3)],1); sym=abs(full[:37]-X).max()/abs(X).max()
        else: full=X;sym=0
        Bh=k/(4*rho*g*cg)*(full.T@full.conj()/len(full)).real   # Haskind relation
        print('SYM %.2e'%sym)
        print('DATA '+json.dumps(dict(pitch=pitch,N=N,panels=np_,T=T,k=k,A=A.round(3).tolist(),B=B.round(3).tolist(),Bh=Bh.round(3).tolist(),Fr=X.real.round(2).tolist(),Fi=X.imag.round(2).tolist())))
        print('CHECK pitch %g N %d T %g B11 %.1f Haskind %.1f B22 %.2f / %.2f recip %.2e  t %.0f'%(pitch,N,T,B[0,0],Bh[0,0],B[1,1],Bh[1,1],abs(A-A.T).max()/abs(A).max(),time.time()-t0),flush=True)
if __name__=='__main__': main(float(sys.argv[1]),int(sys.argv[2]),[float(x) for x in sys.argv[3].split(',')])

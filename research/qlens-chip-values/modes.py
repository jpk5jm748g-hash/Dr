"""Waveguide values of the chip M4 at 780 nm: full-vector finite-difference modes (Zhu and Brown 2002) of a buried silicon-nitride guide in silica.
Index: Luke et al. 2015 (Si3N4), Malitson 1965 (SiO2). dn/dT: Arbabi and Goddard 2013."""
import numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sla,math,json,sys,time
nsin=lambda l:math.sqrt(1+3.0249*l*l/(l*l-.1353406**2)+40314*l*l/(l*l-1239.842**2))
nox=lambda l:math.sqrt(1+.6961663*l*l/(l*l-.0684043**2)+.4079426*l*l/(l*l-.1162414**2)+.8974794*l*l/(l*l-9.896161**2))
def cover(e0,e1,a,b): return np.clip(np.minimum(e1,b)-np.maximum(e0,a),0,None)/(e1-e0)
def solve(guides,h,lam=.78,dT=0.,d=.01,padx=1.,pady=.9,nm=2,R=None,guess=None,nc=None):
    """guides: list of (centre,width). returns n_eff list, fraction of E_x"""
    k0=2*math.pi/lam; n1=nc or nsin(lam)+2.45e-5*dT; n0=nox(lam)+.95e-5*dT; xa=min(c-w/2 for c,w in guides)-padx; xb=max(c+w/2 for c,w in guides)+padx+(1.6 if R else 0); nx=int(round((xb-xa)/d)); ny=int(round((h+2*pady)/d)); X=xa+np.arange(nx+1)*(xb-xa)/nx; Yy=-h/2-pady+np.arange(ny+1)*(h+2*pady)/ny; dx=X[1]-X[0]; dy=Yy[1]-Yy[0]
    def eps(sx,sy):  # average over the cell of the component, harmonic across the interface normal to the component is replaced by the arithmetic mean of fine cells
        f=np.zeros((ny,nx)); 
        for c,w in guides: f+=np.outer(cover(Yy[:-1]+sy*dy,Yy[1:]+sy*dy,-h/2,h/2),cover(X[:-1]+sx*dx,X[1:]+sx*dx,c-w/2,c+w/2))
        return f
    fx,fy,fz=eps(0.,-.5),eps(-.5,0.),eps(-.5,-.5); a,b=n1*n1,n0*n0
    har=lambda f:1/(f/a+(1-f)/b); ari=lambda f:f*a+(1-f)*b
    # E_x is normal to the side walls, E_y to the top and bottom
    fyw=lambda sy:cover(Yy[:-1]+sy*dy,Yy[1:]+sy*dy,-h/2,h/2)[:,None]; 
    def mix(sx,sy,comp):
        gx=np.zeros(nx); 
        for c,w in guides: gx+=cover(X[:-1]+sx*dx,X[1:]+sx*dx,c-w/2,c+w/2)
        gy=fyw(sy)[:,0]
        if comp=='x': return np.outer(gy,1/(gx/a+(1-gx)/b))+np.outer(1-gy,np.full(nx,b))
        if comp=='y': return 1/(np.outer(1/(gy/a+(1-gy)/b)*0+1,np.ones(nx))*0+ (1/(np.outer(1/(gy/a+(1-gy)/b),gx)+np.outer(np.full(ny,b),1-gx))))
        return np.outer(gy,gx)*a+(1-np.outer(gy,gx))*b
    ex,ey,ez=mix(0.,-.5,'x'),mix(-.5,0.,'y'),mix(-.5,-.5,'z')
    N=nx*ny; s=np.ones(nx,complex); s2=s.copy()
    if R:
        x0=guides[0][0]; g=lambda x:(1+(x-x0)/R)**2; ex=ex*g(X[:-1]+dx/2); ey=ey*g(X[:-1]); ez=ez*g(X[:-1]); L=.8; t=np.clip((X[:-1]-(xb-L))/L,0,1); t2=np.clip((X[:-1]+dx/2-(xb-L))/L,0,1); s=1/(1+4j*t**2); s2=1/(1+4j*t2**2)
    I=sp.identity(N,format='csr'); D=lambda n,h_:sp.diags([-np.ones(n),np.ones(n-1)],[0,1])/h_
    Ux=sp.kron(sp.identity(ny),sp.diags(s2)@D(nx,dx),'csr'); Vx=sp.kron(sp.identity(ny),-(sp.diags(s)@D(nx,dx).T),'csr'); Uy=sp.kron(D(ny,dy),sp.identity(nx),'csr'); Vy=-sp.kron(D(ny,dy).T,sp.identity(nx),'csr')
    q=k0**-2; dg=lambda e:sp.diags(e.ravel()); iz=dg(1/ez); A=k0**2*I
    Pxx=-q*Ux@iz@Vy@Vx@Uy+(A+Ux@iz@Vx)@(dg(ex)+q*Vy@Uy); Pyy=-q*Uy@iz@Vx@Vy@Ux+(A+Uy@iz@Vy)@(dg(ey)+q*Vx@Ux)
    Pxy=Ux@iz@Vy@(dg(ey)+q*Vx@Ux)-q*(A+Ux@iz@Vx)@Vy@Ux; Pyx=Uy@iz@Vx@(dg(ex)+q*Vy@Uy)-q*(A+Uy@iz@Vy)@Vx@Uy
    P=sp.bmat([[Pxx,Pxy],[Pyx,Pyy]],format='csc'); 
    if not R: P=P.real
    w,v=sla.eigs(P,k=nm,sigma=(k0*(guess or 1.8))**2); o=np.argsort(-w.real); ne=np.sqrt(w[o].astype(complex))/k0; fr=[float(np.sum(abs(v[:N,i])**2)/np.sum(abs(v[:,i])**2)) for i in o]; return ne,fr,(v[:,o],nx,ny,X,Yy)
if __name__=='__main__':
    part=sys.argv[1]; lam=.78; print('INDEX',nsin(lam),nox(lam)); T=time.time()
    if part=='scan':
        # check: wide guide against the exact slab
        h=.2; f=lambda n:math.tan(2*math.pi/lam*math.sqrt(nsin(lam)**2-n*n)*h/2)-math.sqrt((n*n-nox(lam)**2)/(nsin(lam)**2-n*n)); a,b=nox(lam)+1e-6,nsin(lam)-1e-6
        a=max(a,math.sqrt(max(0,nsin(lam)**2-(lam/2/h)**2))+1e-9)
        for _ in range(100): m=(a+b)/2; a,b=(m,b) if f(m)>0 else (a,m)
        print('SLAB exact TE0',a); 
        for d in (.02,.01): print('SLAB 6-um guide',d,solve([(0,6.)],h,d=d,nm=1,guess=a)[0].real,flush=True)
        for h in (.15,.2,.25):
            for w in (.3,.35,.4,.45,.5,.6):
                n,fr,_=solve([(0,w)],h,nm=4,guess=nsin(lam)); print('GUIDE h %.2f w %.2f'%(h,w),[(round(float(x.real),5),round(y,3)) for x,y in zip(n,fr)],'clad %.4f'%nox(lam),'%.0fs'%(time.time()-T),flush=True)
        for d in (.02,.01,.0067): print('CONV',d,solve([(0,.4)],.2,d=d,nm=2)[0].real,flush=True)
    if part=='coupler':
        h=float(sys.argv[2]); w=float(sys.argv[3])
        def dn(g,w=w,h=h,lam=lam,dT=0.,d=.01):
            n,fr,_=solve([(-(g+w)/2,w),((g+w)/2,w)],h,lam=lam,d=d,nm=4,guess=nsin(lam),padx=1.2); te=[x.real for x,y in zip(n,fr) if y>.5][:2]; return float(te[0]-te[1]),float(te[0])
        for g in (.2,.25,.3,.35,.4,.5,.6,.8): print('SPLIT gap %.2f'%g,dn(g),'%.0fs'%(time.time()-T),flush=True)
        g=.3; b=dn(g)[0]
        for nm_,kw in (('width +10 nm at fixed pitch',dict(g=g-.01,w=w+.01)),('width -10 nm at fixed pitch',dict(g=g+.01,w=w-.01)),('thickness +5 nm',dict(g=g,h=h+.005)),('thickness -5 nm',dict(g=g,h=h-.005)),('wavelength +1 nm',dict(g=g,lam=lam+.001)),('grid 0.0067',dict(g=g,d=.0067))): x=dn(**kw)[0]; print('SENS',nm_,x,'relative',x/b-1,flush=True)
        n0=solve([(0,w)],h,nm=1,guess=1.75)[0][0].real; n1=solve([(0,w)],h,nm=1,guess=1.75,dT=100.)[0][0].real; print('DNDT',(n1-n0)/100,'n_eff',n0); ng=n0-lam*(solve([(0,w)],h,lam=lam+.005,nm=1,guess=1.75)[0][0].real-solve([(0,w)],h,lam=lam-.005,nm=1,guess=1.75)[0][0].real)/.01; print('NGROUP',ng); print('DNDW per nm',(solve([(0,w+.01)],h,nm=1,guess=1.75)[0][0].real-n0)/10,'DNDH per nm',(solve([(0,w)],h+.005,nm=1,guess=1.75)[0][0].real-n0)/5)
        for R in (10.,15.,20.,30.,70.): n=solve([(0,w)],h,nm=1,guess=n0,R=R,padx=1.2)[0][0]; print('BEND R %.0f'%R,n,'loss dB per 90 deg',8.686*2*math.pi/lam*abs(n.imag)*R*math.pi/2,flush=True)
    if part=='taper':     # narrow end of the guide: overlap of its mode with a round Gaussian beam of radius w (field 1/e)
        h=.2
        for w,gs in ((.10,1.4546),(.11,1.4555),(.12,1.4568),(.13,1.4585),(.14,1.4612),(.15,1.4645)):
            n,fr,(v,nx,ny,X,Y)=solve([(0,w)],h,d=.02,padx=4.,pady=4.,nm=4,guess=gs); c=[i for i in range(4) if fr[i]>.9][0]; n=[n[c]]; fr=[fr[c]]; f=np.abs(v[:nx*ny,c]).reshape(ny,nx); x=X[:-1]; y=(Y[:-1]+Y[1:])/2; o=[]
            for wg in (1.0,1.25,1.5,2.0,2.65): g=np.exp(-(y[:,None]**2+x[None]**2)/wg**2); o.append(round(float((f*g).sum()**2/(f*f).sum()/(g*g).sum()),4))
            print('TAPER width %.2f'%w,'n_eff',round(float(n[0].real),5),'x fraction',round(fr[0],3),'overlap with beam radius 1.0,1.25,1.5,2.0,2.65 um',o,'%.0fs'%(time.time()-T),flush=True)

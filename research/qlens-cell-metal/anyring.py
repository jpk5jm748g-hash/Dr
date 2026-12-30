"""30-GHz cell in arbitrary surroundings.  The trial field of the cell without metal is multiplied by eta(r,z), which vanishes in
A = {r>=30, |z|<=5} u {r>=42, |z|<=22} u {79<=r<=158, |z|<=22 r/79} (mm).  Everything in A may be any passive body (ring, seals, coil, flanges, screws,
holes, gas, leads, holder).  Additional defect: q1 = grad eta x E, g1 = grad eta x H (units 1/k0, divided by |k|).  eta minimizes |q1|^2+|g1|^2 on the
finite elements; every admissible eta gives a valid bound.  Exact outgoing dipole field and beam outside r=79."""
import json,sys,math,time,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sla, certm as m
from numpy.polynomial import legendre as Lg
from scipy.special import jv
K0=m.K0; g6=[1,1,-1,-1,-1,1]
QC=.88      # largest transverse wave number of the beam (aperture of 62 degrees)
spec=lambda q,w:np.exp(-q*q*w**2/4)*(1-(q/QC)**2)**2
def inc_fine(c,r,z,n=3000):     # pairs (r,z)
    x,g=Lg.leggauss(n); q=QC*(x+1)/2; a=spec(q,c.w)*q*g; a=a/a.sum(); K=np.sqrt(c.k**2-q*q); k=c.k
    j0=jv(0,np.outer(r,q)); j1=jv(1,np.outer(r,q)); e=np.exp(1j*np.outer(z,K)); R=r
    psi=(j0*e)@a; cc=(j1*e)@(a*q/(1j*K)); psz=(j0*e)@(a*1j*K); psr=-(j1*e)@(a*q); ccr=(((j0-j1/np.outer(r,q))*q)*e)@(a*q/(1j*K))
    return [psi/2j,psi/2,cc/2j,(cc/2/R-psz/2)/(1j*k),(psz/2j-ccr/2j)/(1j*k),psr/2/(1j*k)]
def outer(c,r,z):               # total exact outer field at pairs (r,z)
    S,Q,M=c.S,c.Q,c.M; h0=S[:,1]>0; h1=S[:,0]>0
    E0,H0=m.dip(np.stack([r,0*r,z],1),S[h0],2*Q[h0],2*M[h0],c.k); E1,H1=m.dip(np.stack([0*r,r,z],1),S[h1],2*Q[h1],2*M[h1],c.k); I=inc_fine(c,r,z)
    return [a+b for a,b in zip([E1[:,1]/2j,E0[:,1]/2,E1[:,2]/2j,H0[:,0]/2,-H1[:,0]/2j,H0[:,2]/2],I)]
def forms(F,W):                 # quadratic form in (eta_r,eta_z): weights rr, zz, rz ; integral over phi gives 4*pi*W
    rr=zz=rz=0.
    for a in (0,3): rr=rr+abs(F[a+1])**2+abs(F[a+2])**2; zz=zz+abs(F[a+1])**2+abs(F[a])**2; rz=rz-(F[a]*np.conj(F[a+2])).real
    return 4*W*rr,4*W*zz,4*W*rz
def main(kw):
    t0=time.time(); c=m.Cert(metal=False,**kw); hm,h,lev=c_h; c.Z1,c.Z2=22.,34.
    x,g=Lg.leggauss(140); q=QC*(x+1)/2; a=spec(q,c.w)*q*g; c.bq=q; c.ba=a/a.sum(); c.bk=np.sqrt(c.k**2-q*q)
    c.re=m.grade([0,24,30,42,48,62,c.R1,c.R2],(30,42,48,62),[h,hm,hm,hm,hm,h,h],lev); c.ze=m.grade([0,5,10.13,c.Z1,c.Z2],(5,10.13,c.Z1),[hm,hm,h,h],lev)
    C,e=m.galerkin(c); f=m.interp(C,e,c); del C; res=[]
    for it in range(2): x=c.ext(f); c.solve(x); r=c.evaluate(x); f=c.at; print(json.dumps(dict(it=it,T=r['T'],bound=r['bound_with_rounding'],W=r['W'],sec=time.time()-t0)),flush=True)
    # weights
    p=c.p; n1=p+1; nr,nz=c.nr,c.nz; N1r,N1z=nr*p+1,nz*p+1; I1=lambda e,ne:np.array([e,e+1]+[ne+1+e*(p-1)+t for t in range(p-1)])
    A=lambda i,j:(c.re[i]>=30-1e-9 and c.ze[j+1]<=5+1e-9) or (c.re[i]>=42-1e-9 and c.ze[j+1]<=c.Z1+1e-9)
    K=([],[],[]); zero=np.zeros(N1r*N1z,bool); val=np.zeros(N1r*N1z); fix=np.zeros(N1r*N1z,bool); loc={}; sup={}
    for i in range(nr):
        for j in range(nz):
            q=(I1(i,nr)[:,None]*N1z+I1(j,nz)).ravel(); loc[i,j]=q
            if A(i,j): zero[q]=1
            rm,zm,rr_,zz_,hr,hz,W=c.geo(i,j); W=np.pi*W.ravel(); E,Cu=c.ops(i,j); u=c.halves(i,j,E,Cu); t=c.th(rm,zm)[0].ravel(); G=[0,0,0]
            for sd in (0,1):
                V=u[sd][:6]
                if (i,j) in x: d=x[i,j]; o=[d[1][a]+d[-1][a] if sd==0 else g6[a]*(d[1][a]-d[-1][a]) for a in range(6)]; V=[t*V[a]+(1-t)*o[a] for a in range(6)]
                a,b,ab=forms(V,W); G[0]=G[0]+a; G[1]=G[1]+b; G[2]=G[2]+(ab if sd==0 else -ab)
            n=len(c.x); T=lambda P,Q:np.einsum('ax,bz->xzab',P,Q).reshape(n*n,-1); Dr,Dz=T(c.D/hr,c.F),T(c.F,c.D/hz)
            Ke=Dr.T@(G[0][:,None]*Dr)+Dz.T@(G[1][:,None]*Dz)+Dr.T@(G[2][:,None]*Dz)+Dz.T@(G[2][:,None]*Dr); loc[i,j,'v']=T(c.F,c.F)
            K[0].append(np.repeat(q,len(q))); K[1].append(np.tile(q,len(q))); K[2].append(Ke.ravel())
    # boundary values: 1 at z=Z2 ; ramp in z at r=R2 between Z1 and Z2
    for i in range(nr+1): val[i*N1z+nz]=1; fix[i*N1z+nz]=1
    for t in range(nr*(p-1)): fix[(nr+1+t)*N1z+nz]=1
    for j in range(nz+1): val[nr*N1z+j]=min(1,max(0,(c.ze[j]-c.Z1)/(c.Z2-c.Z1))); fix[nr*N1z+j]=1
    for t in range(nz*(p-1)): fix[nr*N1z+nz+1+t]=1
    assert not np.any(zero&(val!=0)); fix|=zero
    G=sp.csc_matrix((np.concatenate(K[2]),(np.concatenate(K[0]),np.concatenate(K[1])))); fr=~fix; d=1/np.sqrt(np.maximum(G.diagonal()[fr],1e-300)); S=sp.diags(d)
    y=val.copy(); y[fr]=d*sla.spsolve((S@G[fr][:,fr]@S).tocsc()+1e-13*sp.eye(fr.sum()),-d*(G[fr][:,fix]@val[fix])); inn=float(y@(G@y)); mx=max(np.max(abs(loc[i,j,'v']@y[loc[i,j]])) for i in range(nr) for j in range(nz))
    print('inner',inn,'etamax',mx,'sec',time.time()-t0,flush=True)
    # outside r=79 : eta = 1-(1-ramp(z/r))*chi(r), chi = 1 up to 158 mm, falls linearly to 0 at 316 mm
    gx,gw=Lg.leggauss(10); z0,z1=c.Z1/c.R2,c.Z2/c.R2; out=[]; ed=c.R2*(np.array([1,2,3,4.]) if quick else np.arange(1,4.01,.125))
    for a,b in zip(ed[:-1],ed[1:]):
        rm=a+(b-a)*(gx+1)/2; ch=np.clip(2-rm/(2*c.R2),0,1); dc=np.where(rm>2*c.R2,-1/(2*c.R2*K0),0); rr=rm*K0; tot=0
        for u,v in ((0,z0/2),(z0/2,z0),(z0,z1)):
            sl=u+(v-u)*(gx+1)/2; ram=np.clip((sl-z0)/(z1-z0),0,1); dr=float(u>=z0)/(z1-z0); r1=np.repeat(rr,10); s1=np.tile(sl,10); X=np.repeat(ch,10); Y=np.repeat(dc,10); Rm=np.tile(ram,10)
            W=np.repeat(gw*(b-a)/2*K0*rr*rr,10)*np.tile(gw*(v-u)/2,10)*np.pi; er=-s1/r1*dr*X-(1-Rm)*Y; ez=dr/r1*X
            for sg in (1,-1): w=forms(outer(c,r1,sg*s1*r1),W); tot+=np.sum(w[0]*er**2+w[1]*ez**2+2*sg*w[2]*er*ez)
        out.append(tot)
    o=np.array(out); tail=0.
    r1=math.sqrt(inn+o.sum()+tail)/abs(c.k); r0=mx*(math.sqrt(r['q2']+r['g2'])+math.sqrt(r['round2'])); B=abs(c.k)**2/(c.s*r['W'])
    print('RESULT',json.dumps(dict(kw=kw,T=r['T'],W=r['W'],bound0=r['bound_with_rounding'],inner=inn,outer=float(o.sum()),tail=float(tail),etamax=float(mx),change=2*B*(r0+r1)**2,total=r['bound_with_rounding']+2*B*(r0+r1)**2,sec=time.time()-t0)),flush=True)
    prof=[]
    for zq in (0.,2.5,7.5,12.,16.):
        j=min(np.searchsorted(c.ze,zq,side='right')-1,nz-1)
        for i in range(nr):
            if c.re[i]<42: rm=c.re[i]; prof.append((round(float(rm),2),zq,float(y[i*N1z+j])))
    print('ETA',prof[:60]); print('OUT',[float('%.3g'%v) for v in o])
kw=json.loads(sys.argv[1]); hm=kw.pop('hm',2.6); h=kw.pop('h',5.); lev=kw.pop('lev',2); quick=kw.pop('quick',0); c_h=(hm,h,lev); main(kw)

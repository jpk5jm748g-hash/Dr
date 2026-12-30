"""Upper bound of the annual energy (energy.py) over all positions of three devices in a circular site and all common controllers.
usage: ebound.py test | ebound.py run <site radius> <target MWh> <shard> <shards> <minutes>"""
import sys,time,json,numpy as np,numba as nb
from scipy.special import hankel1
from wavebox import block,dblock,NM,DIF
import energy as EN
F=EN.F;L_=EN.L_;NP=len(F);NH=72;bh=np.arange(NH)*2*np.pi/NH;m_=np.arange(-NM,NM+1);ix=np.array([NM,NM+L_,NM+2*L_])
KZ=np.array([[f['g'],f['y'],f['TF']-f['sfix']*(f['X'].conj()@(f['iZ']@f['X']))/f['c8'],f['sfix']*(f['X'].conj()@(f['iZ']@EN.C))/f['c8']] for f in F])
AL=np.array([(f['iZ']@f['X'])/f['g'] for f in F]);BE=np.array([(f['iZ']@f['X'])/f['g']*f['y']-(f['iZ']@EN.C) for f in F])
W=np.array([f['w'] for f in F]);WT=EN.WT.astype(float);A2=EN.A2;REST=EN.PARK*EN.REST
def pos(B):
    """B (n,3,2): boxes in d1,d2,theta. arrays per period: H, dH, e, de and majorants"""
    n=len(B);c=B.mean(2);r=(B[:,:,1]-B[:,:,0])/2;d1,d2,th=c.T;R1,R2,Rt=r.T;d2m=d2+R2
    p1=np.stack([d1,0*d1],1);p2=np.stack([d2*np.cos(th),d2*np.sin(th)],1);X=np.stack([0*p1,p1,p2],1);arc=2*np.sin(Rt/2)*d2m
    D={(0,1):-p1,(0,2):-p2,(1,2):p1-p2};sh={(0,1):R1,(0,2):R2+arc,(1,2):R1+R2+arc};cu=.5*d2m*Rt**2+R2*Rt;cv={(0,1):0*cu,(0,2):cu,(1,2):cu}
    out=[]
    for f in F:
        k=f['k'];T=f['TL'].copy();T[NM]=0;T3=np.tile(T,3);aT=abs(T3)
        S=np.zeros((n,3*L_,3*L_),complex);dS=np.zeros((3,n,3*L_,3*L_),complex);P0=np.zeros((n,3*L_,3*L_));P1=P0.copy();P2=P0.copy()
        for (i,j),v in D.items():
            d=np.hypot(*v.T);dm=np.maximum(d-sh[i,j],26.);H=np.stack([abs(hankel1(q,k*dm)) for q in range(2*NM+3)],-1)
            h0=H[:,abs(DIF)];h1=(H[:,abs(DIF+1)]+H[:,abs(DIF-1)])/2;h2=(H[:,abs(DIF+2)]+2*h0+H[:,abs(DIF-2)])/4;s=sh[i,j][:,None,None]
            for (p,q),w in (((i,j),v),((j,i),-v)):
                a=np.arctan2(w[:,1],w[:,0]);sl=(slice(None),slice(p*L_,p*L_+L_),slice(q*L_,q*L_+L_));S[sl]=block(k,w[:,0],w[:,1])
                P0[sl]=h0;P1[sl]=k*(h1+h0)*s;P2[sl]=k*k*(h2+2*h1+h0)*s**2+2*k*(h1+h0)*cv[i,j][:,None,None]
                for g,(dev,psi) in enumerate(((1,0*th),(2,th),(2,th+np.pi/2))):
                    if dev in(p,q): dS[(g,)+sl]=dblock(k,d,a,psi)*(1. if dev==p else -1.)*(d2[:,None,None] if g==2 else 1.)
        ph=k*(X[:,:,0:1]*np.cos(bh)+X[:,:,1:2]*np.sin(bh));lo=(1j**m_.astype(float))[:,None]*np.exp(-1j*m_[:,None]*bh)
        inc=(np.exp(1j*ph)[:,:,None,:]*lo[None,None]).reshape(n,3*L_,NH)
        M=np.linalg.inv(np.eye(3*L_)-S*T3);Ms=M[:,ix];Q=np.eye(3*L_)+T3[:,None]*(M@S);Qs=Q[:,:,ix];Hc=(Ms@S)[:,:,ix];ec=Ms@inc;TMi=T3[:,None]*(M@inc)
        dH=np.stack([Ms@dS[g]@Qs for g in range(3)],1);de=[]
        for g,(dev,psi) in enumerate(((1,0*th),(2,th),(2,th+np.pi/2))):
            di=np.zeros_like(inc);sl=slice(dev*L_,dev*L_+L_);di[:,sl]=inc[:,sl]*(1j*k*np.cos(bh[None]-psi[:,None])*(d2[:,None] if g==2 else 1.))[:,None,:];de.append(Ms@(dS[g]@TMi)+Ms@di)
        A=P0*aT;Mh=np.linalg.inv(np.eye(3*L_)-A);ok=(Mh>=-1e-12).all((1,2));A1=P1*aT;AA=P2*aT;M1=Mh@A1@Mh;M2=Mh@AA@Mh+2*M1@A1@Mh
        s3=lambda Z:Z[:,ix][:,:,ix]
        mj=[s3(Mh@P0),s3(M1@P0+Mh@P1),s3(M2@P0+2*M1@P1+Mh@P2),Mh.sum(2)[:,ix],M1.sum(2)[:,ix],M2.sum(2)[:,ix]]
        out.append((Hc,dH,ec,np.stack(de,1),*mj,ok))
    Q=[np.stack([o[q] for o in out],1) for q in range(11)];e0,de0=Q[2],Q[3];E0=np.einsum('npib,npjb->npij',e0,e0.conj())/NH;E1=np.einsum('npcib,npjb->npcij',de0,e0.conj())/NH
    z=2.8e5-1j*W*2.45e5;t=KZ[:,2]+KZ[:,3]*z*KZ[:,0]/(1+z*KZ[:,1]);a=abs(np.linalg.solve(np.eye(3)-Q[0]*t[None,:,None,None],e0)).reshape(n,NP,-1);ix_=np.argsort(-a,2)[:,:,:6]
    return Q+[E0,E1,ix_%NH,ix_//NH],r
@nb.njit(cache=True)
def inv3(A):
    a,b,c,d,e,f,g,h,i=A[0,0],A[0,1],A[0,2],A[1,0],A[1,1],A[1,2],A[2,0],A[2,1],A[2,2]
    x=e*i-f*h;y=f*g-d*i;z=d*h-e*g;q=a*x+b*y+c*z;B=np.empty_like(A)
    B[0,0]=x/q;B[0,1]=(c*h-b*i)/q;B[0,2]=(b*f-c*e)/q;B[1,0]=y/q;B[1,1]=(a*i-c*g)/q;B[1,2]=(c*d-a*f)/q;B[2,0]=z/q;B[2,1]=(b*g-a*h)/q;B[2,2]=(a*e-b*d)/q
    return B
@nb.njit(cache=True,fastmath=False)
def bound(H,dH,e0,de0,H0h,H1h,H2h,e0h,e1h,e2h,ok,E0,E1,HB,HJ,r,Dc,Ic,hD,hI,KZ,AL,BE,W,WT,A2,CAP,PARK,REST):
    """returns value at the centre and an upper bound over the box"""
    NP=H.shape[0];lin=0.;val=0.;rem=0.;gr=np.zeros(5);Dm=Dc-hD;Dp=Dc+hD
    for p in range(NP):
        if not ok[p] or Dm<=0: return 0.,np.inf
        w=W[p];z=Dc-1j*w*Ic;dz=np.sqrt(hD*hD+w*w*hI*hI);g,y,ta,tb=KZ[p]
        u=1/(1+z*y);kap=g*u;kz=-kap*y*u;tau=ta+tb*z*kap;tz=tb*g*u*u;s=dz*abs(y*u)
        if s>.5: return 0.,np.inf
        q=1/(1-s);kh=abs(kap)*q;kzh=abs(kz)*q*q;tzh=abs(tz)*q*q;th=abs(tau)+tzh*dz
        G=inv3(np.eye(3)-H[p]*tau);Gh=inv3(np.eye(3)-H0h[p]*th)
        if Gh.min()<0: return 0.,np.inf
        f0=Gh@e0h[p];f1=Gh@(H1h[p]@f0*th+e1h[p]);f2=Gh@(H2h[p]@f0*th+2*(H1h[p]@f1)*th+e2h[p]);qh=Gh@(H0h[p]@f0);q1=Gh@(H1h[p]@qh*th+H1h[p]@f0+H0h[p]@f1)
        vzh=kzh*f0+kh*tzh*qh;nz=np.sqrt((vzh*vzh).sum());R=kh*.5*f2+dz*(kzh*f1+kh*tzh*q1)+dz*dz/Dm*nz;a1=kh*f1+dz*vzh
        GH=G@H[p];S=0.;dg=np.zeros(4);Sav=0.;mx=0.;GdH=np.empty((3,3,3),np.complex128);k2=abs(kap)**2
        for c in range(3): GdH[c]=G@dH[p,c]*tau
        sumab=np.zeros(3);GE=G@E0[p];GEG=GE@np.conj(G.T) # mean over the headings of e e*
        mz=np.zeros(3);c1=np.conj(kap)*kz
        for j in range(3): sumab[j]=np.sqrt(k2*max(GEG[j,j].real,0.));S+=k2*GEG[j,j].real
        for c in range(3):
            DE=GdH[c]@GEG+G@E1[p,c]@np.conj(G.T) # mean of de e*
            for j in range(3): dg[c]+=2*k2*DE[j,j].real
        ZE=GH@GEG
        for j in range(3): q0=c1*GEG[j,j]+k2*tz*ZE[j,j];dg[3]+=2*q0.real;Sav+=2*w*q0.imag
        for n in range(HB.shape[1]): # the peak: any set of headings gives a valid lower bound
            b=HB[p,n];j=HJ[p,n];e1=G[0,0]*e0[p,0,b]+G[0,1]*e0[p,1,b]+G[0,2]*e0[p,2,b];e2=G[1,0]*e0[p,0,b]+G[1,1]*e0[p,1,b]+G[1,2]*e0[p,2,b];e3=G[2,0]*e0[p,0,b]+G[2,1]*e0[p,1,b]+G[2,2]*e0[p,2,b]
            ej=e1 if j==0 else(e2 if j==1 else e3);v=kap*ej;av=abs(v);tot=0.
            for c in range(3):
                dv=kap*(GdH[c,j,0]*e1+GdH[c,j,1]*e2+GdH[c,j,2]*e3+G[j,0]*de0[p,c,0,b]+G[j,1]*de0[p,c,1,b]+G[j,2]*de0[p,c,2,b]);tot+=abs(2*(v.real*dv.real+v.imag*dv.imag))*r[c]
            vz=kz*ej+kap*tz*(GH[j,0]*e1+GH[j,1]*e2+GH[j,2]*e3);xr=2*(v.real*vz.real+v.imag*vz.imag);xi=2*(v.real*vz.imag-v.imag*vz.real)
            tot+=abs(xr)*hD+abs(w*xi)*hI;lo=av*av-tot-2*av*R[j]
            if lo>mx: mx=lo
        dI=Sav
        az=abs(z);qv=max(.88*Dm/250000,1/min(2.25,1.44*w*w),max(0.,az-dz)**2/1.44e12)
        t=max(0.,abs(AL[p,0]+BE[p,0]*z)-abs(BE[p,0])*dz)**2/w**2/1.44;qv=max(qv,t);t=max(0.,abs(AL[p,1]+BE[p,1]*z)-abs(BE[p,1])*dz)**2/w**2/.030625;qv=max(qv,t)
        rat=mx*qv
        dS=0.;d2=0.
        for j in range(3): t=a1[j]+R[j];d2+=t*t;dS+=2*sumab[j]*t+t*t
        rr=.5*Dp*(2*(sumab*R).sum()+d2)+.5*hD*dS
        c0=.5*Dc*S;gc=np.array([.5*Dc*dg[0],.5*Dc*dg[1],.5*Dc*dg[2],.5*S+.5*Dc*dg[3],.5*Dc*dI]);sl=abs(gc[0])*r[0]+abs(gc[1])*r[1]+abs(gc[2])*r[2]+abs(gc[3])*hD+abs(gc[4])*hI+rr
        for h in range(A2.shape[0]):
            wt=WT[p,h]
            if wt==0: continue
            if rat*A2[h]>1: lin+=wt*PARK;continue
            fa=.8096*A2[h];run=fa*c0-5640
            if run>=CAP: lin+=wt*CAP
            elif run-fa*sl>=PARK and run+.35*fa*sl<CAP: lin+=wt*run;gr+=wt*fa*gc;rem+=wt*fa*rr
            else: lin+=wt*max(PARK,min(CAP,run+fa*sl))
    ub=lin+REST+abs(gr[0])*r[0]+abs(gr[1])*r[1]+abs(gr[2])*r[2]+abs(gr[3])*hD+abs(gr[4])*hI+rem
    return (lin+REST)*.00876,ub*.00876+1e-7
@nb.njit(cache=True)
def controls(st,n0,A0,A1,A2_,A3,A4,A5,A6,A7,A8,A9,A10,A11,A12,A13,A14,r,target,hmin,KZ,AL,BE,W,WT,A2,CAP,PARK,REST):
    """clear controller boxes st (m,4)=(D,I,hD,hI); returns the boxes that stay open and counts"""
    S=np.empty((200000,4));n=n0;S[:n0]=st[:n0];O=np.empty((60000,4));no=0;ev=0;worst=0.
    while n>0:
        n-=1;D,I,hD,hI=S[n];v,u=bound(A0,A1,A2_,A3,A4,A5,A6,A7,A8,A9,A10,A11,A12,A13,A14,r,D,I,hD,hI,KZ,AL,BE,W,WT,A2,CAP,PARK,REST);ev+=1
        if u<=target:
            if u>worst: worst=u
            continue
        if max(hD,hI)<=hmin:
            if no>=60000: return O[:no],ev,worst,False
            O[no]=S[n];no+=1;continue
        if n+2>200000: return O[:no],ev,worst,False
        if hD>=hI: S[n]=(D-hD/2,I,hD/2,hI);S[n+1]=(D+hD/2,I,hD/2,hI)
        else: S[n]=(D,I-hI/2,hD,hI/2);S[n+1]=(D,I+hI/2,hD,hI/2)
        n+=2
    return O[:no],ev,worst,True
CON=(KZ,AL,BE,W,WT,A2,float(EN.CAP),EN.PARK,REST)
def mec(P):
    """radius of the least disc around three points, P (n,3,2)"""
    a=np.linalg.norm(P[:,1]-P[:,2],axis=1);b=np.linalg.norm(P[:,0]-P[:,2],axis=1);c=np.linalg.norm(P[:,0]-P[:,1],axis=1);L=np.sort(np.stack([a,b,c],1),1)
    ar=abs((P[:,1,0]-P[:,0,0])*(P[:,2,1]-P[:,0,1])-(P[:,2,0]-P[:,0,0])*(P[:,1,1]-P[:,0,1]))/2
    return np.where(L[:,2]**2>=L[:,0]**2+L[:,1]**2,L[:,2]/2,L.prod(1)/np.maximum(4*ar,1e-9))
def keep(B,Rs):
    c=B.mean(2);r=(B[:,:,1]-B[:,:,0])/2;P=np.zeros((len(B),3,2));P[:,1,0]=c[:,0];P[:,2]=np.stack([c[:,1]*np.cos(c[:,2]),c[:,1]*np.sin(c[:,2])],1)
    s=np.maximum(r[:,0],r[:,1]+2*np.sin(r[:,2]/2)*(c[:,1]+r[:,1]));d3=np.linalg.norm(P[:,1]-P[:,2],axis=1);s3=r[:,0]+r[:,1]+2*np.sin(r[:,2]/2)*(c[:,1]+r[:,1])
    return (mec(P)-s<=Rs)&(d3+s3>=np.maximum(26,B[:,1,0]))&(B[:,0,0]<=B[:,1,1])
def grid0(Rs):
    e=np.arange(26,2*Rs+3,3.);t=np.linspace(0,np.pi,49);B=np.array([((a,a+3),(b,b+3),(t[q],t[q+1])) for a in e for b in e if b>=a for q in range(48)]);return B[keep(B,Rs)]
def ctrl0():
    D=np.linspace(5e4,1e6,17);I=np.linspace(0,2e6,33);return np.array([((a+b)/2,(c+d)/2,(b-a)/2,(d-c)/2) for a,b in zip(D[:-1],D[1:]) for c,d in zip(I[:-1],I[1:])])
if __name__=='__main__' and sys.argv[1]=='test':
    rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0);bad=0
    for s,h in((.05,300.),(.3,2000.),(1.,6000.),(2.,12000.)):
        lo=np.stack([rng.uniform(26,60,40),rng.uniform(26,80,40),rng.uniform(.6,3,40)],1);w=np.array([s,s,s/60]);B=np.stack([lo,lo+w],2);Q,r=pos(B);gap=[];cd=[]
        for n in range(40):
            D,I=rng.uniform(1.5e5,5e5),rng.uniform(1e5,5e5);v,u=bound(*[q[n] for q in Q],r[n],D,I,h,h,*CON);c=B[n].mean(1);P=np.array([[0,0],[c[0],0],[c[1]*np.cos(c[2]),c[1]*np.sin(c[2])]])
            if n<6: cd.append(EN.energy(P,D,I)[0]-v if s==.05 else 0)
            gap.append(u-v)
            for _ in range(12):
                x=lo[n]+rng.random(3)*w;P=np.array([[0,0],[x[0],0],[x[1]*np.cos(x[2]),x[1]*np.sin(x[2])]])
                if np.hypot(*(P[1]-P[2]))<26: continue
                q=EN.energy(P,D+h*rng.uniform(-1,1,20),I+h*rng.uniform(-1,1,20)).max();bad+=q>u
        print('box',s,h,'median gap MWh %.3f'%np.median(gap),'violations',bad,'centre',np.round(cd,6).tolist(),flush=True)
if __name__=='__main__' and sys.argv[1]=='run':
    Rs,TG=float(sys.argv[2]),float(sys.argv[3]);sh,ns=int(sys.argv[4]),int(sys.argv[5]);TM=float(sys.argv[6])*60;t0=time.time()
    C0=ctrl0()
    if len(sys.argv)>7: # continue with the boxes an earlier run left
        import glob;B=np.array(sorted(b for f in glob.glob(sys.argv[7]+'/**/left_*.json',recursive=True) for q in [json.load(open(f))] if abs(q['site']-Rs)<1e-6 for b in q['boxes']))
    else: B=grid0(Rs)
    N0=len(B);idx=np.random.default_rng(1).permutation(N0)[sh::ns];st=[(B[i],C0) for i in idx[::-1]]
    np_=0;nc=0;worst=0.;smin=9.;opened=0
    while st and time.time()-t0<TM:
        b=st[-16:];del st[-16:];BB=np.array([x[0] for x in b]);Q,r=pos(BB)
        for n,(bx,cs) in enumerate(b):
            np_+=1;sz=max(r[n,0],r[n,1],r[n,2]*bx[1].mean());h=max(150.,20000*sz)
            if not np.isfinite(Q[4][n]).all(): O,ok=cs,True
            else:
                O,ev,wo,ok=controls(cs.copy(),len(cs),*[np.ascontiguousarray(q[n]) for q in Q],r[n],TG,h,*CON);nc+=ev;worst=max(worst,wo)
                if not ok: O=cs
            if len(O)==0: smin=min(smin,sz);continue
            if sz<.004: opened+=1;print('OPEN',bx.tolist(),len(O),flush=True);continue
            q=int(np.argmax([r[n,0],r[n,1],r[n,2]*bx[1].mean()]));m=bx[q].mean();c1=bx.copy();c2=bx.copy();c1[q,1]=m;c2[q,0]=m
            K=np.array([c1,c2]);kp=keep(K,Rs)
            for u in(0,1):
                if kp[u]: st.append((K[u],O))
    left=len({tuple(x[0].ravel()) for x in st})
    print(f"RESULT site {Rs} target {TG} shard {sh}/{ns} start boxes {len(idx)} of {N0} position boxes {np_} controller boxes {nc} smallest {smin:.4f} worst {worst:.3f} open {opened} left {left} "+('PROVED' if not opened and not st else 'NOT FINISHED')+f" {time.time()-t0:.0f} s",flush=True)
    json.dump(dict(site=Rs,target=TG,boxes=[x[0].tolist() for x in st]),open(f'left_{Rs}_{sh}.json','w'))

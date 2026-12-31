"""Flat silicon-nitride guide (50 nm x 1.2 um, thick silica) at 780 nm: modes, couplers, bends, facet.  Vector finite differences of research/qlens-chip-values/modes.py on a rectangular grid."""
import sys,os,math,time,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); s=open(os.path.join(H,'../qlens-chip-values/modes.py')).read().split("if __name__=='__main__'")[0]
s=s.replace('R=None,guess=None,nc=None):','R=None,guess=None,nc=None,d2=.0125,out=8.,pml=3.):').replace('ny=int(round((h+2*pady)/d))','ny=int(round((h+2*pady)/d2))').replace('(1.6 if R else 0)','(out if R else 0)').replace('L=.8;','L=pml;'); exec(s)
SL=1.50277; lam=.78; h,w=.05,1.2; k0=2*math.pi/lam; T0=time.time(); part=sys.argv[1]; G=dict(padx=6.,pady=4.,d=.1,d2=.025)
te=lambda n,fr:[x for x,y in zip(n,fr) if y>.5]
if part=='mode':
    print('INDEX',nsin(lam),nox(lam))
    for d,d2 in ((.1,.025),(.05,.025),(.1,.0125)): n,fr,_=solve([(0,w)],h,nm=3,guess=1.485,**dict(G,d=d,d2=d2)); print('FLAT grid',d,d2,[(round(float(x.real),6),round(y,3)) for x,y in zip(n,fr)],'%.0fs'%(time.time()-T0),flush=True)
    n0=te(*solve([(0,w)],h,nm=2,guess=1.485,**G)[:2])[0].real; n1=te(*solve([(0,w)],h,nm=2,guess=1.485,dT=100.,**G)[:2])[0].real; print('FLAT dn/dT',(n1-n0)/100,'n',n0)
    n,fr,(v,nx,ny,X,Y)=solve([(0,w)],h,nm=2,guess=1.485,**G); c=[i for i in range(2) if fr[i]>.5][0]; f=np.abs(v[:nx*ny,c]).reshape(ny,nx); x=X[:-1]; y=(Y[:-1]+Y[1:])/2
    for wx in (1.5,2.,2.5): print('FLAT overlap with beam radius',wx,[(wy,round(float((f*g).sum()**2/(f*f).sum()/(g*g).sum()),3)) for wy in (1.,1.5,2.,2.5) for g in [np.exp(-y[:,None]**2/wy**2-x[None]**2/wx**2)]])
    W2=(f*f)/(f*f).sum(); print('FLAT rms half width x %.2f y %.2f um'%((W2*x[None]**2).sum()**.5,(W2*y[:,None]**2).sum()**.5),'share of the power in the core %.3f'%W2[np.ix_(abs(y)<h/2,abs(x)<w/2)].sum())
if part=='couple':
    for g in (.8,1.,1.2,1.5,2.,2.5):
        n,fr,_=solve([(-(g+w)/2,w),((g+w)/2,w)],h,nm=4,guess=1.485,**G); t=te(n,fr); dn=float(t[0].real-t[1].real); print('FLAT gap %.1f splitting %.3e length 50:50 %.1f um'%(g,dn,lam/4/dn),'%.0fs'%(time.time()-T0),flush=True)
    for nm,kw,gg in (('width +50 nm',dict(w=w+.05),1.45),('thickness +2 nm',dict(h=h+.002),1.5),('gap +50 nm',{},1.55)):
        W=kw.get('w',w); n,fr,_=solve([(-(gg+W)/2,W),((gg+W)/2,W)],kw.get('h',h),nm=4,guess=1.485,**G); t=te(n,fr); print('FLAT SENS',nm,float(t[0].real-t[1].real),flush=True)
if part=='bend':
    for R in (100.,150.,200.,300.,400.):
        n,fr,_=solve([(0,w)],h,nm=3,guess=1.485,R=R,**dict(G,out=12.,pml=4.)); b=sorted(((abs(x.imag),x,y) for x,y in zip(n,fr) if y>.5),key=lambda q:q[0]); print('FLAT BEND R %.0f'%R,[(round(q[1].real,5),'dB per 90 deg %.2e'%(8.686*k0*q[0]*R*math.pi/2)) for q in b],'%.0fs'%(time.time()-T0),flush=True)
if part=='taper':
    for W,g0 in ((.3,1.4560),(.4,1.4585),(.5,1.4620),(.6,1.4655),(.7,1.4690)):
        n,fr,(v,nx,ny,X,Y)=solve([(0,W)],h,nm=4,guess=g0,padx=8.,pady=7.,d=.1,d2=.025); c=[i for i in range(4) if fr[i]>.5]
        if not c: print('FLAT TAPER',W,'no mode',[(round(float(x.real),5),round(y,2)) for x,y in zip(n,fr)]); continue
        c=c[0]; f=np.abs(v[:nx*ny,c]).reshape(ny,nx); x=X[:-1]; y=(Y[:-1]+Y[1:])/2; print('FLAT TAPER width %.1f n %.5f overlap with round beam'%(W,n[c].real),[(q,round(float((f*g).sum()**2/(f*f).sum()/(g*g).sum()),3)) for q in (.8,1.,1.25,1.5,2.,2.65) for g in [np.exp(-(y[:,None]**2+x[None]**2)/q**2)]],flush=True)
if part=='heat':
    sys.path.insert(0,os.path.join(H,'../qlens-chip-values')); import heat
    for nm,kw in (('own bridge 14 um wide, pitch 60',dict(box=8.,clad=8.,gap=4.,trench=(7.,8.),under=20.,P=60.)),('pitch 100',dict(box=8.,clad=8.,gap=4.,trench=(7.,8.),under=20.,P=100.)),('exchange arms 44 um',dict(box=8.,clad=8.,gap=4.,trench=(7.,8.),under=20.,P=44.))): r=heat.run(**kw); print('FLAT HEAT',nm,{k:round(v,5) for k,v in r.items()},'crosstalk %.2e'%(r['neighbour']/r['guide']),'power for 2 pi %.2f mW'%(1e3*.78e-6/1.216e-5/r['guide']))
if part=='sens':
    def spl(g,W=w,H_=h): n,fr,_=solve([(-(g+W)/2,W),((g+W)/2,W)],H_,nm=4,guess=1.485,**G); t=te(n,fr); return float(t[0].real-t[1].real)
    b=spl(.8); ld=.2/math.log(b/spl(1.)); print('FLAT gap 0.8 splitting %.4e decay length %.3f um; full length %.1f, straight part for bends of 250 um %.1f'%(b,ld,lam/4/b,lam/4/b-math.sqrt(math.pi*250*ld)))
    for nm,a in (('gap +20 nm',(.82,)),('width +20 nm at fixed pitch',(.78,1.22)),('thickness +1 nm',(.8,1.2,.051)),('thickness -1 nm',(.8,1.2,.049))): print('FLAT SENS',nm,'relative change %.3f, angle error %.3f rad'%(spl(*a)/b-1,(spl(*a)/b-1)*math.pi/4),flush=True)
if part=='rough':
    # scattering and absorption per length are proportional to the intensity at the side walls, at the two faces, and in the core; ratios 1.2 um : 3.6 um for equal power
    o={}
    for d in (.1,.05):
        for W,g0 in ((1.2,1.485),(3.6,1.4992),(2.4,1.4960)):
            n,fr,(v,nx,ny,X,Y)=solve([(0,W)],h,nm=3,guess=g0,**dict(G,d=d,d2=.0125)); c=[i for i in range(3) if fr[i]>.5]; c=max(c,key=lambda i:n[i].real); N_=nx*ny; I=np.abs(v[:N_,c]).reshape(ny,nx)**2+np.abs(v[N_:,c]).reshape(ny,nx)**2; dx=X[1]-X[0]; dy=Y[1]-Y[0]; x=X[:-1]+dx/2; y=(Y[:-1]+Y[1:])/2; P_=I.sum()*dx*dy*n[c].real
            core=(abs(y)<h/2); wall=0.
            for s_ in (-1,1): k=np.argsort(abs(x-s_*W/2))[:2]; wall+=I[np.ix_(core,k)].max(1).sum()*dy
            face=0.
            for s_ in (-1,1): k=np.argsort(abs(y-s_*h/2))[:2]; face+=I[k][:,abs(x)<W/2].max(0).sum()*dx
            o[W]=(wall/P_,face/P_,I[np.ix_(core,abs(x)<W/2)].sum()*dx*dy/P_); print('FLAT ROUGH d',d,'width',W,'n %.5f'%n[c].real,'wall %.4e face %.4e core %.4e'%o[W],flush=True)
        for W in (1.2,2.4): print('FLAT ROUGH d',d,'ratio %.1f to 3.6: wall %.2f face %.2f core %.2f'%((W,)+tuple(p/q for p,q in zip(o[W],o[3.6]))),flush=True)
if part=='rough2':
    # convergence of the side-wall ratio: finer lateral grids; intensity in the cells at the wall and mean intensity in strips of 0.1 um inside and outside (the field near the edge has the same form in both guides)
    p=dict(padx=3.,pady=2.5)
    for d in [float(a) for a in sys.argv[2:]]:
        o={}
        for W,g0 in ((1.2,1.4852),(3.6,1.4996)):
            n,fr,(v,nx,ny,X,Y)=solve([(0,W)],h,nm=3,guess=g0,**dict(p,d=d,d2=.0125)); c=[i for i in range(3) if fr[i]>.5]; c=max(c,key=lambda i:n[i].real); N_=nx*ny; Ix=np.abs(v[:N_,c]).reshape(ny,nx)**2; Iy=np.abs(v[N_:,c]).reshape(ny,nx)**2; I=Ix+Iy; dx=X[1]-X[0]; dy=Y[1]-Y[0]; x=X[:-1]+dx/2; y=(Y[:-1]+Y[1:])/2; P_=I.sum()*dx*dy*n[c].real; core=abs(y)<h/2; r=[]
            for s_ in (-1,1):
                k=np.argsort(abs(x-s_*W/2))[:2]; q=I[np.ix_(core,k)]; u=s_*x-W/2; r.append([q.max(1).sum(),q[:,0].sum(),q[:,1].sum(),I[np.ix_(core,(u>0)&(u<.1))].sum()*dx/.1,I[np.ix_(core,(u<0)&(u>-.1))].sum()*dx/.1])
            o[W]=np.array(r).sum(0)*dy/P_; print('FLAT ROUGH2 d',d,'width',W,'n %.6f'%n[c].real,'dx %.4f'%dx,np.array2string(o[W],precision=5),'%.0fs'%(time.time()-T0),flush=True)
        print('FLAT ROUGH2 d',d,'ratios: larger cell, two cells, strip outside, strip inside',np.array2string(o[1.2]/o[3.6],precision=3),flush=True)
if part=='slab':
    # independent check: effective-index slab, TM-like lateral mode; intensity at the wall over power
    from scipy.optimize import brentq
    nf,nc=nsin(lam),nox(lam); nf=float(np.real(nf)); nc=float(np.real(nc)); f=lambda n: math.tan(k0*math.sqrt(nf**2-n**2)*h/2)-math.sqrt(n**2-nc**2)/math.sqrt(nf**2-n**2); ns=brentq(f,nc+1e-9,1.6)
    for tm in (0,1):
        o={}
        for W in (1.2,3.6):
            r=(ns/nc)**2 if tm else 1.; lo=max(nc,math.sqrt(max(ns**2-(math.pi/(k0*W))**2,0)))+1e-9; g=lambda n: math.tan(k0*math.sqrt(ns**2-n**2)*W/2)-r*math.sqrt(n**2-nc**2)/math.sqrt(ns**2-n**2); n=brentq(g,lo,ns-1e-12); K=k0*math.sqrt(ns**2-n**2); q=k0*math.sqrt(n**2-nc**2); c2=math.cos(K*W/2)**2; o[W]=c2/(W/2+math.sin(K*W)/2/K+c2/q); print('FLAT SLAB tm',tm,'width',W,'n %.5f'%n,'slab index %.5f'%ns)
        print('FLAT SLAB tm',tm,'ratio of the wall intensity %.3f'%(o[1.2]/o[3.6]))

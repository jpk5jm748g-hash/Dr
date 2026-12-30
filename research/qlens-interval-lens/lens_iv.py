"""Interval evaluation of the defects of the 780-nm lens (Table 104.1).
The trial field is defined by binary numbers.  Transverse: psi = x^m g(t), t = (r/a)^2, g a spline of degree 9 in t (continuous first derivative at the cut radius,
smooth elsewhere); along z: quintic Hermite polynomials between 1441 planes; density: spline of the same kind; cut: polynomials of degree 21 in t.
The complete paraxial defect (Laplacian + k^2 chi + 2 i k d/dz) of this field is evaluated pointwise in ball arithmetic, so the error of the wave itself is part
of the bound.  In t all integrands are polynomials of degree <= 63: 32-point Gauss rules are exact.  In z the remainder is bounded on Bernstein ellipses."""
import sys,os,json,math,time,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..','qlens-lens-density')]
import lens as L, scipy.linalg as sl; from ball import *; from numpy.polynomial import legendre as Lg
from math import factorial
k,a,W,chi0,xc,om,sig=L.k,L.a,L.W,L.chi0,L.xc,L.om,L.sig; DEG=9; T1,WS=.955,.008; DMIN=.016; LEB=9.;  # LEB: bound of the Lebesgue constant of up to 20 Gauss nodes
TC=xc*xc; TE=6.76
def breaks():
    b=list(np.arange(0,.88,.055)); d=TC-b[-1]; 
    while d>DMIN: d*=.7; b.append(TC-d)
    o=[TC]; h=DMIN
    while o[-1]+h<TE-.1: o.append(o[-1]+h); h=min(h*1.35,.3)
    return np.array(b+o+[TE]),len(b)
BR,IC=breaks()
def knots(ends): return np.concatenate([[BR[0]]*(DEG+1),BR[1:IC],[BR[IC]]*(DEG-1),BR[IC+1:-1],[BR[-1]]*(DEG+1)])
KN=knots(0)
def bspl(i,t,kn=KN,deg=DEG):
    """values and first two derivatives of the B-splines on break interval i (balls); recurrence with non-negative terms"""
    kn=np.asarray(kn); mu=np.searchsorted(kn,(BR[i]+BR[i+1])/2)-1; N={0:{mu:B(np.ones(t.shape))}}
    for d in range(1,deg+1):
        N[d]={}
        for j in range(mu-d,mu+1):
            v=None
            if j in N[d-1] and kn[j+d]>kn[j]: v=(t-kn[j])*N[d-1][j]/(B(np.array(kn[j+d]))-kn[j])
            if j+1 in N[d-1] and kn[j+d+1]>kn[j+1]: q=(kn[j+d+1]-t)*N[d-1][j+1]/(B(np.array(kn[j+d+1]))-kn[j+1]); v=q if v is None else v+q
            N[d][j]=v
    def der(d,j,o):
        if o==0: return N[d].get(j)
        v=None; x=der(d-1,j,o-1); y=der(d-1,j+1,o-1)
        if x is not None and kn[j+d]>kn[j]: v=d*x/(B(np.array(kn[j+d]))-kn[j])
        if y is not None and kn[j+d+1]>kn[j+1]: q=-d*y/(B(np.array(kn[j+d+1]))-kn[j+1]); v=q if v is None else v+q
        return v
    J=list(range(mu-deg,mu+1)); s=lambda o:B(np.array([der(deg,j,o).m for j in J]),np.array([der(deg,j,o).r for j in J])); return J[0],s(0),s(1),s(2)
def leg(c,s):
    P=legendre(len(c)-1,s); o=B(np.zeros(s.shape))
    for q,p in zip(c,P): o=o+float(q)*p
    return o
def rem_(rho,N): return 64/15*rho**(2-2*N)/(1-rho**-2)*1.000001
def hermite(t):   # quintic Hermite basis on [0,1]: values and derivatives; order y0,y0',y0'',y1,y1',y1''
    p=[[1,0,0,-10,15,-6],[0,1,0,-6,8,-3],[0,0,.5,-1.5,1.5,-.5],[0,0,0,10,-15,6],[0,0,0,-4,7,-3],[0,0,0,.5,-1,.5]]; v=[];d=[]
    for c in p:
        x=B(np.zeros(t.shape)); y=B(np.zeros(t.shape))
        for q in range(5,-1,-1): y=y*t+x; x=x*t+float(c[q])
        v.append(x); d.append(y)
    return v,d
def run(name,shape,taper,scales,ws,nu=0.,NZ=20,rep=1.05,nsub=4,DZ=None):
    t0=time.time(); nz=DZ or 1440; zz=np.linspace(-18e-3,18e-3,nz+1); dz=zz[1]-zz[0]; gx,gw=gauss(32); gz,gwz=gauss(NZ); K2=k*k; out=[];phases=[]; nb=len(KN)-DEG-1; T=[]
    # the wave is computed with a density that levels off for t > 0.95 (the true one stays in the defect); density: spline in t inside the cut radius; outside, where the trial field vanishes in the bore, a continuation that only shapes the wave
    from scipy.interpolate import make_interp_spline
    kd=np.concatenate([[BR[0]]*(DEG+1),BR[1:IC],[BR[IC]]*(DEG+1)]); nd=len(kd)-DEG-1; gr=np.array([np.mean(kd[j+1:j+DEG+1]) for j in range(nd)]); ds=make_interp_spline(gr,shape(np.sqrt(gr)),k=DEG,t=kd); dc=ds.c
    tt=np.linspace(0,TC,4001); dev=np.max(np.abs(ds(tt)-shape(np.sqrt(tt)))/np.maximum(shape(np.sqrt(tt)),1)); e_=float(ds(TC)); f_=float(ds.derivative()(TC))
    for i in range(len(BR)-1):
        t=inp((BR[i+1]-BR[i])/2)*(gx+1)+float(BR[i]); w=gw*inp((BR[i+1]-BR[i])/4); j0,b0,b1,b2=bspl(i,t); inn=i<IC; j1,s0,_,_=bspl(i,t,kd) if inn else (0,None,0,0)
        sh=matmul(B(dc[j1:j1+DEG+1][None]),s0)[0] if inn else B(e_+f_*.03*np.tanh((t.m-TC)/.03)); sw=shape(np.sqrt(T1-WS*np.logaddexp(0,(T1-t.m)/WS))); T.append(dict(sw=sw,t=t,w=w,j=j0,b=(b0,b1,b2),inn=inn,sh=sh,i=i))
    ax=lambda z:.5*(np.tanh((z+L.L/2)/(taper/4))-np.tanh((z-L.L/2)/(taper/4)))
    dax=lambda z:.5*(1/np.cosh((z+L.L/2)/(taper/4))**2-1/np.cosh((z-L.L/2)/(taper/4))**2)/(taper/4)
    for m in MS:
        M=np.zeros((nb,nb)); K=M.copy(); X=M.copy(); rhs=[np.zeros(nb,complex) for _ in range(2)]
        for D in T:
            sl_=slice(D['j'],D['j']+DEG+1); b0,b1,b2=[q.m for q in D['b']]; t=D['t'].m; w=D['w'].m*t**m; M[sl_,sl_]+=(b0*w)@b0.T; K[sl_,sl_]+=(4*b1*w*t)@b1.T; X[sl_,sl_]+=(b0*w*D['sw'])@b0.T
            for q,z in enumerate((-18e-3,18e-3)): rhs[q][sl_]+=(b0*D['w'].m*np.sqrt(t)**m)@L.beam(m,z,np.sqrt(t))
        fr=np.arange(nb-3); M,K,X=M[:nb-3,:nb-3],K[:nb-3,:nb-3],X[:nb-3,:nb-3]; rhs=[q[:nb-3] for q in rhs]     # value and two derivatives vanish at the outer end
        Ch=np.linalg.cholesky(M); Ci=sl.solve_triangular(Ch,np.eye(len(M)),lower=True); Ko=Ci@K@Ci.T/(2*k*a*a); Xo=Ci@X@Ci.T; kv,KV=np.linalg.eigh(Ko); xv,XV=np.linalg.eigh(Xo); y0=Ci@rhs[0]
        # cut functions (floating point; they define the cut)
        n=22; s=2*(L.rc/xc)**2-1; q=4*L.rc/xc**2; A=[];b1=[];b2=[];V=[]
        for j in range(n):
            c=np.zeros(j+1);c[j]=1;p=Lg.legval(s,c);d1=Lg.legval(s,Lg.legder(c)) if j else 0*s;d2=Lg.legval(s,Lg.legder(c,2)) if j>1 else 0*s
            lap=L.rc**m*(4/xc**2*d1+q*q*d2+(2*m+1)*4/xc**2*d1); V.append(L.rc**m*p); A.append(lap-(4/W**2*(shape(L.rc)-shape(np.array([1e-6])))/L.lam14-4*(m+1)/W)*L.rc**m*p); b1.append(1.); b2.append(2/TC*(Lg.legval(1.,Lg.legder(c)) if j else 0.))
        A=np.array(A).T*np.sqrt(L.wrc)[:,None]; V=np.array(V); Cn=np.array([b1,b2,list(V@(L.wrc*L.rc**m*np.exp(-L.rc**2/W)))]); Z=np.linalg.svd(Cn)[2][3:].T; cc=[]
        for r_ in ([1.,0,0],[0,1.,0]): c0=np.linalg.lstsq(Cn,np.array(r_),rcond=None)[0]; y=np.linalg.lstsq(A@Z,-A@c0,rcond=None)[0]; cc.append(c0+Z@y)     # g(TC)=1,g'(TC)=0 ; g=0,g'=1 (derivative in t)
        mis=0.
        for cv,(v0,v1) in zip(cc,((1.,0.),(0.,1.))): mis=max(mis,abs(math.fsum(cv)-v0),abs(math.fsum(cv*np.array([j*(j+1)/TC for j in range(n)]))-v1))
        mis=mis*1.01+1e-15
        for D in T:
            tm=B(np.ones(32)); 
            for _ in range(m): tm=tm*D['t']
            D['wm']=D['w']*tm
            if D['inn']:
                ss=2*D['t']/(inp(xc)*inp(xc))-1; PL=legendre(n-1,ss); D1=[B(np.zeros(32)),B(np.ones(32))]; D2=[B(np.zeros(32)),B(np.zeros(32))]
                for j in range(1,n-1): D1.append(D1[j-1]+(2*j+1)*PL[j]); D2.append(D2[j-1]+(2*j+1)*D1[j])
                xi=2/(inp(xc)*inp(xc)); D['ph']=[];D['lp']=[]
                for cv in cc:
                    o=B(np.zeros(32)); l=B(np.zeros(32))
                    for j in range(n): o=o+float(cv[j])*PL[j]; l=l+float(cv[j])*(4*(m+1)*xi*D1[j]+4*D['t']*xi*xi*D2[j])
                    D['ph'].append(o); D['lp'].append(l)
            D['lap']=4*D['t']*D['b'][2]+4*(m+1)*D['b'][1]
        # value and t-derivative of g at TC: from the last inner interval
        _,e0,e1,_=bspl(IC-1,B(np.array([TC]))); je=T[IC-1]['j']; res=[];Ts=[]; ka2=2j*k*a*a
        for f,wt in zip(scales,ws):
            # fourth-order commutator-free Magnus steps with full matrix exponentials (only the size of the defect depends on this choice)
            C=np.zeros((nz+1,len(M)),complex); C[0]=y0; hh=dz/nsub; psi=y0.copy(); va0=1j*k/2*chi0*f*(1-1j*nu); free=(KV*np.exp(-1j*kv*dz))@KV.T; vr=k/2*chi0*f; decay=lambda h:(XV*np.exp(vr*nu*h*xv))@XV.T; ident=np.eye(len(M))
            def ex(a_,b_,h):     # exp(-i h (a Ko - b vr (1-i nu) Xo)) from the eigenvectors of the Hermitian part; absorption by a symmetric product
                w_,Q_=np.linalg.eigh(a_*Ko-b_*vr*Xo); E_=(Q_*np.exp(-1j*h*w_))@Q_.T
                if nu: s_=decay(h*b_/2); E_=s_@E_@s_
                return E_
            full=ex(1.,1.,dz); q3=math.sqrt(3)/6; p1,p2=.25+q3,.25-q3
            for i in range(nz):
                z=zz[i]; s0_,s1_=ax(z),ax(z+dz)
                if max(s0_,s1_)<1e-14: psi=free@psi
                elif min(s0_,s1_)>1-1e-14: psi=full@psi
                else:
                    for q_ in range(nsub): A1,A2=ax(z+(q_+.5-q3)*hh),ax(z+(q_+.5+q3)*hh); psi=ex(.5,p1*A1+p2*A2,hh)@psi; psi=ex(.5,p2*A1+p1*A2,hh)@psi
                C[i+1]=psi
            va=1j*k/2*chi0*f*(1-1j*nu); az,daz=ax(zz)[:,None],dax(zz)[:,None]; dC=-1j*C@Ko+az*va*(C@Xo); ddC=-1j*dC@Ko+az*va*(dC@Xo)+daz*va*(C@Xo)
            Ts.append(np.vdot(Ci@rhs[1],C[-1])); C,dC,ddC=[q@Ci for q in (C,dC*dz,ddC*dz*dz)]; pad=np.zeros((nz+1,3)); C,dC,ddC=[np.hstack([q,pad]) for q in (C,dC,ddC)]; ga=0.; remz=0.; edge=0.; part=np.zeros(3)
            tb=gz*.5+.5; hv,hd=hermite(tb); hv=B(np.array([q.m for q in hv]).T,np.array([q.r for q in hv]).T); hd=B(np.array([q.m for q in hd]).T,np.array([q.r for q in hd]).T); R_=lambda b:b.resh(-1,1)
            DZR={};DX={}
            for i in range(nz):
                z0,z1=zz[i],zz[i+1]; Y=np.stack([C[i],dC[i],ddC[i],C[i+1],dC[i+1],ddC[i+1]]); c=matmul(hv,B(Y)); d=matmul(hd,B(Y))*(1/inp(dz)); z=tb*inp(dz)+inp(z0); zm=(z0+z1)/2; sgn=1. if zm>0 else -1.; mid=abs(zm)<8e-3-1e-9
                axb=B(.5*(np.tanh((z.m+L.L/2)/(taper/4))-np.tanh((z.m-L.L/2)/(taper/4))),(z.r+1e-17)/(taper/4)+8*U); pot=axb*(K2*chi0*f*(1-1j*nu)*a*a)
                if mid: S=B(np.zeros(NZ)); dS=B(np.zeros(NZ))
                else: q_=(sgn*z-inp(8e-3))/inp(10e-3); S=q_*q_*(3-2*q_); dS=6*q_*(1-q_)/inp(10e-3)*sgn
                cl=slice(je,je+DEG+1); v,s_=matmul(c[:,cl],e0),matmul(c[:,cl],e1); dv,dsl=matmul(d[:,cl],e0),matmul(d[:,cl],e1); ed=(v.up()+s_.up()+(dv.up()+dsl.up())*1e-3); edge=max(edge,float(ed.max())); I=0.
                rho=5. if taper>4e-4 else 3.; hf=dz/2; bb=(rho-1/rho)/2*hf; yy=bb/(taper/4); assert yy<1.45,yy; th=max(1.,math.tan(yy)); Mz=0.; flat=max(ax(z0),ax(z1))<1e-14 or min(ax(z0),ax(z1))>1-1e-14; pa=abs(K2*chi0*f*(1-1j*nu)*a*a); dg=5 if mid else 8
                for D in T:
                    if mid and not D['inn']: continue
                    jl=slice(D['j'],D['j']+DEG+1); c_,d_=c[:,jl],d[:,jl]; ps=matmul(c_,D['b'][0]); La=matmul(c_,D['lap'])+ka2*matmul(d_,D['b'][0]); G=0.
                    if D['inn']:
                        po=R_(pot)*D['sh'].resh(1,-1); La=La+po*ps; ph=v*D['ph'][0].resh(1,-1)+s_*D['ph'][1].resh(1,-1); dp=dv*D['ph'][0].resh(1,-1)+dsl*D['ph'][1].resh(1,-1); Lp=v*D['lp'][0].resh(1,-1)+s_*D['lp'][1].resh(1,-1)+po*ph+ka2*dp
                        F=La-(1-R_(S))*Lp+(ka2*R_(dS))*ph; F=B(F.m,F.r+mis*ed*1e5)
                        G=(D['sh'].resh(1,-1)*(ps-(1-R_(S))*ph)).up()*pa
                        R0=usum((R_(gwz)*D['wm'].resh(1,-1)).up()*La.up()**2); part[0]+=R0*dz/2; DZR[i]=DZR.get(i,0)+R0*dz/2; DX[D['i']]=DX.get(D['i'],0)+R0*dz/2
                    else: F=R_(S)*La+(ka2*R_(dS))*ps
                    if D['inn']: part[1]+=usum((R_(gwz)*D['wm'].resh(1,-1)).up()*(F-La).up()**2)*dz/2
                    I+=usum((R_(gwz)*D['wm'].resh(1,-1)).up()*F.up()**2); Mz+=0. if flat else float(D['wm'].up()@np.max((LEB*rho**dg)*(F.up()+(1+th)*G),0)**2)
                remz+=Mz*rem_(rho,NZ)*hf; ga+=I*(dz/2)*(1+1e-12)
            q=a**-4*k**-4*(1+1e-12)
            if os.environ.get('DIAG'): print([(round(zz[i]*1e3,2),'%.0e'%(v*q)) for i,v in list(DZR.items())[::30]]); print([(round(BR[i],3),'%.0e'%(v*q)) for i,v in DX.items()])
            res.append(((ga+remz)*q,remz*q,part[0]*q,part[1]*q))
        G=sum(w_*g_[0] for w_,g_ in zip(ws,res)); out.append(G); phases.append(sum(w_*t_ for w_,t_ in zip(ws,Ts)))
        print('LENS',name,'density spline: deviation %.0e'%dev,'m',m,'int |g|^2 <= %.4e'%G,'part of the wave itself %.1e'%max(g_[2] for g_ in res),'cut alone, inside %.3e'%max(g_[3] for g_ in res),'z-remainder %.1e'%max(g_[1] for g_ in res),'mismatch %.0e'%mis,'%.0fs'%(time.time()-t0),flush=True)
    if len(MS)<3: print('LENS PART',name,'m',MS,'bound',[1.7724539*k*om*sig*rep*g for g in out],'T',phases,flush=True); return
    F=1.7724539*k*om*sig*rep; b=[F*g for g in out]; print('LENS RESULT',json.dumps(dict(name=name,bounds=b,sum=b[0]+2*b[1]+b[2],phase_10=float(np.angle(phases[1]/phases[0])),phase_11=float(np.angle(phases[2]/phases[0])),sec=time.time()-t0)),flush=True)
if __name__=='__main__':
    q=sys.argv[1]; one=([1.],[1.]); MS=[int(c) for c in (sys.argv[2] if len(sys.argv)>2 else '012')]; ts=np.linspace(-3.3,3.3,13)*sig; w=np.exp(-ts**2/2/sig**2); w=w/w.sum(); kw={}
    if q=='0': run('design parabola',L.par,.2e-3,*one,DZ=2880)
    if q=='1': run('discharge, ends 0.5 mm',L.nprof,.5e-3,*one)
    if q=='2': run('discharge, ends 1 mm',L.nprof,1e-3,*one)
    if q=='3': run('discharge, absorption',L.nprof,1e-3,*one,nu=2.5e-8/1.6e-4)
    if q=='4': run('density rises',L.nprof,1e-3,[1+.1*t/.5e-6 for t in ts],w)
    if q=='5': run('density maximum',L.nprof,1e-3,[1-.1*(t/.5e-6)**2 for t in ts],w)

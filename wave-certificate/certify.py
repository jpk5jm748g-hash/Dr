"""Rigorous heave coefficients of the half-torus hull and the submerged sphere at a complex frequency.
Trial fields: exact finite-depth axisymmetric ring sources (coefficients from a floating least-squares fit).
The fit needs no trust. Boundary residual, flux and force integrals are enclosed in ball arithmetic (Arb),
Gauss rules carry explicit Bernstein-ellipse error bounds, and Theorem F.32 bounds the error of the result."""
import sys,time,math,cmath
import numpy as np, trial
from flint import arb,acb,ctx
ctx.prec=120
PI=arb.pi(); U=1.05                       # U: safety factor on the few bounds evaluated in doubles
def rat(s): p,_,q=s.partition('/'); return arb(p)/arb(q or 1)
R0,c0,a3,zc,h=arb(5),arb(3)/2,arb(3),arb(-8),arb(25); rho=arb(1025); g=arb(981)/100
def ab(x): return float(abs(x).upper())*(1+1e-12)
def rad(e): return acb(arb(0,e),arb(0,e))
_g={}
def gauss(n):
    if n not in _g: _g[n]=[arb.legendre_p_root(n,k,weight=True) for k in range(n)]
    return _g[n]
def gerr(M,ro,n): return 64/15*M*ro**(-2*(n-1))/(1-ro**-2)*U
def J(n,x): return acb(x).bessel_j(arb(n)).real
def F21(p,q,c,x): return acb(x).hypgeom_2f1(p,q,c).real
F14,F34,F54,F74=arb(1)/4,arb(3)/4,arb(5)/4,arb(7)/4
def selftest():
    assert abs(float(J(0,arb(1)))-0.7651976865579666)<1e-14 and abs(float(J(1,arb(2)))-0.5767248077568734)<1e-14
    assert abs(float(F21(F14,F34,arb(1),arb(1)/2))-float(trial.hyp2f1(.25,.75,1,.5)))<1e-13
    assert abs(sum(float(w) for x,w in gauss(24))-2)<1e-13
def coef(q,nu):
    """acb coefficients of e^{q(z+z')}, f-terms and bed term, as in trial.py"""
    f=(-q*h).exp(); e=f*f
    if nu is None: M=1/(1+e); return e*M,-f*M,M
    D=(q-nu)-(q+nu)*e; return (2*nu+(q+nu)*e)/D,(q+nu)/D*f,(q-nu)/D
def ratio(q,nu):
    """the middle coefficient without its factor f"""
    e=(-2*q*h).exp(); return -1/(1+e) if nu is None else (q+nu)/((q-nu)-(q+nu)*e)
def main(T,frac):
    t0=time.time(); selftest(); inf=T=='inf'
    if inf: nu=None; nf=None; s=acb(1)
    else:
        om=2*PI/rat(T); sg=om*rat(frac); s=acb(sg,om); nu=-s*s/g; nf=complex(float(nu.real),float(nu.imag))
    kw=dict(m=70,d=.33,dw=.08,mind=.12); MIND=.12; Q=300.; nq=24; nt=32; nuq=90; rq=3.; rt=2.5; ru=1.35
    Bf,src,X,_,_,_,kap=trial.solve(nf,**kw); m=len(src); mh=kw['m']; X=np.array(X,complex)
    if inf: X=X.real+0j
    sp=[mh//2,mh+10]                       # sources used to cancel the net flux
    cols=4; Xc=[[acb(X[i,0].real,X[i,0].imag),acb(X[i,1].real,X[i,1].imag),acb(1 if i==sp[0] else 0),acb(1 if i==sp[1] else 0)] for i in range(m)]
    Sab=np.abs(X); Sab=np.concatenate([Sab,np.eye(m)[:,sp]],1)   # |coefficients| for the four columns
    rs=[arb(float(x)) for x in src[:,0]]; zs=[arb(float(x)) for x in src[:,1]]; zf=src[:,1]; rf=src[:,0]
    # ---- body nodes
    pts=[]; b=trial.breaks(); panels=[]
    for l,u in zip(b[:-1],b[1:]):
        L=-PI if abs(l+math.pi)<1e-12 else arb(float(l)); V=arb(0) if abs(u)<1e-12 else arb(float(u))
        hw=(V-L)/2; md=(V+L)/2; panels.append((float(md),float(hw),len(pts)))
        for x,w in gauss(nt):
            t=md+hw*x; c,sn=t.cos(),t.sin(); r=R0+c0*c; pts.append((r,c0*sn,c,sn,w*hw*2*PI*r*c0,0))
    nh=len(pts)
    for x,w in gauss(nuq):
        q=(1-x*x).sqrt(); pts.append((a3*q,zc+a3*x,q,x,w*2*PI*a3*a3,1))
    # ---- q panels
    k=kap; kr,ki=k.real,max(abs(k.imag),1e-9); e=kr;d=ki;bq=[kr]
    while e<.5: e=min(e+d,.5);bq.append(e);d=min(2*d,.5)
    e=kr;d=ki;lo=[]
    while e>0: e=max(e-d,0.);lo.append(e);d*=2
    bq=lo[::-1]+bq
    while bq[-1]<Q: bq.append(bq[-1]+.5)
    Aq,Bq=(rq+1/rq)/2,(rq-1/rq)/2; Eq=np.zeros(cols); csup=[]
    for l,u in zip(bq[:-1],bq[1:]):
        md,hw=(l+u)/2,(u-l)/2; x0,x1,y=md-hw*Aq*1.0001,md+hw*Aq*1.0001,hw*Bq*1.0001; K=1 if l>2 else 8
        ca=cb=cc=0.
        for i in range(K):
            for j in range(-K,K):
                bx=acb(arb(x0+(i+.5)*(x1-x0)/K,(x1-x0)/K*.5000001),arb((j+.5)*y/K,y/K*.5000001))
                if K==1: bx=acb(arb((x0+x1)/2,(x1-x0)*.5000001),arb(0,y))
                A,Bc,Cc=coef(bx,nu); ca=max(ca,ab(A)); cb=max(cb,ab(ratio(bx,nu))); cc=max(cc,ab(Cc))
                if K==1: break
            if K==1: break
        assert math.isfinite(ca+cb+cc),('zero of the dispersion function not excluded',l,u)
        csup.append((l,u,ca,cb,cc))
        xm=max(x0,0.); neg=max(-x0,0.); qa=math.hypot(max(abs(x0),abs(x1)),y); gr=np.exp(y*(6.5+rf)+50*neg)
        B=(ca*np.exp(xm*zf)+cb*(np.exp(-xm*(25+25+zf))+np.exp(xm*(zf-25-14)))+cc*np.exp(-xm*(14+25+zf)))*gr*2*max(qa,1.)
        Eq+=hw*gerr(1.,rq,nq)*(B@Sab)
    def tail(gap,extra):   # integral beyond Q for real q; coefficients there are at most 2 (checked below)
        G=-(zf+extra); assert G.min()>0; return U*8*(np.exp(-Q*G)*(Q/G+1/G**2)+np.exp(-9*Q)*Q)@Sab
    assert max(max(c[2:]) for c in csup if c[0]>Q-5)<2; Eq+=tail(0,0.); Eq=Eq/(4*math.pi)*U
    # ---- crude sup bounds of potential and normal derivative on the complex ellipses of the body panels
    def qcrude(Zp,zlo):    # sup over x of the q-integral: Zp>=Re z+|Im r|, zlo<=Re z-|Im r|
        o=np.zeros(m)
        for l,u,ca,cb,cc in csup:
            u_=max(u,1.); o+=(u-l)*2*u_*(ca*np.exp(l*(zf+Zp) if True else 0)+cb*(np.exp(-l*(50+zf-Zp))+np.exp(l*(zf-50-zlo)))+cc*np.exp(-l*(50+zlo+zf)))
        return o@Sab+tail(0,max(Zp,0.))
    def direct(rr,zr,Y):   # rr,zr real part of the point (arrays), Y bound of the imaginary part; returns sup of |1/d| and |grad 1/d|
        o1=np.zeros(m);o2=np.zeros(m)
        for zz in(zf,-zf):
            D=np.hypot(rr[:,None]-rf,zr[:,None]-zz)-Y[1][:,None]; assert (D>Y[0][:,None]).all(),'ellipse reaches a source'
            q=D**2-Y[0][:,None]**2; o1=o1+(1/np.sqrt(q)).max(0); o2=o2+(np.sqrt(D**2+Y[0][:,None]**2)/q**1.5).max(0)
        return o1@Sab,o2@Sab
    MG=[];MN=[]
    A_,B_=(rt+1/rt)/2,(rt-1/rt)/2
    for md,hw,_ in panels:
        n1,n2=60,12; x=md+hw*A_*1.0001*((np.arange(n1)+.5)/n1*2-1); y=hw*B_*1.0001*((np.arange(n2)+.5)/n2); X1,Y1=np.meshgrid(x,y); X1=X1.ravel();Y1=Y1.ravel()
        rc=math.hypot(hw*A_/n1,hw*B_/n2/2)*1.001*1.5*math.cosh(hw*B_*1.001)*1.5
        re_r=5+1.5*np.cos(X1)*np.cosh(Y1); im=1.5*np.sinh(Y1); re_z=1.5*np.sin(X1)*np.cosh(Y1); imr=1.5*np.abs(np.sin(X1))*np.sinh(Y1)
        d1,d2=direct(re_r,re_z,(im+rc,np.full_like(im,rc))); Zp=(re_z+imr).max()+2*rc; qc=qcrude(Zp,-1.8); nn=1.5
        MG.append(U*(d1+qc)/(4*math.pi)); MN.append(U*nn*(d2+qc)/(4*math.pi)+1.5)
    et=math.log(ru); th=np.linspace(0,math.pi,2001); lip=3*math.cosh(et)*math.pi/2000
    d1=d2=0
    for y in np.linspace(0,et,41):
        c=np.cosh(y); p,q=direct(3*np.sin(th)*c,-8+3*np.cos(th)*c,(np.full(2001,3*math.sinh(y)+lip+3*math.cosh(et)*et/40),np.full(2001,lip+3*math.cosh(et)*et/40))); d1=np.maximum(d1,p);d2=np.maximum(d2,q)
    qc=qcrude(-8+3*math.cosh(et)+3*math.sinh(et),-8-3*math.cosh(et)-3*math.sinh(et)); MGs=U*(d1+qc)/(4*math.pi); MNs=U*1.5*(d2+qc)/(4*math.pi)+1.5
    # ---- transforms of the sources at the q nodes
    qs=[]
    for l,u in zip(bq[:-1],bq[1:]):
        L,V=arb(l),arb(u); hw=(V-L)/2; md=(V+L)/2
        for x,w in gauss(nq): qs.append((md+hw*x,w*hw))
    up=[];dn=[]
    for q,w in qs:
        A,Bc,Cc=coef(acb(q),nu); ua=[acb(0)]*cols; da=[acb(0)]*cols
        for i in range(m):
            j0=J(0,q*rs[i]); ep=(q*zs[i]).exp(); em=(-q*(zs[i]+h)).exp(); p=(A*ep+Bc*em)*j0; dd=(Bc*ep+Cc*em)*j0
            for c in (0,1): ua[c]+=p*Xc[i][c]; da[c]+=dd*Xc[i][c]
            if i==sp[0]: ua[2]=p;da[2]=dd
            if i==sp[1]: ua[3]=p;da[3]=dd
        up.append([w*x for x in ua]); dn.append([w*x for x in da])
    print('q nodes',len(qs),'body nodes',len(pts),'q-quadrature and tail error',Eq[:2],'t',round(time.time()-t0),flush=True)
    # ---- potential and normal derivative at the body nodes
    sgn=-1 if inf else 1; phi=[];dnp=[]
    for r,z,nr,nz,w,bd in pts:
        G=[acb(0)]*cols;N=[acb(0)]*cols
        for i in range(m):
            gi=arb(0);ni=arb(0)
            for sg2,zz in((1,zs[i]),(sgn,-zs[i])):
                dz=z-zz; TT=r*r+rs[i]*rs[i]+dz*dz; Y=2*r*rs[i]/TT; X2=Y*Y; Fv=F21(F14,F34,arb(1),X2); Fp=arb(3)/16*F21(F54,F74,arb(2),X2); rt_=TT.sqrt(); T3=TT*rt_
                GT=-Fv/(2*T3)-2*X2*Fp/T3; GP=GT+4*rs[i]*rs[i]*Fp/(TT*T3)
                gi+=sg2*Fv/rt_; ni+=sg2*(2*r*nr*GP+2*dz*nz*GT)
            for c in(0,1): G[c]+=gi*Xc[i][c]; N[c]+=ni*Xc[i][c]
            if i==sp[0]: G[2]=acb(gi);N[2]=acb(ni)
            if i==sp[1]: G[3]=acb(gi);N[3]=acb(ni)
        for (q,_),ua,da in zip(qs,up,dn):
            x=q*r; j0,j1=J(0,x),J(1,x); ep=(q*z).exp(); em=(-q*(z+h)).exp()
            g1,g2=j0*ep,j0*em; n1=q*ep*(nz*j0-nr*j1); n2=-q*em*(nz*j0+nr*j1)
            for c in range(cols): G[c]+=g1*ua[c]+g2*da[c]; N[c]+=n1*ua[c]+n2*da[c]
        phi.append([G[c]/(4*PI)+rad(Eq[c]) for c in range(cols)]); dnp.append([N[c]/(4*PI)+rad(Eq[c]) for c in range(cols)])
    print('fields done t',round(time.time()-t0),flush=True)
    WH=2*math.pi*6.9*1.5*1.2; WS=2*math.pi*9
    def integ(fun,bd,Mf):  # Gauss sum over body bd plus error; Mf(MG,MN) bounds the integrand without the weight
        o=acb(0)
        for i,p in enumerate(pts):
            if p[5]==bd: o+=fun(i)*p[4]
        er=sum(hw*gerr(Mf(MG[k],MN[k])*WH,rt,nt) for k,(md,hw,_) in enumerate(panels)) if bd==0 else gerr(Mf(MGs,MNs)*WS,ru,nuq)
        return o+rad(er*U)
    print('sup bounds hull',max(x[0] for x in MN),'sphere',MNs[0],flush=True)
    # ---- cancel the net flux exactly
    res=lambda i,j: dnp[i][j]-(pts[i][3] if pts[i][5]==j else 0)
    fl=[[integ(lambda i:res(i,j),bd,lambda G,N:N[j]) for j in(0,1)] for bd in(0,1)]; Ph=[[integ(lambda i:dnp[i][2+c],bd,lambda G,N:N[2+c]) for c in(0,1)] for bd in(0,1)]
    det=Ph[0][0]*Ph[1][1]-Ph[0][1]*Ph[1][0]; dl=[[-(Ph[1][1]*fl[0][j]-Ph[0][1]*fl[1][j])/det,-(Ph[0][0]*fl[1][j]-Ph[1][0]*fl[0][j])/det] for j in(0,1)]
    db=[[ab(x) for x in y] for y in dl]; print('flux corrections',db)
    rr=[[res(i,j)+dl[j][0]*dnp[i][2]+dl[j][1]*dnp[i][3] for j in(0,1)] for i in range(len(pts))]
    ph=[[phi[i][j]+dl[j][0]*phi[i][2]+dl[j][1]*phi[i][3] for j in(0,1)] for i in range(len(pts))]
    bN=lambda N,j:N[j]+db[j][0]*N[2]+db[j][1]*N[3]
    lam=[arb(8)/65,(arb(125)/27-1)/(3*(1+arb(125)/54))]
    n2=[[integ(lambda i:rr[i][j]*rr[i][j].conjugate(),bd,lambda G,N:bN(N,j)**2).real for bd in(0,1)] for j in(0,1)]
    Nr=[((n2[j][0]/lam[0]+n2[j][1]/lam[1]).upper()).sqrt() for j in(0,1)]
    print('residual relative to normal velocity',[float((n2[0][0]+n2[0][1]).sqrt()/(15*PI*PI/2).sqrt()),float((n2[1][0]+n2[1][1]).sqrt()/(12*PI).sqrt())])
    fac=rho*(1 if inf else abs(s)**2/s.real); pre=rho*(1 if inf else s); Z=[[None]*2 for _ in(0,1)]
    for kk in(0,1):
        for j in(0,1):
            I1=integ(lambda i:ph[i][j]*pts[i][3],kk,lambda G,N:1.5*bN(G,j)); I2=sum((integ(lambda i:rr[i][j]*ph[i][kk],bd,lambda G,N:bN(N,j)*bN(G,kk)) for bd in(0,1)),acb(0))
            zz=pre*(I2-I1); E=float((fac*Nr[j]*Nr[kk]).upper()); Z[kk][j]=zz
            print('RESULT',T,frac,'entry',kk+1,j+1,'centre',zz.real.str(12,radius=True),zz.imag.str(12,radius=True),'theorem F.32 radius %.6e'%E)
    print('seconds',round(time.time()-t0))
if __name__=='__main__': main(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else '0')

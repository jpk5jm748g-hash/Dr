"""Causal thermostat of the Daejeon office on real weather years, against a dual lower bound that knows the whole year.
Building model, optical policy and constants as in Chapter 1 (two zones, selected design 218 with duct scale 1.25).
Weather: TMYx file (check of the printed values) and hourly ERA5 reanalysis for 2001-2025 from the Open-Meteo archive."""
import sys,io,csv,json,zipfile,hashlib,urllib.request,time,itertools,datetime,numpy as np
from numba import njit
from scipy import sparse
from scipy.optimize import linprog
RHO=1.2;CP=1006.;LV=2.45e6;V=600.;C=5e6;G=60.;KP=1/(.95/.036+.05/.25);TL,TH=21.,25.;WL,WH=.008,.009;RF_T=(20/(20+376.730313668))**2
D=[(d,*win,a,*h,*l,tw) for d,win,a,h,l,tw in itertools.product([.08,.14,.20],[(2.6,.65,.70),(1.2,.36,.60)],[24.,30.],[(0.,0.),(.65,0.),(.80,0.),(.65,.50),(.80,.65)],[(100.,0.),(145.,1.)],[0.,1.])]
FX,FY=np.meshgrid(np.linspace(1.25,18.75,8),[1.25,3.75,6.25,8.75]);LAMPS=np.c_[FX.ravel(),FY.ravel()]
@njit
def clip(x,l,h): return min(max(x,l),h)
@njit
def wh(T,rh):
    p=rh*610.94*np.exp(17.625*T/(T+243.04)); return .62198*p/(101325-p)
@njit
def posavg(a,b):
    if a>=0 and b>=0: return .5*(a+b)
    if a<=0 and b<=0: return 0.
    if a>0: return .5*a*a/(a-b)
    return .5*b*b/(b-a)

@njit
def trajectory(d,w,warm,u,flux,gain,sub,ductscale,friction,recovery):
    thick,ug,shgc,vt,aw,eff,le,eta,dim,tw=d
    gw=(120-aw)/(0.17+.20/.8+thick/KP); gr=200/(.14+.15/1.4+thick/KP); gg=60.; gn=aw*ug
    T0=22.; T1=22.; W0=.0085; W1=.0085; co=420.; dt=3600./sub
    E=np.zeros(8); peaks=np.zeros(7); ledger=np.zeros(4); service=np.array([100.,-100.,1.,0.,0.]); coeff=np.zeros((len(w)-warm,12))
    for i in range(len(w)):
        ii=i-warm; to,ro,ghi,Is,In,Ie,Iw,N,tg=w[i]; occ=N>0
        q=max(.06+.0025*N,.012*N) if occ else .025; qinf=V*.20/3600; flow=q+qinf
        lam=recovery[i]; gv=RHO*CP*(q*(1-eff*lam)+qinf); aa_duct=.35*ductscale; bb_duct=.25*ductscale; vel=q/(aa_duct*bb_duct); dh=2*aa_duct*bb_duct/(aa_duct+bb_duct)
        dp=130.+(80. if eff==.65 else (140. if eff==.80 else 0.))+(35. if le>0 else 0.)+(friction*20/dh+2.+.6*tw)*RHO*vel*vel/2
        fan=2*q*dp/.62; plug=1000. if occ else 140.; radio=2. if occ else 0.; rheat=radio-(RF_T if occ else 0.)
        H=gw+gr+gn+gg+gv; B=np.zeros(2); lights=0.
        for z in range(2):
            iv=Is if z==0 else In;             lp=16*flux/eta*(u[0,i,z]+u[1,i,z]) if occ else 0.
            lights+=lp; sol=aw*shgc*iv*gain[i,z]
            lw=.9*5.670374419e-8*((to+273.15)**4-(to+267.15)**4)
            op=gw*(.6*((60-aw)*iv+30*Ie+30*Iw)/(120-aw)-.5*lw)/20+gr*(.55*ghi-lw)/20
            B[z]=(gw+gr+gn+gv)*to+gg*tg+op+sol+75*N+plug+lp+fan/2+rheat
        ch=clip(3.2+.045*(to-7),1.8,4.2); cc=clip(3.6-.045*(to-25),2.5,4.5)
        md=RHO*(q*(1-le*lam)+qinf); wo=wh(to,ro); gen=N*.055/3600; mass=RHO*V
        eq=420+N*5e-6*1e6/flow; co0=co; co=eq+(co-eq)*np.exp(-flow*3600/V)
        if ii>=0: coeff[ii]=np.array([H,B[0],B[1],ch,cc,md,wo,gen,lights,2*fan,2*plug+2*radio,0.])
        for k in range(sub):
            aa=H+C/dt+G; b0=B[0]+C/dt*T0; b1=B[1]+C/dt*T1; det=aa*aa-G*G
            t0=clip((aa*b0+G*b1)/det,TL,TH); t1=clip((aa*b1+G*b0)/det,TL,TH)
            for j in range(8):
                t0=clip((b0+G*t1)/aa,TL,TH); t1=clip((b1+G*t0)/aa,TL,TH)
            w0=clip((mass/dt*W0+md*wo+gen)/(mass/dt+md),WL,WH); w1=clip((mass/dt*W1+md*wo+gen)/(mass/dt+md),WL,WH)
            a0=C*(t0-T0)/dt-B[0]+H*T0+G*(T0-T1); a1=C*(t0-T0)/dt-B[0]+H*t0+G*(t0-t1)
            b0p=C*(t1-T1)/dt-B[1]+H*T1+G*(T1-T0); b1p=C*(t1-T1)/dt-B[1]+H*t1+G*(t1-t0)
            m0=mass*(w0-W0)/dt-md*(wo-W0)-gen; m1=mass*(w0-W0)/dt-md*(wo-w0)-gen
            n0=mass*(w1-W1)/dt-md*(wo-W1)-gen; n1=mass*(w1-W1)/dt-md*(wo-w1)-gen
            heat=posavg(a0,a1)+posavg(b0p,b1p); cool=posavg(-a0,-a1)+posavg(-b0p,-b1p)
            hu=posavg(m0,m1)+posavg(n0,n1); de=posavg(-m0,-m1)+posavg(-n0,-n1)
            vals=np.array([heat/ch,cool/cc,hu*LV/.95,de*LV/cc,lights,2*fan,2*plug,2*radio])*dt/3.6e6
            if ii>=0:
                E+=vals
                peaks[0]=max(peaks[0],a0,a1,b0p,b1p); peaks[1]=max(peaks[1],-a0,-a1,-b0p,-b1p)
                peaks[2]=max(peaks[2],3600*m0,3600*m1,3600*n0,3600*n1); peaks[3]=max(peaks[3],-3600*m0,-3600*m1,-3600*n0,-3600*n1)
                peaks[4]=max(peaks[4],dp); peaks[5]=max(peaks[5],vel); elec0=(max(a0,0.)+max(b0p,0.))/ch+(max(-a0,0.)+max(-b0p,0.))/cc+(max(m0,0.)+max(n0,0.))*LV/.95+(max(-m0,0.)+max(-n0,0.))*LV/cc
                elec1=(max(a1,0.)+max(b1p,0.))/ch+(max(-a1,0.)+max(-b1p,0.))/cc+(max(m1,0.)+max(n1,0.))*LV/.95+(max(-m1,0.)+max(-n1,0.))*LV/cc
                peaks[6]=max(peaks[6],max(elec0,elec1)+lights+2*fan+2*plug+2*radio)
                service[0]=min(service[0],T0,T1,t0,t1); service[1]=max(service[1],T0,T1,t0,t1)
                service[2]=min(service[2],W0,W1,w0,w1); service[3]=max(service[3],W0,W1,w0,w1); service[4]=max(service[4],co0,co)
                er=C*(t0+t1-T0-T1)-dt*(B[0]+B[1]-H*(T0+T1+t0+t1)/2+heat-cool)
                mr=mass*(w0+w1-W0-W1)-dt*(md*(2*wo-(W0+W1+w0+w1)/2)+2*gen+hu-de)
                ledger[0]=max(ledger[0],abs(er)); ledger[1]+=er/3.6e6; ledger[2]=max(ledger[2],abs(mr)); ledger[3]+=mr
            T0,T1,W0,W1=t0,t1,w0,w1
    return E,peaks,service,ledger,coeff
def recovery_schedule(W,eff,le):
    """Conservative bulk anti-condensation control for ideal balanced streams.
    Worst indoor corner is T=TL,w=WH; both air paths have T,w affine in exchanger coordinate.
    Below 2 C outside, bypass. At each of 16 segments bound max w against saturation at min T.
    Does not certify actual membrane surface or leaks.
    """
    T=W[:,0]; rh=W[:,1]; p=rh*610.94*np.exp(17.625*T/(T+243.04)); wo=.62198*p/(101325-p)
    def sat(T):
        p=610.94*np.exp(17.625*T/(T+243.04)); return .62198*p/(101325-p)
    if eff==0 and le==0: return np.zeros(len(T))
    allowed=T>=2.; lo=np.zeros(len(T)); hi=allowed.astype(float)
    def safe(lam):
        good=allowed.copy()
        for k in range(16):
            u=k/16; v=(k+1)/16
            for Tin,win,dT,dw in [(T,wo,eff*(TL-T),le*(WH-wo)),(np.full(len(T),TL),np.full(len(T),WH),eff*(T-TL),le*(wo-WH))]:
                tmin=np.minimum(Tin+lam*u*dT,Tin+lam*v*dT); wmax=np.maximum(win+lam*u*dw,win+lam*v*dw)
                good &= (wmax<=sat(tmin)-1e-10)
        return good
    for _ in range(18):
        mid=(lo+hi)/2; good=safe(mid); lo=np.where(good,mid,lo); hi=np.where(good,hi,mid)
    full=safe(np.ones(len(T))); lo=np.where(full,1.,lo); assert np.all(safe(lo)|(lo==0)); return lo

def dual_bound(coeff, moisture=False, optimize=False):
    """Valid lower bound (in exact arithmetic) for any AC state path with fixed forcing, no fixed endpoints.
    Hour-integrated relaxation: independent mean and endpoint states; exact dual reevaluation.
    """
    H,B0,B1,ch,cc,md,wo,gen,*_=coeff.T; n=len(H); dt=3600.
    if moisture:
        # one zone, energy cost in kWh per kg, multiply by two outside
        scale=RHO*V; lo,hi=WL,WH; z=1; B=(md*wo+gen)[:,None]; A=md[:,None,None]; a=np.full(n,LV/.95/3.6e6); b=LV/cc/3.6e6
    else:
        scale=C; lo,hi=TL,TH; z=2; B=np.c_[B0,B1]; A=np.zeros((n,2,2)); A[:,0,0]=A[:,1,1]=H+G; A[:,0,1]=A[:,1,0]=-G; a=1/ch/3.6e6; b=1/cc/3.6e6
    # scale rows to physical units more useful to solver (kWh or kg), p rescaled consistently.
    unit=1. if moisture else 3.6e6
    A=A*dt/unit; B=B*dt/unit; k=scale/unit; a=a*unit; b=b*unit
    mid=.5*(lo+hi); ar=np.einsum('nij,j->ni',A,np.full(z,mid))-B
    # choose feasible dual; optimized dual optional for selected cases
    p=np.where(ar>0,a[:,None],-b[:,None]);
    if optimize:
        # variables: endpoint state, mean state, integrated positive and negative load
        N=n*z; e=(n+1)*z; rows=np.arange(N); zz=np.tile(np.arange(z),n); tt=np.repeat(np.arange(n),z)
        rid=[rows,rows,rows,rows]; cid=[tt*z+zz,(tt+1)*z+zz,e+N+rows,e+2*N+rows]; vals=[np.full(N,-k),np.full(N,k),-np.ones(N),np.ones(N)]
        for j in range(z):rid.append(rows);cid.append(e+tt*z+j);vals.append(A[tt,zz,j])
        mat=sparse.coo_matrix((np.concatenate(vals),(np.concatenate(rid),np.concatenate(cid))),shape=(N,e+3*N)).tocsr()
        cost=np.r_[np.zeros(e+N),np.repeat(a,z),np.repeat(b,z)]
        r=linprog(cost,A_eq=mat,b_eq=B.ravel(),bounds=[(lo,hi)]*(e+N)+[(0,None)]*(2*N),method='highs'); assert r.success,r.message
        # equality marginals sign: min cost with q+ negative coefficient => p=-dual
        p=np.clip(-r.eqlin.marginals.reshape(n,z),-b[:,None],a[:,None])
    g=np.einsum('ni,nij->nj',p,A); endpoint=np.vstack([-k*p[0],k*(p[:-1]-p[1:]),k*p[-1]])
    lower=(-p*B).sum()+np.minimum(g*lo,g*hi).sum()+np.minimum(endpoint*lo,endpoint*hi).sum()
    return max(0.,float(lower))*(2 if moisture else 1)


def optics(area,dim,step=.25,n=24):
    x,y=np.meshgrid(np.arange(1,19,step),np.arange(1,9,step));x=x.ravel();y=y.ravel();X=x+step;Y=y+step
    lo=np.maximum(np.maximum(x[:,None]-LAMPS[:,0],LAMPS[:,0]-X[:,None]),0);lo2=np.maximum(np.maximum(y[:,None]-LAMPS[:,1],LAMPS[:,1]-Y[:,None]),0)
    hi=np.maximum(abs(x[:,None]-LAMPS[:,0]),abs(X[:,None]-LAMPS[:,0]));hi2=np.maximum(abs(y[:,None]-LAMPS[:,1]),abs(Y[:,None]-LAMPS[:,1]))
    L=(1.9**2/(np.pi*(hi**2+hi2**2+1.9**2)**2)).sum(1);U=(1.9**2/(np.pi*(lo**2+lo2**2+1.9**2)**2)).sum(1);flux=510./L.min();L=L*flux;U=U*flux
    w=area/1.8;dx=w/n;dz=1.8/n;ax,az=np.meshgrid(10-w/2+np.arange(n)*dx,.2+np.arange(n)*dz);ax=ax.ravel();az=az.ravel()
    dM=np.maximum(abs(ax-X[:,None]),abs(ax+dx-x[:,None]));dm=np.maximum(np.maximum(x[:,None]-ax-dx,ax-X[:,None]),0.)
    l=np.sum(y[:,None]*az/(np.pi*(dM**2+Y[:,None]**2+(az+dz)**2)**2),axis=1)*dx*dz;u=np.sum(Y[:,None]*(az+dz)/(np.pi*(dm**2+y[:,None]**2+az**2)**2),axis=1)*dx*dz
    g=.999999*np.min(l/L) if dim else 0.; c=[1/g if g else np.inf]
    s=u-g*U; c.append(np.min(np.where(s>0,(1200-U)/np.where(s>0,s,1),np.inf)))
    a=l-g*L-.6*np.mean(s); b=L-.6*np.mean(U); c.append(np.min(np.where(a<0,b/np.where(a<0,-a,1),np.inf)))
    return flux,g,min(c)*(1-1e-7)
def forcing(T,rh,ghi,dni,dhi,ground,lat,lon,mult=1.):
    n=np.arange(8760);day=n//24+1;hr=n%24+.5;b=2*np.pi*(day-81)/364;sh=hr+(4*(lon-135)+9.87*np.sin(2*b)-7.53*np.cos(b)-1.5*np.sin(b))/60
    la=np.deg2rad(lat);dec=np.deg2rad(23.44)*np.sin(2*np.pi*(day-81)/365);H=np.pi*(sh-12)/12
    up=np.sin(la)*np.sin(dec)+np.cos(la)*np.cos(dec)*np.cos(H);south=np.sin(la)*np.cos(dec)*np.cos(H)-np.cos(la)*np.sin(dec);east=-np.cos(dec)*np.sin(H)
    I=np.array([np.where(up>0,dni*np.maximum(q,0),0)+.5*dhi+.1*ghi for q in [south,-south,east,-east]]).T
    occ=np.where(((day-1)%7<5)&(hr>=8)&(hr<18),20.*mult,0.);e=np.pi/24
    return np.column_stack([T,rh,ghi,I,occ,ground]),np.stack([(up>=-e)&(south>=-e),(up>=-e)&(south<=e)],1)
def policy(d,w,beam,opt,shade_on):
    flux,g,cap=opt; vt=d[3]; u=np.zeros((2,len(w),2)); gain=np.ones((len(w),2)); occ=w[:,7]>0
    for z in range(2):
        iv=w[:,3+z]; sh=(w[:,0]>22)&(iv>350)&shade_on; E=vt*np.where(sh,.45,1)*110*iv; c=np.minimum(E,cap); f=np.divide(c,E,out=np.ones_like(E),where=E>0)*np.where(sh,.35,1.)
        closed=beam[:,z]&occ; c=np.where(closed,0.,c); gain[:,z]=np.where(occ,np.where(closed,0.,f),np.where(sh,.35,1.)); u[:,:,z]=np.where(occ,1-g*c,0.)
    return u,gain
def run(d,scale,w,beam,warm,shade_on=True,lower=False):
    opt=optics(d[4],d[8]>0); u,gain=policy(d,w,beam,opt,shade_on); r=recovery_schedule(w,d[5],d[6]); E,pk,sv,led,co=trajectory(np.array(d),w,warm,u,opt[0],gain,4,scale,.025,r); out=dict(total=E.sum(),uses=E.round(3).tolist(),peaks=pk.round(3).tolist(),service=sv.round(5).tolist())
    if lower: a=dual_bound(co,False,True); b=dual_bound(co,True,True); out.update(lower=E[4:].sum()+a+b,controlled=E[:4].sum())
    return out
def tmyx():
    raw=urllib.request.urlopen(urllib.request.Request('https://climate.onebuilding.org/WMO_Region_2_Asia/KOR_South_Korea/TJ_Daejeon/KOR_TJ_Daejeon.WS.471330_TMYx.2011-2025.zip',headers={'User-Agent':'Mozilla/5.0'}),timeout=90).read(); z=zipfile.ZipFile(io.BytesIO(raw)); b=z.read([n for n in z.namelist() if n.lower().endswith('.epw')][0]); print('EPW sha256',hashlib.sha256(b).hexdigest())
    L=list(csv.reader(io.StringIO(b.decode('utf-8-sig',errors='replace')))); lat,lon=map(float,L[0][6:8]); g=[r for r in L[:8] if r[0].startswith('GROUND')][0]; k=int(g[1]); gt=None
    for i in range(k):
        blk=g[2+16*i:18+16*i]
        if abs(float(blk[0])-2)<1e-9: gt=np.array(list(map(float,blk[4:16])))
    a=np.array([[float(r[j]) for j in(6,8,13,14,15)] for r in L[8:]]); mon=np.array([int(r[1])-1 for r in L[8:]]); return a,gt,mon,lat,lon
def era(y0,y1,lat,lon):
    out=[]
    for y in range(y0,y1+1):
        u=f'https://archive-api.open-meteo.com/v1/archive?latitude={lat}&longitude={lon}&start_date={y}-01-01&end_date={y+1 if y<2025 else y}-{"01-01" if y<2025 else "12-31"}&hourly=temperature_2m,relative_humidity_2m,shortwave_radiation,direct_normal_irradiance,diffuse_radiation&timezone=Asia%2FSeoul&models=era5'
        for k in range(6):
            try: j=json.loads(urllib.request.urlopen(u,timeout=90).read())['hourly']; break
            except Exception as e: print('retry',y,e); time.sleep(20*(k+1))
        t=j['time']; keep=[i for i,x in enumerate(t) if x.startswith(str(y)) and x[5:10]!='02-29']; assert len(keep)==8760,(y,len(keep))
        a=np.array([[np.nan if v is None else v for v in j[c]] for c in('temperature_2m','relative_humidity_2m','shortwave_radiation','direct_normal_irradiance','diffuse_radiation')],float).T
        a=np.array([a[min(i+1,len(a)-1)] for i in keep]); assert np.isfinite(a).all(),(y,int(np.isnan(a).sum())); out.append((y,a)); time.sleep(1)   # value labelled at the end of the hour, as in EPW files
    return out
if __name__=='__main__':
    a,gt,mon,lat,lon=tmyx(); d=D[218]; print('design',d,'ground 2 m',gt.tolist())
    if sys.argv[1]=='tmyx':
        for name,dT,dr,fr,m,dg in[('nominal',0,0,1.,1.,0),('hot',3,.05,1.1,1.2,1),('cold',-3,-.05,.85,1.2,-1)]:
            w,beam=forcing(a[:,0]+dT,np.clip(a[:,1]/100+dr,0,1),a[:,2]*fr,a[:,3]*fr,a[:,4]*fr,gt[mon]+dg,lat,lon,m); w=np.r_[w[-720:],w]; beam=np.r_[beam[-720:],beam]
            for s in(True,False): print('TMYX',name,'shade',s,'selected',json.dumps(run(d,1.25,w,beam,720,s,lower=(name!='hot' and s))),'reference %.2f'%run(D[0],1.,w,beam,720,s)['total'],flush=True)
    else:
        y0,y1=int(sys.argv[1]),int(sys.argv[2]); R=era(y0-1,y1,lat,lon); F=[(y,)+forcing(x[:,0],x[:,1]/100,x[:,2],x[:,3],x[:,4],gt[mon],lat,lon) for y,x in R]
        for p,q in zip(F,F[1:]):
            w=np.r_[p[1][-720:],q[1]]; beam=np.r_[p[2][-720:],q[2]]; t=time.time(); o=run(d,1.25,w,beam,720,True,True); print('YEAR',q[0],'meanT %.2f'%q[1][:,0].mean(),json.dumps(o),'ref %.2f'%run(D[0],1.,w,beam,720,True)['total'],'t %.0f'%(time.time()-t),flush=True)

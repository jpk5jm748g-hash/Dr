"""Annual energy of three identical devices with one common local controller z=D-i w I in the propagating-wave model.
Every quantity of device j depends on the amplitude e_j of the axisymmetric wave that reaches it and on z only."""
import json,re,numpy as np
from wavebox import single,block,NM,MM,KK
cnt=np.array([[279,4321,891,0,0],[197,3258,1460,108,0],[102,1733,914,220,26],[32,615,327,103,13],[2,190,118,32,19],[0,97,21,8,8],[0,16,2,0,2]]);tot=17225;HG=np.array([.25,1,2,3,4]);A2=HG**2/8
PARK=-1500.;CAP=(.92*125000-1880)*3;WT=cnt/tot;REST=1-cnt.sum()/tot;L_=2*NM+1;C=np.array([1.,-1.])
F=single();RAW=json.loads([l for l in open('single.txt') if l.startswith('DATA')][-1][4:])
for f,r in zip(F,RAW):
    w=r['w'];Z0=np.array(r['B'])-1j*w*(np.array(r['A'])+np.diag(MM))+1j*np.diag(KK)/w;X=np.array([complex(*z) for z in r['F']]);iZ=np.linalg.inv(Z0)
    B=np.array(r['B']);c8=abs(X)**2/np.diag(B);R1=B.sum();zt=Z0.sum();s1=None
    # fixed body: sigma_fix = sigma_locked / ((z-2R)/z)
    sfix=(1+2*f['TL'][NM])/(1-2*R1/zt);f.update(w=w,X=X,iZ=iZ,y=C@iZ@C,g=C@iZ@X,c8=c8.mean(),sfix=sfix/abs(sfix),hask=float(abs(c8[0]/c8[1]-1)),TF=(sfix/abs(sfix)-1)/2)
def dev(f,D,I):
    """v/e, U/e, T0 for controller arrays"""
    z=D-1j*f['w']*I;Fg=z*f['g']/(1+z*f['y']);v=f['g']/(1+z*f['y']);U=(f['iZ']@f['X'])[:,None]-(f['iZ']@C)[:,None]*Fg[None];T0=f['TF']-f['sfix']*(f['X'].conj()@U)/f['c8'];return z,v,Fg,U,T0
def lim(f,D,I):
    """largest ratio of squares to their limits per |e|^2 ; power per |e|^2"""
    z,v,Fg,U,T0=dev(f,D,I);w=f['w'];v2=abs(v)**2
    return np.maximum.reduce([.88*D*v2/250000,v2/min(2.25,1.44*w*w),abs(Fg)**2/1.44e12,abs(U[0])**2/w**2/1.44,abs(U[1])**2/w**2/.175**2]),.5*D*v2,T0
def ref(f,P,NH=72):
    """locked-m!=0 part: with T0 set to zero in the axisymmetric channel. returns H (3x3) and e (3 x NH)"""
    k=f['k'];T=f['TL'].copy();T[NM]=0;S=np.zeros((3*L_,3*L_),complex)
    for i in range(3):
        for j in range(3):
            if i!=j: d=P[i]-P[j];S[i*L_:i*L_+L_,j*L_:j*L_+L_]=block(k,d[0:1],d[1:2])[0]
    b=np.arange(NH)*2*np.pi/NH;m=np.arange(-NM,NM+1)
    inc=np.concatenate([np.exp(1j*k*(P[i,0]*np.cos(b)+P[i,1]*np.sin(b)))[None]*(1j**m.astype(float))[:,None]*np.exp(-1j*m[:,None]*b) for i in range(3)])
    M=np.linalg.inv(np.eye(3*L_)-S*np.tile(T,3)[None]);ix=[NM,NM+L_,NM+2*L_];return (M@S)[np.ix_(ix,ix)],(M@inc)[ix]
def energy(P,D,I,NH=72):
    D=np.atleast_1d(np.asarray(D,float));I=np.atleast_1d(np.asarray(I,float));E=np.zeros(len(D))
    for i,f in enumerate(F):
        r,p,T0=lim(f,D,I);H,e0=ref(f,P,NH);e=np.linalg.solve(np.eye(3)-H[None]*T0[:,None,None],np.broadcast_to(e0,(len(D),)+e0.shape));a=abs(e)**2;mx=a.max((1,2))*r;mn=a.sum(1).mean(1)*p
        E+=(np.where(mx[:,None]*A2>1,PARK,np.maximum(PARK,np.minimum(.8096*A2*mn[:,None]-5640,CAP)))*WT[i]).sum(1)
    return (E+PARK*REST)*.00876
if __name__=='__main__':
    print('haskind',[f"{f['hask']:.1e}" for f in F]);dv=[]
    for l in open('results.txt'):
        m=re.match(r'LAYOUT R ([\d.]+) N 12 (rim|centre) ([\d ]+?) common ([\d.]+) D (\d+) I (\d+)',l)
        if not m: continue
        Rs=float(m[1]);a=[float(x) for x in m[3].split()]
        if m[2]=='rim': th=np.radians([0,a[0],a[0]+a[1]]);P=np.stack([Rs*np.cos(th),Rs*np.sin(th)],1)
        else: P=np.array([[0,0],[Rs,0],[Rs*np.cos(np.radians(a[0])),Rs*np.sin(np.radians(a[0]))]])
        rg=np.random.default_rng(0);D=rg.uniform(5e4,1e6,3000);I=rg.uniform(0,2e6,3000);D[:1500]=rg.uniform(2e5,3.6e5,1500);I[:1500]=rg.uniform(1e5,4e5,1500);D[0],I[0]=float(m[5]),float(m[6]);q=energy(P,D,I);j=q.argmax();b=(q[j],D[j],I[j])
        for s in range(8): D=np.clip(b[1]+rg.normal(size=800)*2e4*.5**s,5e4,1e6);I=np.clip(b[2]+rg.normal(size=800)*3e4*.5**s,0,2e6);D[0],I[0]=b[1:];q=energy(P,D,I);j=q.argmax();b=(q[j],D[j],I[j])
        dv.append(b[0]/float(m[4])-1);print(Rs,m[2],m[3],m[4],m[5],m[6],'model %.3f %.0f %.0f'%b,flush=True)
    print('rel dev min max',min(dv),max(dv))

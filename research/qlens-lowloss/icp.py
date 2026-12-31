"""Self-consistent radial fluid model of the 30-GHz cell M9 (helium, axial fundamental mode cos(pi z/L)).
Transport data: Wang, Economou, Donnelly, J. Appl. Phys. 100, 023301 (2006), Table II. Ionization/excitation: Lotz-type and threshold rates."""
import numpy as np
from scipy.special import ellipk,ellipe,exp1
from scipy.optimize import brentq
e=1.602176634e-19;me=9.1093837e-31;M=6.6464731e-27;eps0=8.8541878e-12;mu0=4e-7*np.pi;kB=1.380649e-23
nc=eps0*me*(2*np.pi*30e9)**2/e**2
def k_iz(T):   # Lotz, He 1s^2: a=4.0e-14 cm2 eV2, b=.75, c=.46, xi=2, P=24.59  -> m3/s
    P=24.59;x=P/T; c=.46;b=.75; T=np.maximum(T,.3)
    with np.errstate(all='ignore'):
        s=exp1(x)/x-b*np.exp(c)/(x+c)*exp1(x+c)
    return np.where(x>300,0,6.7e7*4.0*2/T**1.5*s*1e-14*1e0*1e-6*1e0)  # 6.7e7*sum a xi/T^1.5 [cm3/s] with a in 1e-14
def k_ex(T): return 2.308e-16*T**.31*np.exp(-19.82/T)+4.2e-15*T**.31*np.exp(-21.2/T)   # metastable + optically allowed levels
class Cell:
    def __init__(s,p=314.,Tg=300.,L=.010,Rb=.030,Rc=.042,f=13.56e6,N=240,ion='He2+'):
        s.L=L;s.Rb=Rb;s.Rc=Rc;s.w=2*np.pi*f;s.Ng=p/kB/Tg; s.r=(np.arange(N)+.5)*Rb/N; s.h=Rb/N;s.N=N; s.rf=np.arange(N+1)*s.h
        s.mue=2.83e24/s.Ng; s.nu=e/me/s.mue; s.mui={'He+':3.25e22,'He2+':4.88e22}[ion]/s.Ng; s.Ti=kB*Tg/e; s.Lam=L/np.pi
        r=s.r[:,None];q=s.r[None]; 
        def G(r,q): # vector potential per loop current / mu0
            m=4*r*q/((r+q)**2+(0.2235*(L+0))**2); return np.sqrt((r+q)**2+(0.2235*L)**2)/(4*np.pi*r)*((2-m)*ellipk(m)-2*ellipe(m))*1.0
        s.G=G(r,q); s.Gc=G(s.r,Rc)
    def field(s,n):
        sig=n*e*s.mue/(1-1j*s.w/s.nu); A=np.eye(s.N)-1j*s.w*mu0*s.G*(sig*s.L*2/np.pi*s.h)[None]; return np.linalg.solve(A,1j*s.w*mu0*s.Gc),sig
    def tri(s,D,sink,src,edge0=True):  # -div(D grad y)+sink y=src, y(Rb)=0 or zero flux
        r,h,N=s.r,s.h,s.N; Df=np.concatenate([[0],.5*(D[1:]+D[:-1]),[D[-1]]]); Lo=Df[:-1]*s.rf[:-1]/(r*h*h);Up=Df[1:]*s.rf[1:]/(r*h*h)
        A=np.diag(Lo+Up+sink)-np.diag(Lo[1:],-1)-np.diag(Up[:-1],1); A[-1,-1]+=Up[-1]*(1 if edge0 else -1); return np.linalg.solve(A,src),A
    def solve(s,npk,stepwise=0.,it=4000,verbose=0,conduct=1.):
        """npk: required peak axial-mean density; returns profile; power scaled so that the ionisation balance closes"""
        r=s.r; n=npk*np.maximum(.1,(r/.025)**2)*np.minimum(1,(s.Rb-r)/.003); T=np.full(s.N,2.2); 
        for i in range(it):
            Da=s.mui*(T+s.Ti); viz=s.Ng*k_iz(T)*(1+stepwise*np.exp(20.6/T)*0)+stepwise*s.Ng*k_ex(T)
            # density: generalised eigen: loss y = lam viz y
            _,A=s.tri(Da,Da/s.Lam**2,n); y=np.linalg.solve(A,viz*n); lam=(n*r).sum()/(y*r).sum(); y*=npk/y.max(); n=n+.3*(y-n)
            E,sig=s.field(n); P0=.5*sig.real*abs(E)**2     # per unit coil current^2, W/m3
            loss=n*s.Ng*(k_iz(T)*24.59+k_ex(T)*20.6)+n*3*me/M*s.nu*(T-s.Ti)+n*Da/s.Lam**2*(2*T+5.0*T) # eV
            De=2.5*n*s.mue*T*conduct
            # Newton-free update: sink linearised through loss/T, power scale from eigenvalue lam->1
            if i==0: I2=(loss*r).sum()*e/(P0*r).sum()
            dT=T*1e-4; T2=T+dT; Da2=s.mui*(T2+s.Ti); l2=n*s.Ng*(k_iz(T2)*24.59+k_ex(T2)*20.6)+n*3*me/M*s.nu*(T2-s.Ti)+n*Da2/s.Lam**2*7*T2; g=(l2-loss)/dT
            Tn,_=s.tri(De,g,I2*P0/e-loss+g*T,edge0=False); T=T+.2*np.clip(Tn-T,-.3,.3); I2*=lam**.15
            if i>200 and abs(lam-1)<1e-8 and abs(Tn-T).max()<1e-7: break
        s.n,s.T,s.E,s.P=n,T,E,I2*P0; s.Iamp=I2**.5; s.power=(s.P*2*np.pi*r*s.h).sum()*s.L*2/np.pi; s.lam=lam;s.it=i
        return s
if __name__=='__main__':
    for p in (100,314,600):
        for ion in ('He+','He2+'):
            for sw in (0,.5):
                c=Cell(p=p,ion=ion).solve(.5*nc,sw); r=c.r; f=lambda x:np.interp(x,r,c.n)/nc
                j=c.n.argmax(); print(p,ion,sw,'it',c.it,'lam-1 %.1e'%(c.lam-1),'nu/w %.4f'%(c.nu/(2*np.pi*30e9)),'P %.0f W I %.0f A'%(c.power,c.Iamp),'rpk %.1f'%(1e3*r[j]),'n/nc',[round(f(x*1e-3),3) for x in (0,5,10,15,20,22.5,25,27)],'T',[round(np.interp(x*1e-3,r,c.T),2) for x in (0,10,20,27)])

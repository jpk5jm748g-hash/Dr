"""Radial fluid model with gas heating. All quantities are means over the axial fundamental mode."""
from icp import *
def kgas(T): return 100*(7.22e-4+2.84e-6*T-5.25e-11*T*T)   # W/m/K, Wang et al. 2006 Table II
class Cell2(Cell):
    def run(s,npk,sw=.3,fex=1.,it=3000,p=None):
        r=s.r;h=s.h;p=p or s.Ng*kB*300; n=npk*np.maximum(.05,(r/.025)**2)*np.minimum(1,(s.Rb-r)/.004);n*=npk/n.max(); T=np.full(s.N,2.4);Tg=np.full(s.N,300.); I2=None
        for i in range(it):
            Ng=p/kB/Tg; mue=2.83e24/Ng; nu=e/me/mue; mui=s.mui*s.Ng/Ng; Ti=kB*Tg/e; s.mue=mue;s.nu=nu
            Da=mui*(T+Ti); viz=Ng*(k_iz(T)+sw*k_ex(T)); _,A=s.tri(Da,Da/s.Lam**2,n); y=np.linalg.solve(A,viz*n); lam=(n*r).sum()/(y*r).sum(); y*=npk/y.max(); n=n+.3*(y-n)
            E,sig=s.field(n); P0=.5*sig.real*abs(E)**2
            L=lambda T:n*Ng*(k_iz(T)*24.59+fex*k_ex(T)*20.6)+n*3*me/M*nu*(T-Ti)+n*mui*(T+Ti)/s.Lam**2*7*T
            l=L(T);g=(L(T*1.0001)-l)/(T*1e-4)
            if I2 is None:I2=(l*r).sum()*e/(P0*r).sum()
            Tn,_=s.tri(2.5*n*mue*T,g,I2*P0/e-l+g*T,edge0=False); T=T+.2*np.clip(Tn-T,-.3,.3); I2*=lam**.15
            Pel=n*3*me/M*nu*(T-Ti)*e; K=kgas(Tg); th,_=s.tri(K,K/s.Lam**2,Pel); Tg=Tg+.1*(300+th-Tg)
            if i>300 and abs(lam-1)<1e-9 and abs(Tn-T).max()<1e-8 and abs(300+th-Tg).max()<1e-5: break
        s.n,s.T,s.Tg,s.Iamp,s.lam,s.it,s.E=n,T,Tg,I2**.5,lam,i,E; s.power=(I2*P0*2*np.pi*r*h).sum()*s.L*2/np.pi if False else (I2*P0*2*np.pi*r*h).sum()*s.L; s.nuw=nu/(2*np.pi*30e9); s.nup=(nu*n*r).sum()/(n*r).sum()/(2*np.pi*30e9); return s
def fit(c,a=.025):
    r=c.r;m=r<a;w=np.sqrt(r[m]);A=np.stack([np.ones(m.sum()),(r[m]/a)**2],1);co=np.linalg.lstsq(A*w[:,None],c.n[m]/nc*w,rcond=None)[0];res=c.n[m]/nc-A@co;return co,np.sqrt((res**2*w**2).sum()/(w**2).sum())/co[1]
if __name__=='__main__':
    for Rb in (.028,.030,.031,.032):
        for p in (314,450,560):
            c=Cell2(p=p,Rb=Rb,Rc=.042,N=160,ion='He2+').run(.5*nc); co,d=fit(c)
            print(Rb,p,c.it,'lam %.0e'%abs(c.lam-1),'nu/w %.4f'%c.nup,'fit',co.round(3),'dev %.3f'%d,'P %.0f I %.0f'%(c.power,c.Iamp),'rpk %.1f'%(1e3*c.r[c.n.argmax()]),'n0 %.4f'%(c.n[0]/nc),'Tg max %.0f'%c.Tg.max(),'Te',c.T[[0,-1]].round(2))

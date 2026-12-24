"""Chapter 67: reforms that change prices. Every number printed here is quoted in the chapter.
(A) Theorem 67.1: the worst economy that fits the market data leaves exactly Delta; the frozen policy never leaves a loser.
(B) the market of Chapter 1.  (C) Theorem 67.3: several equilibria.  (D) Theorem 67.5: what a lottery inside one economy identifies."""
import numpy as np, itertools as I
from scipy.optimize import minimize, brentq, root, linprog
rng=np.random.default_rng(7)
def A():
    """cost after the reform: largest of several increasing affine functions, so the best surplus is a linear program"""
    gap=0.;viol=0;more=[];N_=0
    for _ in range(400):
        n=int(rng.integers(1,5));K=int(rng.integers(1,4));J=int(rng.integers(1,5));p=rng.uniform(.5,3,K);q0=rng.uniform(.3,3,(n,K));Q0=q0.sum(0)
        g=rng.uniform(.2,3,(J,K));c=rng.uniform(0,5,J);h=c+g@Q0;G0=h.max();ga=g[h.argmax()]
        L=1.01*max(1,(ga/p).max(),(p/ga).max())
        def S(lo,hi):
            # tastes: slope lo below q0, hi above; maximize sum(hi*up-lo*down)-cost+G0
            m=n*K;C_=np.r_[-(np.tile(hi*p,n)),np.tile(lo*p,n),1.]
            Au=np.zeros((J,2*m+1))
            for j in range(J):Au[j,:m]=np.tile(g[j],n);Au[j,m:2*m]=-np.tile(g[j],n);Au[j,-1]=-1
            r=linprog(C_,A_ub=Au,b_ub=-h,bounds=[(0,50)]*m+[(0,x) for x in q0.ravel()]+[(None,None)]);assert r.status==0
            return -r.fun+G0
        gap=max(gap,abs(S(L,1/L)));more.append(S(1.001,.999));N_+=1
        for __ in range(5):
            b=rng.uniform(.2,3,(n,K));a=p+b*q0;q=np.maximum((a-p)/b,0);v=lambda q:(a*q-.5*b*q*q).sum(1);viol+=int((v(q)-q@p<v(q0)-q0@p-1e-9).any())
    print('A',N_,'economies; surplus beyond Delta in the worst one, largest %.1e'%gap,'; with flexible tastes on average %.2f'%np.mean(more),'; losers under frozen prices',viol)
def B():
    a=np.array([[6,4],[4,6],[5,5.]]);own=2
    for ks,C in ((2,0),(3,4)):
        p=15/(3+ks);q=a-p;cs=.5*(q**2).sum(1);prof=2*(.5*ks*p*p)-C;print('B supply slope',ks,'price',p,'q',q.sum(0),'cs',cs,'profit',prof)
    c=lambda Q,k:(Q**2/(2*k)).sum();Q=np.array([6.,6.])
    D=c(Q,2)-c(Q,3)-4;print('  Delta',D,'per head',D/3,'  surplus with known tastes',7.5-4,'per head',3.5/3)
    # payments by observable class only, tastes unknown: what the winners of the class 'not owner' are promised
def C():
    r=2**(8/9)-2**(1/9)
    def eq(e1,e2):
        # u1=x-(1/8)y^-8, u2=-(1/8)x^-8+y ; price p of x, y is money
        ex=lambda p:( (lambda y:(p*e1[0]+e1[1]-y)/p)(p**(1/9)) + p**(-1/9) - e1[0]-e2[0])
        # person 1: max x - y^-8/8 s.t. p x+y=I : y^-9=1/p -> y=p^(1/9); person 2: x^-9=p -> x=p^(-1/9)
        g=np.linspace(.2,5,40001);z=np.array([ex(t) for t in g]);R=[brentq(ex,g[i],g[i+1]) for i in range(len(g)-1) if z[i]*z[i+1]<0 or z[i]==0]
        out=[]
        for p in R:
            y1=p**(1/9);x1=(p*e1[0]+e1[1]-y1)/p;x2=p**(-1/9);y2=p*e2[0]+e2[1]-p*x2;out.append((p,x1-y1**-8/8,y2-x2**-8/8,x1,y1,x2,y2))
        return out
    b=eq((2,r),(r,2));print('C baseline equilibria',[(round(o[0],4),round(o[1],4),round(o[2],4)) for o in b]);mid=min(b,key=lambda o:abs(o[0]-1))
    s=1.005;a=eq((2*s,r*s),(r*s,2*s));print('  after half a percent more of both goods',[(round(o[0],4),round(o[1]-mid[1],4),round(o[2]-mid[2],4)) for o in a])
    # frozen price 1, equal payment tau in money: largest tau with both markets feasible
    tau=.005*(2+r);x1=(2+r+tau-1);print('  frozen prices: gains',round(x1-1/8-mid[1],4),round((2+r+tau-1)-1/8-mid[2],4),'resources x',x1+1,'of',s*(2+r),' y',1+(2+r+tau-1),'of',s*(2+r))
def Dd():
    """N groups, group c makes good c with productivity A_c; tastes CES with weights; some home bias."""
    def solve(Ac,Lc,W,sg):
        N=len(Ac)
        p=np.ones(N)
        for it in range(200000):
            inc=p*Ac*Lc;P=(W*p[None,:]**(1-sg)).sum(1);d=(W*p[None,:]**(-sg)*(inc/P)[:,None]).sum(0)/(Ac*Lc);p=p*d**(.5/max(sg,1));p/=p[0]
            if abs(d-1).max()<1e-13:break
        assert abs(d-1).max()<1e-11;inc=p*Ac*Lc;P=(W*p[None,:]**(1-sg)).sum(1)**(1/(1-sg))
        X=W*p[None,:]**(-sg)*(inc/P**(1-sg))[:,None];return p,inc/P,X
    for sg in (.6,1.5,4.):
      for x in (.1,.01,.001):
        rows=[]
        for rep in range(12):
            N=6;A0=rng.uniform(.5,2,N);L=rng.uniform(.5,2,N);W=rng.uniform(.2,1,(N,N))+np.eye(N)*rng.uniform(0,2);W/=W.sum(1)[:,None]
            p0,u0,X0=solve(A0,L,W,sg);inc0=p0*A0*L;Y=inc0.sum()
            def out(T):
                Ac=A0*(1+x*T);p,u,X=solve(Ac,L,W,sg);
                gain=inc0*(u/u0-1)                                   # money value at old prices (homothetic): equivalent variation
                # normalise the new prices so that total old output keeps its value
                k=(p0*A0*L).sum()/(p*A0*L).sum();dp=p*k-p0
                tot=A0*L*dp-X0@dp                                    # value of old net sales at the price change
                return gain,gain-tot
            nat=out(np.ones(N))[0].sum()/Y/x
            pl=[];co=[]
            for S in I.combinations(range(N),N//2):
                T=np.zeros(N);T[list(S)]=1;g,h=out(T);pl.append(2*(g*(2*T-1)).sum()/Y/x);co.append(2*(h*(2*T-1)).sum()/Y/x)
            rows.append((nat,np.mean(pl),np.mean(co)))
        r=np.array(rows);print('D sigma %.1f x %.3f national %.4f  plain lottery: mean error %+.4f worst %.4f   corrected: mean %+.5f worst %.5f'%(sg,x,r[:,0].mean(),(r[:,1]-r[:,0]).mean(),abs(r[:,1]-r[:,0]).max(),(r[:,2]-r[:,0]).mean(),abs(r[:,2]-r[:,0]).max()))
def E():
    "shift that no lottery can see"
    w=0
    for _ in range(300):
        N=6;a=rng.normal(size=N);e=rng.normal(size=(N,N));np.fill_diagonal(e,0);g=rng.normal(size=N);x=2.;eta=rng.normal()*3
        wt=rng.dirichlet(np.ones(N))
        nat=lambda a,e:wt@(a+e.sum(0));o=lambda T,a,e,g:g+x*(a*T+T@e)
        e2=e+eta*(1-np.eye(N));a2=a+eta;g2=g-x*eta*N/2
        for S in I.combinations(range(N),N//2):
            T=np.zeros(N);T[list(S)]=1;w=max(w,abs(o(T,a,e,g)-o(T,a2,e2,g2)).max())
        w=max(w,abs(nat(a2,e2)-nat(a,e)-N*eta))
    print('E largest difference in observed outcomes %.1e'%w)
if __name__=='__main__':A();B();C();Dd();E()

"""Chapter 67, second half. (A) payments from records in random markets, labor included. (B) three equilibria become one.
(C) an economy whose prices never settle (after Scarf 1960) settles with payments from records. (D) lottery with taxes and elastic labor."""
import numpy as np, itertools as I
from scipy.optimize import brentq
rng=np.random.default_rng(11)
def A():
    lose=0;slack=1e9;eff=0.;n0=0;gaps=[]
    for _ in range(1000):
        n=int(rng.integers(2,9));K=int(rng.integers(1,5));p0=rng.uniform(.5,3,K);sgn=np.where(rng.random(K)<.4,-1,1)
        q0=rng.uniform(.3,3,(n,K))*sgn                      # negative: hours sold
        b=rng.uniform(.2,3,(n,K));a=p0+b*q0                 # v_i=a q-b q^2/2, demand q=(a-p)/b, equals q0 at p0
        M=rng.normal(size=(K,K));H=M@M.T*.4+np.eye(K)*.1;Q0=q0.sum(0)
        G0=p0@Q0-rng.uniform(0,3)                           # old cost at Q0
        g=p0*rng.uniform(.3,1.6,K);c1=G0+rng.uniform(-3,3)  # new cost: value c1 and slope g at Q0
        G=lambda Q:c1+g@(Q-Q0)+.5*(Q-Q0)@H@(Q-Q0);D=G0-c1
        # equilibrium p=g+H(Q-Q0), Q=sum (a-p)/b
        B=np.diag((1/b).sum(0));p=np.linalg.solve(np.eye(K)+H@B,g+H@((a/b).sum(0)-Q0));q=(a-p)/b;Q=q.sum(0)
        v=lambda q:(a*q-.5*b*q*q).sum(1);T=((p-p0)*q0).sum(1)
        gain=v(q)-q@p+T-(v(q0)-q0@p0);lose+=int((gain<-1e-9).any())
        fund=(p@Q-G(Q))-(p0@Q0-G0)-T.sum();slack=min(slack,fund-D)
        S=v(q).sum()-G(Q)-(v(q0).sum()-G0);eff=max(eff,abs(gain.sum()+fund-S));n0+=1
    print('A',n0,'markets: with a loser',lose,'; fund minus Delta, smallest %.2e'%slack,'; total gain minus largest surplus %.1e'%eff)
def Bx():
    r=2**(8/9)-2**(1/9);s=1.005
    y1=lambda p:p**(1/9);x2=lambda p:p**(-1/9)
    c1=((2+r-1),1.);c2=(1.,(2+r-1))                    # old bundles at price 1
    X=s*(2+r)
    def ex(p):                                        # incomes p*c_i + equal shares of what is left
        W=p*X+X;left=(W-(p*(c1[0]+c2[0])+c1[1]+c2[1]))/2
        return (p*c1[0]+c1[1]+left-y1(p))/p+x2(p)-X
    g=np.linspace(.05,20,400001);z=np.array([ex(t) for t in g]);R=[brentq(ex,g[i],g[i+1]) for i in range(len(g)-1) if z[i]*z[i+1]<0]
    for p in R:
        left=(p*X+X-(p*(c1[0]+c2[0])+c1[1]+c2[1]))/2
        print('B equilibria with payments from records',len(R),'price %.4f'%p,'gains %.4f %.4f'%((p*c1[0]+c1[1]+left-y1(p))/p-y1(p)**-8/8-(c1[0]-1/8),(p*c2[0]+c2[1]+left-p*x2(p))-x2(p)**-8/8-(c2[1]-1/8)))
def demand(p,inc,W,sg):
    P=(W*p[None,:]**(1-sg)).sum(1);return W*p[None,:]**(-sg)*(inc/P)[:,None]
def Cx(sg=.1,T=60000,h=.004,b=.6):
    W=np.array([[b,1-b,0],[0,b,1-b],[1-b,0,b]]);E=np.eye(3);C0=demand(np.ones(3),E.sum(1),W,sg)
    out={}
    for nm,own in (('own',E),('records',C0)):
        p=np.array([1.35,.9,.75]);p*=np.sqrt(3)/np.linalg.norm(p);L=[]
        for t in range(T):
            z=lambda p:(demand(p,own@p,W,sg)-own).sum(0)
            k1=z(p);k2=z(p+h/2*k1);p=p+h*k2;p*=np.sqrt(3)/np.linalg.norm(p)
            if t%50==0:L.append(np.r_[t*h,p])
        out[nm]=np.array(L);d=np.linalg.norm(out[nm][:,1:]-1,axis=1);print('C',nm,'distance from equilibrium at start %.3f, middle %.3f, end %.2e; largest in last tenth %.3f'%(d[0],d[len(d)//2],d[-1],d[-len(d)//10:].max()))
    np.save('paths.npy',np.array([out['own'],out['records']]));return out
def Dx():
    """group c: one good from its own labor, y=A L; consumption tax t, labor tax s, revenue paid back in equal shares; utility CES(C)-L^(1+1/f)/(1+1/f)*k"""
    res=[]
    def solve(A,W,sg,f,k,t,s):
        N=len(A);q=np.ones(N);
        for it in range(400000):
            P=((W*((1+t)*q)[None,:]**(1-sg)).sum(1))**(1/(1-sg));w=q*A;L=((1-s)*w/P/k)**f
            rev=0.;inc=(1-s)*w*L
            # revenue: s w L + t q X, with (1+t) q X = total income including rebate R: R=s wL + t/(1+t)(sum inc+R)
            R=((s*w*L).sum()+t/(1+t)*inc.sum())/(1-t/(1+t));I_=inc+R/N
            X=W*((1+t)*q)[None,:]**(-sg)*(I_/P**(1-sg))[:,None];d=X.sum(0)/(A*L)
            q=q*d**(.4/max(1,sg));q/=q.mean()
            if abs(d-1).max()<1e-13:break
        assert abs(d-1).max()<1e-10
        C=I_/P;return q,L,X,P,C,C-k*L**(1+1/f)/(1+1/f),w
    for sg in (.6,1.5,4.):
        rows=[]
        for rep in range(10):
            N=6;A0=rng.uniform(.5,2,N);W=rng.uniform(.2,1,(N,N))+np.eye(N)*rng.uniform(0,2);W/=W.sum(1)[:,None];k=rng.uniform(.7,1.4,N);f=.5;t,s=.1,.25;x=1e-3
            q0,L0,X0,P0,C0,U0,w0=solve(A0,W,sg,f,k,t,s);Y=(P0*C0).sum()
            def out(T):
                A=A0*(1+x*T);q,L,X,P,C,U,w=solve(A,W,sg,f,k,t,s)
                m=(A0*L0*q0).sum()/(A0*L0*q).sum();q=q*m;P=P*m;w=w*m
                inc=P0*(U-U0);dq=q-q0                           # money value of the change in utility at old prices
                Rv=lambda q,L,X,w:(s*w*L).sum()+t*(q*X.sum(0)).sum()
                dR=(Rv(q,L,X,w)-Rv(q0,L0,X0,w0))/N
                tot=(1-s)*A0*L0*dq-(1+t)*X0@dq                  # old net sales at the changes of the prices people face
                return inc,inc-tot-dR,(w0*(L-L0))
            on=np.ones(N);nat,_,hl=out(on);nat=nat.sum()/Y/x;hrs=hl.sum()/Y/x;pl=[];co=[];hp=[]
            for S in I.combinations(range(N),N//2):
                T=np.zeros(N);T[list(S)]=1;a_,b_,c_=out(T);g=2*(2*T-1);pl.append((g*a_).sum()/Y/x);co.append((g*b_).sum()/Y/x);hp.append((g*c_).sum()/Y/x)
            # in this economy b_ is the direct effect at the prices sellers keep: (1-s) of theta; bring it to producer prices
            th=np.mean(co)/(1-s);rows.append((nat,np.mean(pl),th,(1+t)*th+(t+s)*hrs,hrs))
        r=np.array(rows);print('D sigma %.1f national %.4f plain %.4f direct %.4f formula %.4f largest error %.1e hours term %.4f'%(sg,*r[:,:4].mean(0),abs(r[:,3]-r[:,0]).max(),(.35*r[:,4]).mean()));res.append(r.mean(0))
    np.save('tax.npy',np.array(res))
if __name__=='__main__':A();Bx();Cx();Dx()

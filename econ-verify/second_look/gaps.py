"""Chapter 67, last part. (A) window at the old prices for people without records; (B) sellers with market power pay the
payments themselves; (C) speed of prices after large reforms; (D) large policies in steps, and hours identified by the lottery."""
import numpy as np, itertools as I
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(23)
def A():
    lose=0;sl=1e9;order=1e9;res=[]
    for _ in range(1000):
        n=int(rng.integers(2,10));K=int(rng.integers(1,5));p0=rng.uniform(.5,3,K);sg=np.where(rng.random(K)<.4,-1,1)
        q0=rng.uniform(.3,3,(n,K))*sg;b=rng.uniform(.2,3,(n,K));a=p0+b*q0;M=rng.normal(size=(K,K));H=M@M.T*.4+np.eye(K)*.1;Q0=q0.sum(0)
        G0=p0@Q0-rng.uniform(0,3);g=p0*rng.uniform(.3,1.6,K);c1=G0+rng.uniform(-3,3);G=lambda Q:c1+g@(Q-Q0)+.5*(Q-Q0)@H@(Q-Q0);D=G0-c1
        v=lambda q:(a*q-.5*b*q*q).sum(1);tot=[]
        for r in (np.zeros(n,bool),rng.random(n)<.5,np.ones(n,bool)):          # r: has a record and uses it
            B=np.diag((1/b[r]).sum(0));off=q0[~r].sum(0)
            p=np.linalg.solve(np.eye(K)+H@B,g+H@((a[r]/b[r]).sum(0)+off-Q0));q=np.where(r[:,None],(a-p)/b,q0);Q=q.sum(0)
            pay=np.where(r,(q*p).sum(1),(q*p0).sum(1));T=np.where(r,q0@(p-p0),0);gain=v(q)-pay+T-(v(q0)-q0@p0)
            fund=p@Q-G(Q)-((p-p0)*q0[~r]).sum()-T.sum()-(p0@Q0-G0);lose+=int((gain<-1e-9).any());sl=min(sl,fund-D);tot.append(gain.sum()+fund)
        order=min(order,tot[1]-tot[0],tot[2]-tot[1]);res.append(tot)
    print('A 3000 markets with nobody, half or all on record: with a loser',lose,'; fund minus Delta, smallest %.1e'%sl,'; gain never falls with more records: %.1e'%order)
def Bx():
    worst=1e9;cl=1e9;e=0
    for _ in range(1000):
        # one seller, several consumers, constant-elasticity and linear demands mixed, any new cost
        n=int(rng.integers(1,7));p0=rng.uniform(1,3);al=rng.uniform(.5,2,n);el=rng.uniform(1.2,4,n);lin=rng.uniform(0,1,n);ch=p0*rng.uniform(1.3,3,n)
        d=lambda p:al*p**-el+lin*np.maximum(ch-p,0)
        cs=lambda p:al*p**(1-el)/(el-1)+lin*np.maximum(ch-p,0)**2/2
        c=rng.uniform(.2,1.3)*p0;h=rng.uniform(0,.5);F=rng.uniform(-1,1);G=lambda Q:c*Q+h*Q*Q/2+F;Q0=d(p0).sum()
        net=lambda p:p*d(p).sum()-G(d(p).sum())-(p-p0)*Q0
        gr=np.linspace(.05,40,20001);D_=(al[:,None]*gr**-el[:,None]+lin[:,None]*np.maximum(ch[:,None]-gr,0)).sum(0);val=gr*D_-(c*D_+h*D_**2/2+F)-(gr-p0)*Q0
        p=gr[val.argmax()];p=minimize_scalar(lambda x:-net(x),bounds=(p-.003,p+.003),method='bounded',options=dict(xatol=1e-12)).x
        worst=min(worst,net(p)-(p0*Q0-G(Q0)));any_=rng.uniform(.1,20,50)
        cl=min(cl,min((cs(x)-cs(p0)+(x-p0)*d(p0)).min() for x in any_))
    print('B 1000 sellers with power: profit after payments minus profit at old prices, smallest %.1e'%worst,'; least gain of a customer at 50,000 arbitrary prices %.1e'%cl)
    p,c=3.,1.;L=[p]
    for _ in range(6):
        Q=5-p;f=lambda x:(x-c)*(5-x)-(x-p)*Q;p=minimize_scalar(lambda x:-f(x),bounds=(0,5),method='bounded',options=dict(xatol=1e-12)).x;L.append(p)
    print('  linear demand, cost 1, price in successive years',np.round(L,4),'; without payments it stays at',(5+c)/2)
def Cx():
    bad=0;m=0.;stock=0.;ex=0.
    for _ in range(300):
        K=int(rng.integers(2,7));M=rng.normal(size=(K,K));B=M@M.T*.5+np.eye(K)*rng.uniform(.1,1);N=rng.normal(size=(K,K));S=N@N.T*rng.uniform(0,1)
        f=rng.normal(size=K);u=rng.normal(size=K)*3
        z=lambda p:u-B@p-.7*np.tanh(p-f)-S@p                    # demand less supply, nonlinear
        b=np.linalg.eigvalsh(B).min();p=np.zeros(K);h=.02/np.linalg.eigvalsh(B+S+.7*np.eye(K)).max();T=int(6/(b*h));P=[p]
        ps=np.zeros(K)
        for _ in range(60):ps=ps+np.linalg.solve(B+S+np.diag(.7/np.cosh(ps-f)**2),z(ps))
        tot=np.zeros(K);d0=np.linalg.norm(ps);bnd=np.linalg.norm(z(p))/b;bad+=d0>bnd+1e-9
        for t in range(min(T,60000)):
            k1=z(p);k2=z(p+h/2*k1);p=p+h*k2;tot+=h*k2
            if t%50==0:bad+=np.linalg.norm(p-ps)>np.exp(-b*h*(t+1))*d0*(1+1e-6)+1e-10
        stock=max(stock,abs(tot-(ps)+(ps-p)).max())
    print('C 300 large reforms: bounds violated',bad,'; shortage summed over time minus price change %.1e'%stock)
def solve(A,W,sg,f,k,t,s,q=None,prop=False):
    N=len(A);q=np.ones(N) if q is None else q
    for it in range(400000):
        P=((W*((1+t)*q)[None,:]**(1-sg)).sum(1))**(1/(1-sg));w=q*A;L=((1-s)*w/P/k)**f
        inc=(1-s)*w*L;Y=(1+t)*(w*L).sum();I_=Y*(w*L)/(w*L).sum() if prop else inc+(Y-inc.sum())/N
        X=W*((1+t)*q)[None,:]**(-sg)*(I_/P**(1-sg))[:,None];d=X.sum(0)/(A*L);q=q*d**(.4/max(1,sg));q/=q.mean()
        if abs(d-1).max()<1e-13:break
    assert abs(d-1).max()<1e-10
    C=I_/P;return dict(q=q,L=L,X=X,P=P,C=C,w=w,A=A,k=k,f=f,U=C-k*L**(1+1/f)/(1+1/f),R=I_-inc)
def direct(o,n,t,s):          # corrected change of each group, at the prices of o, divided by 1-s
    m=(o['A']*o['L']*o['q']).sum()/(o['A']*o['L']*n['q']).sum();dq=n['q']*m-o['q'];dU=o['P']*(n['C']-o['C'])-(1-s)*o['w']*(n['L']-o['L'])
    return (dU-((1-s)*o['A']*o['L']*dq-(1+t)*o['X']@dq)-(n['R']*m-o['R']))/(1-s)
def Dx():
    f=.5;t,s=.1,.25
    for prop in (True,False):
        for sg in(.6,4.):
            E=[];F=[]
            for _ in range(8):
                N=6;A0=rng.uniform(.5,2,N);W=rng.uniform(.2,1,(N,N))+np.eye(N)*rng.uniform(0,2);W/=W.sum(1)[:,None];k=rng.uniform(.7,1.4,N);x=1e-4
                S=lambda A,q=None:solve(A,W,sg,f,k,t,s,q,prop);o=S(A0);Y=(o['P']*o['C']).sum();n=S(A0*(1+x),o['q'])
                nat=(o['P']*(n['C']-o['C'])-(1-s)*o['w']*(n['L']-o['L'])).sum()/Y/x;th=[];fr=[]
                for c in I.combinations(range(N),3):
                    T=np.zeros(N);T[list(c)]=1;y=S(A0*(1+x*T),o['q']);g=2*(2*T-1);th.append((g*direct(o,y,t,s)).sum()/Y/x)
                    h=np.log(y['L']/o['L']);r=np.log(y['q']*y['A']/y['P']/(o['q']*o['A']/o['P']));fr.append(h[T>0].mean()-h[T<1].mean());fr[-1]/=r[T>0].mean()-r[T<1].mean()
                E.append((nat,((1+t)+(t+s)*np.mean(fr))*np.mean(th)));F.append((min(fr),max(fr)))
            E=np.array(E);print('D hours from the lottery, income',('equal shares of the revenue','in proportion to earnings')[prop],'sigma',sg,': national %.4f, lottery alone %.4f, largest error %.1e; elasticity found %.4f to %.4f'%(*E.mean(0),abs(E[:,0]-E[:,1]).max(),np.min(F),np.max(F)))
    # a large policy: productivity doubles
    N=6;A0=rng.uniform(.5,2,N);W=rng.uniform(.2,1,(N,N))+np.eye(N);W/=W.sum(1)[:,None];k=np.ones(N);out=[]
    for sg in(.6,4.):
        for K in(1,2,4,8,16):
            tot=0.
            for j in range(K):
                X0,X1=1+j/K,1+(j+1)/K;o=solve(A0*X0,W,sg,f,k,0.,0.);Y=(o['P']*o['C']).sum();v=[]
                for c in I.combinations(range(N),3):
                    T=np.zeros(N);T[list(c)]=1;y=solve(A0*np.where(T>0,X1,X0),W,sg,f,k,0.,0.,o['q']);v.append((2*(2*T-1)*direct(o,y,0.,0.)).sum()/Y)
                tot+=np.mean(v)
            out.append((sg,K,tot))
        r=[a[2] for a in out if a[0]==sg];print('D productivity doubled, sigma',sg,'truth %.4f'%np.log(2),'steps 1,2,4,8,16:',np.round(r,4),'; twice the finer less the coarser:',np.round([2*r[i+1]-r[i] for i in range(4)],4))
    np.save('steps.npy',np.array(out))
if __name__=='__main__':A();Bx();Cx();Dx()

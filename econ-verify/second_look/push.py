"""One push: a seller under added-up records who receives the measured value of new sales. And all equilibria of small games by brute force."""
import numpy as np
rng=np.random.default_rng(77)
def brute():
    games=0;pts=0;wV=wp=9.;wS=9.
    for _ in range(150):
        n=int(rng.integers(4,7));Q=np.sort(rng.uniform(0,2,n));a,b,c,k=rng.uniform(2,3),rng.uniform(.5,1.2),rng.uniform(0,.6),rng.uniform(0,.8);u=a-b*Q;G=c*Q+k*Q*Q/2;m=c+k*Q;U=a*Q-b*Q*Q/2;W=U-G;d=rng.uniform(.3,.9)
        E=[np.array([[0.,u[i]]]) for i in range(n)]            # after the last year everything is repeated
        for it in range(14):
            N=[]
            for i in range(n):
                pay=[];pr=[]
                for j in range(n):
                    p=(1-d)*u[j]+d*E[j][:,1];pay.append((p*(Q[j]-Q[i])-G[j]+G[i])/(1-d)+d*E[j][:,0]);pr.append(p)
                floor=max(x.min() for x in pay)
                P=np.concatenate([np.c_[x[x>=floor-1e-12],y[x>=floor-1e-12]] for x,y in zip(pay,pr)])
                P=P[np.unique(np.round(P,3),axis=0,return_index=True)[1]]
                assert len(P)
                if len(P)>4000:P=P[np.r_[P[:,0].argmin(),P[:,0].argmax(),P[:,1].argmin(),P[:,1].argmax(),rng.choice(len(P),3000,False)]]
                N.append(P)
            E=N
        c0=W.argmax()
        for i in range(n):
            pts+=len(E[i]);wV=min(wV,E[i][:,0].min());s=np.sign(c0-i)
            # grid version of v(Q)
            J=range(i,c0+1) if i<=c0 else range(c0,i+1);v=0.
            for j in J:
                g=m[j];
                if (u[j]-g)*np.sign(Q[j]-Q[i])>0:v=max(v,(u[j]-g)*(Q[j]-Q[i]))
            wS=min(wS,E[i][:,0].min()-v)
            if u[i]>m[i]:wp=min(wp,E[i][:,1].min()-m[i])
            else:wp=min(wp,m[i]-E[i][:,1].max())
        games+=1
    print('all equilibria of %d small games over 14 years, %d pairs of profit and price: never empty; least profit %.1e; least profit less v %.1e; least distance of price on the claimed side of marginal cost %.1e'%(games,pts,wV,wS,wp))
def push():
    worst=9.;ch=0
    for _ in range(3000):
        a,b,c,k,d=rng.uniform(2,4),rng.uniform(.4,1.5),rng.uniform(0,1),rng.uniform(0,1),rng.uniform(.5,.97)
        U=lambda q:a*q-b*q*q/2;G=lambda q:c*q+k*q*q/2;Qc=(a-c)/(b+k);Q0=rng.uniform(.1,1)*Qc;T=30
        S=rng.uniform(0,1.3*Qc,T);prev=np.r_[Q0,S[:-1]];p=rng.uniform(0,a,T)          # any path, any posted prices, any beliefs
        dd=d**np.arange(T);w=dd.copy();w[-1]/=(1-d)
        sub=(U(S)-U(prev)-p*(S-prev))/(1-d);J=(dd*(p*(S-prev)/(1-d)+sub)).sum()-(w*(G(S)-G(Q0))).sum()
        tot=(w*((U(S)-G(S))-(U(Q0)-G(Q0)))).sum();ch=max(ch,abs(J-tot)/(1+abs(tot)));worst=min(worst,((U(Qc)-G(Qc))-(U(Q0)-G(Q0)))/(1-d)-J)
    print('push: seller income equals total gain on 3000 arbitrary paths, prices and beliefs (error %.1e); best path is the efficient quantity at once (least advantage %.1e)'%(ch,worst))
def example():
    # demand 5-p, cost 1, old monopoly price 3, discount .96
    d=.96;c=1;Q0=2;Qc=4;W=lambda q:5*q-q*q/2-c*q;g=W(Qc)-W(Q0);tri=(5*Qc-Qc**2/2)-(5*Q0-Q0**2/2)-c*(Qc-Q0)
    x=2.;f=.8333333;coase=sum(d**(t-1)*(2-(x*f**t)**2/2) for t in range(1,2000));f=.9955;slow=sum(d**(t-1)*(2-(x*f**t)**2/2) for t in range(1,20000))
    print('example: yearly gain %.2f, value %.1f; one payment %.1f; gain without push: plans without memory %.1f, slowest %.1f; old profit a year %.0f, value %.0f'%(g,g/(1-d),tri/(1-d),coase,slow,(3-c)*Q0,(3-c)*Q0/(1-d)))
    r=f_=0
    g_=.8333333;r_=1/(1-d*g_);w=r_*g_*(1-g_)/(1-d*g_*g_);print('  value of new sales to the seller without a push (no memory) %.1f'%(w*4))
def sample():
    # mean demand 5-p from people with different demands; permanent price drawn uniformly in [0,3]; seller maximizes the measured gain
    for n in (200,1000,5000):
        P=rng.uniform(0,3,(4000,n));q=rng.uniform(3,7,(4000,n))-P
        b=((P-P.mean(1)[:,None])*q).sum(1)/((P-P.mean(1)[:,None])**2).sum(1);D=q.mean(1)+b*(1-P.mean(1))   # estimated demand at cost 1
        print('sample of %d people: mean loss of total gain %.5f a year, of 2'%(n,((D-4)**2/2).mean()))
brute();push();example();sample()

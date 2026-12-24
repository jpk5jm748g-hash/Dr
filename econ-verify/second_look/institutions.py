"""Chapter 67: a seller who cannot bind himself, job offers nobody can observe, quality, and cash."""
import numpy as np
rng=np.random.default_rng(2718)
def seller():
    for d in (0.,.5,.9,.96):
        g=1/(1+np.sqrt(1-d));rho=(1-d)/(1-d*g);v=0;H=1.
        # payoff of the seller from the definition: posted markups P, sales H-x with x the effective markup, payments added up; buyers expect the rule P_next=rho*g*x
        def run(x0,R,first=None,T=3000):
            x=x0;tot=0;rec=0.;P_=0.;Q_=R;disc=1.
            for t in range(T):
                y=first if (t==0 and first is not None) else g*x
                P=(1-d)*y+d*rho*g*y;Q=H-y                  # buyers foresee next year's posted markup
                rec+=(P-P_)*Q_;tot+=disc*(P*Q-rec);disc*=d;P_,Q_,x=P,Q,y
                if disc<1e-13:break
            return tot-disc/(1-d)*rec if d<1 else tot
        gain=max(max(run(x,H-x,first=y)-run(x,H-x) for y in np.linspace(.01,1.2*x,60)) for x in (.5,.2,.05))
        x=.5;L=[]
        for t in range(5):x*=g;L.append(x)
        print('discount %.2f: factor per year %.4f, effective markup in years 1-5 of a former monopolist (0.5):'%(d,g),np.round(L,3),'; best one-time deviation gains %.1e; with a binding promise 0.25 for ever'%gain)
def offers():
    """menu: (a) a fixed payment w0-what per old hour, whatever she does; (b) sell the old hours to the fund at the old wage, the fund places her at the best offer"""
    N=400000;w0=1.;o=np.minimum(rng.lognormal(-.4,.35,N),1.);v=rng.uniform(0,1,N)      # best offer, value of her time; she worked at w0, so v<w0
    need=(w0-o).mean()
    for what in (.5,o.mean(),.8,1.):
        a=w0-what+np.maximum(o,v);b=w0;A=a>b;gain=np.maximum(a,b)-w0;cost=np.where(A,w0-what,w0-o).mean();ideal=np.maximum(o,v);real=np.where(A,np.maximum(o,v),o)
        print('job offers: reference wage %.2f: loser share %d, cost %.3f of the old wage bill (least possible %.3f), %.0f%% take the fixed payment, share of the possible value of time and work reached %.3f'%(what,(gain<-1e-12).sum(),cost,need,100*A.mean(),real.mean()/ideal.mean()))
def quality():
    w=0
    for _ in range(20000):
        s,dm,pi=rng.uniform(0,2),rng.uniform(0,2),rng.uniform(.01,1);cut=s-pi*(dm/pi)>0;w+=cut!=(s>dm)
    print('quality: decisions that differ from the efficient one',w,'of 20000')
def cash():
    d,ph,T,F=.96,.03,400,20000;y=1+d*ph/(1-d);alive=F;A=0.;lo=0
    for t in range(T):
        A=A/d if t else 0.;A+=alive*y-F;alive-=rng.binomial(int(alive),ph)
    print('cash: surcharge %.3f; fund after %d years relative to the present value of all it had to pay %.4f'%(y-1,T,A*d**(T-1)/(F/(1-d))))
if __name__=='__main__':seller();offers();quality();cash()

"""The Korean household electricity tariff of 2019: gains of every household from the meter alone,
and the contract 'old bill for the old use, cost for every kWh more or less' (Proposition 79.34)."""
import numpy as np, time
T0=time.time()
def B0(x,summer=False,ded=4000,mn=1000):
    a,b=(300,450) if summer else (200,400)
    base=910 if x<=a else 1600 if x<=b else 7300
    v=base+93.3*min(x,a)+187.9*max(0,min(x,b)-a)+280.6*max(0,x-b)
    if x<=200: v=max(min(v,mn),v-ded)
    return v
def m0(x): return 93.3 if x<=200 else 187.9 if x<=400 else 280.6
c0=125.5
print("won a year before tax, low voltage, same use in every month, use unchanged")
print("use | old bill a month | summer steps (plan 1) | one price (plan 3) | plan 1 and end of the deduction")
W=[]
for x in (50,100,150,200,250,300,350,400,450,600,800):
    p1=2*(B0(x)-B0(x,True)); p3=12*(B0(x)-c0*x); act=2*(B0(x)-B0(x,True,0,0))+10*(B0(x)-B0(x,False,0,0))
    print(f"{x:4d} | {B0(x):8.0f} | {p1:9.0f} | {p3:9.0f} | {act:9.0f}")
xs=np.arange(1,1001); g3=np.array([B0(x)-c0*x for x in xs]); print("one price: gain from use",xs[(g3>0)&(xs>50)][0],"kWh; least gain a year",round(12*g3.min()),"at",xs[g3.argmin()],"kWh")
ga=np.array([2*(B0(x)-B0(x,True,0,0))+10*(B0(x)-B0(x,False,0,0)) for x in xs]); print("plan 1 with the end of the deduction: least gain",round(ga.min()),"for use",xs[ga<ga.min()+1][0],"to",xs[ga<ga.min()+1][-1],"kWh; losers up to",xs[ga<-1][-1],"kWh; with tax",round(ga.min()*1.137))
# households by use, end of 2014 (KEEI 16-11, table 3): thousand households, million kWh a month
bands=[(4104,171),(5112,780),(6899,1740),(5239,1790),(983,428),(238,191)]
N=sum(b[0] for b in bands); print("\nhouseholds",N,"thousand; mean use %.0f kWh"%(1000*sum(b[1] for b in bands)/N))
# inside a band use is spread evenly in an interval with the published mean; the last band is exponential
def pts(i,h,e):
    m=1000*e/h; lo,hi=[(0,100),(100,200),(200,300),(300,400),(400,500),(500,None)][i]
    if hi is None: q=(np.arange(200)+.5)/200; return lo-(m-lo)*np.log(1-q),h/200
    u=(np.arange(200)+.5)/200; r=(m-lo)/(hi-lo); return lo+(hi-lo)*u**(1/r-1),h/200
P=[(x,w) for i,(h,e) in enumerate(bands) for x in pts(i,h,e)[0] for w in [pts(i,h,e)[1]]]
X=np.array([p[0] for p in P]); w=np.array([p[1] for p in P]); G=np.array([B0(x)-c0*x for x in X])
L=G<0
print("one price, model against the task force (use of 2017): losers %.0f against 14270 thousand, mean loss %.0f against 4361; winners %.0f against 8110, mean gain %.0f against 7508"%(w[L].sum(),-(G[L]*w[L]).sum()/w[L].sum(),w[~L].sum(),(G[~L]*w[~L]).sum()/w[~L].sum()))
print("money that changes hands, task force: losers %.1f, winners %.1f billion a month; balance of the company %.1f"%(14.27*4.361,8.11*7.508,14.27*4.361-8.11*7.508))
print("summer steps, hot year: households 16.29 x 10142 x 2 = %.1f with tax, %.1f without; company 284.7"%(16.29*10.142*2,16.29*10.142*2/1.137))
print("\ncontract: old bill for old use, price k for the difference. Gain per household and month; nobody loses")
for k in (100.,125.5,150.):
    for e in (.1,.2,.3):
        m=np.array([m0(x) for x in X]); f=lambda p: X*m**e*p**(1-e)/(1-e)
        gain=(f(m)-f(k))-X*(m-k); tot=(gain*w).sum()/1e6
        print(f"  k={k:5.1f} elasticity {e}: least {gain.min():6.1f}, mean {np.average(gain,weights=w):6.0f} won; users above 400 kWh {np.average(gain[X>400],weights=w[X>400]):6.0f}; all {12*tot:6.1f} billion a year; use changes {100*((X*(m/k)**e-X)*w).sum()/(X*w).sum():+.1f}%")
# attack on the proposition: random concave worths on a grid, random old tariffs
rng=np.random.default_rng(7934); bad=0; mx=0; n1=0
grid=np.arange(0,61)
for _ in range(20000):
    n=int(rng.integers(1,6)); mc=rng.uniform(.5,3); step=np.sort(rng.uniform(.2,5,61)); 
    if rng.random()<.3: rng.shuffle(step)
    B=rng.uniform(0,5)+np.concatenate([[0],np.cumsum(step)[:-1]])+(grid>30)*rng.uniform(0,5)
    tot=0;best=0;sup=0
    for i in range(n):
        v=np.concatenate([[0],np.cumsum(np.sort(rng.uniform(0,6,60))[::-1])]); x0=int(np.argmax(v-B)); new=B[x0]+mc*(grid-x0); x1=int(np.argmax(v-new))
        g=(v-new)[x1]-(v-B)[x0]; bad+=g<-1e-9; sup=max(sup,abs((new[x1]-mc*x1)-(B[x0]-mc*x0))); tot+=v[x1]-mc*x1; best+=(v-mc*grid).max(); n1+=1
    bad+=sup>1e-9; mx=max(mx,best-tot); bad+=best-tot>1e-9
print(f"\n79.34: {n1} households under 20000 random tariffs: violations {bad}; largest shortfall from the greatest total {mx:.1e}; time {time.time()-T0:.0f} s")

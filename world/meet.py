"""Attacks on Theorems 79.15 to 79.17: where the difficulties meet."""
import numpy as np, itertools
from scipy.optimize import linprog, minimize, brentq
R=np.random.default_rng(7915)
def say(n,c,b,x=''):print('%-56s cases %6d  violations %d %s'%(n,c,b,x),flush=True)
# prudent worths: positive mixtures of exponentials, logarithm, powers and lines
def prudent():
    w=R.random(4)*(R.random(4)<.6);w[0]+=.05;a=R.uniform(.2,2);r=R.uniform(.2,3)
    return lambda y:-w[0]*np.exp(-a*y)+w[1]*np.log(y+3)-w[2]*(y+3)**(-r)+w[3]*.2*y
x=np.linspace(-1,4,2001);c=b=0
for _ in range(4000):
    f=prudent();q=R.uniform(.01,1);g=R.uniform(.05,3);p=f(x)-(1-q)*f(x+g);c+=1;b+=np.diff(p,2).max()>1e-10 or np.diff(p).min()<-1e-10
say('79.15(i) the condition to stay is concave',c,b)
def worst(f,q,g,o,dl,P,tries):
    """least mean of a cycle of length P under which she stays in every period"""
    ps=lambda y:f(y)-(1-q)*f(y+g);D=np.array([[dl**(((s-t-1)%P)+1)/(1-dl**P) for s in range(P)] for t in range(P)])
    best=np.inf
    for _ in range(tries):
        r=minimize(lambda y:y.mean(),R.uniform(-1,3,size=P),constraints={'type':'ineq','fun':lambda y:ps(y)+q*D@f(y)-q*o},bounds=[(-1,4)]*P,method='SLSQP')
        if r.success and (ps(r.x)+q*D@f(r.x)-q*o).min()>-1e-9:best=min(best,r.fun)
    return best
c=b=0
for _ in range(700):
    f=prudent();q=R.uniform(.05,.9);g=R.uniform(.1,2);dl=R.uniform(.1,.9);h=lambda y:f(y)-(1-q)*f(y+g)+q*dl/(1-dl)*f(y);a=R.uniform(-.8,2.5);o=h(a)/q
    m=worst(f,q,g,o,dl,int(R.integers(2,5)),4)
    if m<np.inf:c+=1;b+=m<a-1e-5
say('79.15(ii) no cycle does better than fixed payments',c,b)
# without prudence cycles can do better: a worth that stops to rise at z, searched on a grid of two-year cycles
c=k=0;gr=np.linspace(-1,4,501);A,B=np.meshgrid(gr,gr,indexing='ij')
for _ in range(300):
    z=R.uniform(1,2.5);f=lambda y:np.minimum(y,z)+.01*y;q=R.uniform(.05,.4);g=R.uniform(.3,2);dl=R.uniform(.1,.9);h=lambda y:f(y)-(1-q)*f(y+g)+q*dl/(1-dl)*f(y)
    a=R.uniform(-.8,2.5);o=h(a)/q;ps=lambda y:f(y)-(1-q)*f(y+g);one=gr[h(gr)>=q*o-1e-12].min()
    N=lambda u,v:(dl*f(v)+dl*dl*f(u))/(1-dl*dl);ok=(ps(A)+q*N(A,B)>=q*o-1e-12)&(ps(B)+q*N(B,A)>=q*o-1e-12)
    c+=1;k+=((A+B)/2)[ok].min()<one-.03
print('without prudence: cycles do better in %d of %d'%(k,c),flush=True)
# 79.16: one person, two news at the start and two later, two outcomes that others decide; log worth; a bank at fair odds
c=b=0
for _ in range(1500):
    be=R.uniform(.5,1);p=R.uniform(.2,.8);g0=R.uniform(1,3,size=2);pay=R.normal(0,.5,size=(2,2,2))  # answer now, outcome of others, date
    # worth of a stream with the bank: consumption is smoothed over dates and outcomes
    def W(m):t=m/(1+be);return (1+be)*np.log(t)
    S=np.array([sum((p,1-p)[o]*(pay[a,o,0]+be*pay[a,o,1]) for o in(0,1)) for a in(0,1)])
    lie=[[W(g0[n]*(1+be)+S[a]) for a in(0,1)] for n in(0,1)];c+=1
    # numerically: best use of the bank, state by state
    n,a=R.integers(2),R.integers(2);y=np.array([[g0[n]+pay[a,o,d] for d in(0,1)] for o in(0,1)]);w=np.array([[(p,1-p)[o]*(1,be)[d] for d in(0,1)] for o in(0,1)])
    r=minimize(lambda z:-(w*np.log(np.maximum(y+z.reshape(2,2),1e-9))).sum(),np.zeros(4),constraints={'type':'eq','fun':lambda z:(w.ravel()*z).sum()},method='SLSQP',options={'ftol':1e-13,'maxiter':300})
    bad=abs(-r.fun-lie[n][a])>1e-5
    if bad:
        # is the solver at fault? start again near the smooth stream and look for anything better than it
        t=(g0[n]*(1+be)+S[a])/(1+be);fl=lambda z:-(w*np.log(np.maximum(y+z.reshape(2,2),1e-9))).sum();top=-1e9
        for _ in range(20):
            z=(t-y).ravel()+R.normal(0,.05,size=4);q=minimize(fl,z,constraints={'type':'eq','fun':lambda z:(w.ravel()*z).sum()},method='SLSQP',options={'ftol':1e-13,'maxiter':300})
            if abs((w.ravel()*q.x).sum())<1e-9:top=max(top,-q.fun)
        print('  solver',r.status,'least income %.2f'%y.min(),'first try %.6f'%-r.fun,'formula %.6f'%lie[n][a],'again %.6f'%top)
        bad=abs(top-lie[n][a])>1e-5
    b+=bad
    b+=(np.argmax(lie[0])!=np.argmax(lie[1])) and abs(S[0]-S[1])>1e-9
say('79.16 with a bank only the present value counts',c,b)
# 79.17: random slacks of finitely many plans
c=b=y=0
for _ in range(4000):
    m=int(R.integers(1,7));X=R.normal(-.45,1,size=(int(R.integers(2,30)),m));n=len(X)
    r=linprog(np.zeros(n),A_ub=-X.T,b_ub=np.zeros(m),A_eq=np.ones((1,n)),b_eq=[1],bounds=[(0,None)]*n,method='highs-ds')
    d=linprog(np.r_[np.zeros(m),1],A_ub=np.c_[X,-np.ones(n)],b_ub=np.zeros(n),A_eq=np.r_[np.ones(m),0][None],b_eq=[1],bounds=[(0,None)]*m+[(None,None)],method='highs')
    c+=1;y+=r.status==0;b+=(r.status==0)!=(d.fun>=-1e-9);b+=r.status==0 and (r.x>1e-9).sum()>m+1
say('79.17 lots: conditions and weights',c,b,'(%d possible)'%y)
print('done')

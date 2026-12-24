"""Theorem 65.3: research that pays for everybody. Closed form, direct sums, full model. Standard library only."""
import io,contextlib
from math import exp,log
with contextlib.redirect_stdout(io.StringIO()):exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'korea.py')).read())
def qz(g,r,d):return (1+g)/(1+r),(1-d)/(1+g)
def epsstar(rho=.012,sig=.287,g=.025,r=.04,d=.15,Lg=8):
    q,z=qz(g,r,d);return rho*(1-q*z)/((1-sig)*q**(Lg+1)*(1-z))
def V(mu,eps,rho=.012,sig=.287,g=.025,r=.04,d=.15,Lg=8,H=6000):
    q,z=qz(g,r,d);return sum(q**t*((1-sig)*((1+(mu-1)*(1-z**(t-Lg)))**eps-1 if t>Lg else 0)-(mu-1)*rho) for t in range(H))
# check of the closed form against the sum: derivative at one
for kw in({},dict(r=.06),dict(Lg=0),dict(g=.01,r=.03,d=.1)):
    e=epsstar(**kw);h=1e-6;print('check derivative zero at eps*: %.6f  %.2e'%(e,V(1+h,e,**kw)/h))
print('eps*, rho 1.2%:');print('g    r    delay 0, 8, 15, 20')
for g in(.025,.01):
    for r in(.03,.04,.06,.08):print(g,r,*['%.4f'%epsstar(g=g,r=r,Lg=l) for l in(0,8,15,20)])
print('depreciation 0.10,0.15,0.20,0.30 (g 2.5, r 4, delay 8):',*['%.4f'%epsstar(d=d) for d in(.1,.15,.2,.3)])
def rootmax(eps,**k):
    lo,hi=1.,60.
    for _ in range(80):
        a,b=lo+(hi-lo)/3,hi-(hi-lo)/3
        if V(a,eps,H=2500,**k)<V(b,eps,H=2500,**k):lo=a
        else:hi=b
    m=lo;lo,hi=m,2000.
    for _ in range(60):
        x=(lo+hi)/2
        if V(x,eps,H=2500,**k)>0:lo=x
        else:hi=x
    return m,lo
print('best and largest paying research share (percent of baseline output), present value of gain in years of output; delay 8')
for r in(.04,.06):
    for e in(.03,.05,.09,.11,.15):
        m,b=rootmax(e,r=r);print(r,e,'best %.1f'%(1.2*m),'break-even %.1f'%(1.2*b),'PV %.2f'%V(m,e,r=r),'PV doubling %.2f'%V(2,e,r=r))
print('least elasticity for which doubling pays (g 2.5):')
for r in(.03,.04,.06,.08):
    o=[]
    for l in(0,8,15):
        lo,hi=0.,1.
        for _ in range(50):
            x=(lo+hi)/2
            if V(2,x,r=r,Lg=l,H=2500)>0:hi=x
            else:lo=x
        o.append('%.4f'%hi)
    print(r,*o)
print('full model with capital, share .4, delay 8, r 4%: research share raised to X for good')
def full(X,e,b=.4,lag=8,r=.04,T=120,ramp=0):
    x,y=Eco(b,e,lag),Eco(b,e,lag);D=pk=0;rep=None;lv=[];gr=[]
    for t in range(1,T+1):
        y0,x0=y.Y,x.Y;rh=X if not ramp else .012+(X-.012)*min(1,t/ramp)
        x.step(rh);y.step(.012);gr.append(100*(x.Y/x0-1));lv.append(100*(x.Y/y.Y-1))
        net=x.Y*(1-SI-rh)-y.Y*(1-SI-.012)
        if rep is None:
            D=D*(1+r)-net
            if D<=0 and t>1:rep=t
            pk=max(pk,D/x.Y)
    return lv,gr,rep,pk
for e in(.03,.05,.09,.11,.15):
    for X in(.024,.04,.05):
        lv,gr,rep,pk=full(X,e);print('eps',e,'to %.1f%%'%(100*X),'level y20 %.1f y40 %.1f y120 %.1f'%(lv[19],lv[39],lv[-1]),'growth avg y9-18 %.2f'%(sum(gr[8:18])/10),'repaid',rep,'peak debt %.0f%%'%(100*pk))
print('failure: elasticity zero, doubling stopped after T years, debt in percent of output and permanent cost of interest net of growth')
for T in(8,12,16):
    D=0
    for t in range(T):D=D*1.04/1.025+.012
    print(T,'debt %.1f%%'%(100*D),'cost for ever %.2f%% of output'%(100*D*(1.04/1.025-1)))

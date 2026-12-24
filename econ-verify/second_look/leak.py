"""Corollary 65.4: wages, tax losses and displaced private research. Standard library only."""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'pays.py')).read())
def W(mu,eps,th,lam,Lg=8,r=.04,rho=.012,sig=.287,g=.025,d=.15,H=3000):
    q,z=qz(g,r,d);return sum(q**t*((1-sig)*((1+(mu**th-1)*(1-z**(t-Lg)))**eps-1 if t>Lg else 0)-lam*(mu-1)*rho) for t in range(H))
e=epsstar();print('eps*',e)
for th,lam in((.5,1.3),(.4,1.5),(.7,1.2)):
    h=1e-6;ne=lam*e/th;print('theta',th,'lambda',lam,'needed small step %.4f'%ne,'derivative there %.1e'%(W(1+h,ne,th,lam)/h))
    lo,hi=0,1.
    for _ in range(45):
        x=(lo+hi)/2
        if W(2,x,th,lam)>0:hi=x
        else:lo=x
    print('   needed for doubling %.4f'%hi)
print('lambda/theta allowed for eps .09 .11 .15: ',*['%.2f'%(x/e) for x in(.09,.11,.15)])
print('doubling in the capital model, delay 8, r 4%, theta .5 lambda 1.3')
for b in(.33,.4,.5):
    for ep in(.09,.11,.15):
        x,y=Eco(b,ep,8),Eco(b,ep,8);D=pk=0;rep=None;lv=[]
        for t in range(1,201):
            f=.012*2**.5;x.step(f);y.step(.012);lv.append(100*(x.Y/y.Y-1))
            net=x.Y*(1-SI-.012-1.3*.012)-y.Y*(1-SI-.012)
            if rep is None:
                D=D*1.04-net
                if D<=0 and t>1:rep=t
                pk=max(pk,D/x.Y)
        print(b,ep,'y20 %.1f y40 %.1f y120 %.1f'%(lv[19],lv[39],lv[119]),'repaid',rep,'peak %.1f%%'%(100*pk))

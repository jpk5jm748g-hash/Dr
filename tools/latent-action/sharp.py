"""Exact projections of the two-window latent-action admissible set (chapter 38, Theorem 38).

A = { (d,eps,X1,X2) : d>0, 0<eps<=1, Xj>=0, |Hh_j-(d+Xj)|<=eH, |Qh_j-eps*Xj|<=eQ }.
"""
from fractions import Fraction as F
def pos(x): return x if x>0 else F(0)
def sharp(Hh,Qh,eH,eQ,n=None):
    n=len(Hh)
    m=lambda j,e: pos(Qh[j]-eQ)/e
    M=lambda j,e: (Qh[j]+eQ)/e
    lo=F(0); hi=F(1); infeas=False
    for j in range(n):
        for k in range(n):
            A=(Qh[j]+eQ)-pos(Qh[k]-eQ); B=Hh[j]-Hh[k]-2*eH
            if B>0:
                if A<=0: infeas=True
                else: hi=min(hi,A/B)
            elif B<0:
                if A<0: lo=max(lo,A/B)
            else:
                if A<0: infeas=True
    for j in range(n):                      # d>0 needs U(eps)>0
        lo=max(lo,pos(Qh[j]-eQ)/(Hh[j]+eH))
    if infeas or lo>=hi: return None
    L=lambda e: max([F(0)]+[Hh[j]-eH-M(j,e) for j in range(n)])
    U=lambda e: min([Hh[j]+eH-m(j,e) for j in range(n)])
    dmin,dmax=L(lo),U(hi)
    X=[]
    for j in range(n):
        X.append((max(pos(Qh[j]-eQ)/hi, Hh[j]-eH-dmax, F(0)), min(M(j,lo), Hh[j]+eH-dmin)))
    return dict(eps=(lo,hi),d=(dmin,dmax),X=X,L=L,U=U)
def admissible(d,e,Hh,Qh,eH,eQ):
    if not (d>0 and 0<e<=1): return False
    for j in range(len(Hh)):
        a=max(pos(Qh[j]-eQ)/e, Hh[j]-eH-d); b=min((Qh[j]+eQ)/e, Hh[j]+eH-d)
        if a>b or b<0: return False
    return True
if __name__=='__main__':
    eH=F(1,10**4); eQ=F(1,10**5)
    d0,e0,X0=F(1,2),F(1,20),[F(39,20),F(2)]
    Hh=[d0+X0[0],d0+X0[1]]; Qh=[e0*X0[0],e0*X0[1]]
    print('data  Hh=',[str(x) for x in Hh],' Qh=',[str(x) for x in Qh])
    r=sharp(Hh,Qh,eH,eQ)
    bk={'eps':('0.0494023904','0.0506024096'),'d':('0.4761088710','0.5235119048'),
        'X1':('1.9265880952','1.9737911290'),'X2':('1.9759928571','2.0243959678')}
    def f(x,k=10): return ('%.*f'%(k,float(x)))
    print('eps  sharp [%s, %s]   table 18 [%s, %s]'%(f(r['eps'][0]),f(r['eps'][1]),*bk['eps']))
    print('de   sharp [%s, %s]   table 18 [%s, %s]'%(f(r['d'][0]),f(r['d'][1]),*bk['d']))
    for j in (0,1):
        print('X%d   sharp [%s, %s]   table 18 [%s, %s]'%(j+1,f(r['X'][j][0]),f(r['X'][j][1]),*bk['X%d'%(j+1)]))
    # witnesses and exclusion tests
    eps_lo,eps_hi=r['eps']; dmin,dmax=r['d']
    print('witness at (eps_lo,dmin):',admissible(dmin,eps_lo,Hh,Qh,eH,eQ))
    print('witness at (eps_hi,dmax):',admissible(dmax,eps_hi,Hh,Qh,eH,eQ))
    for s in (F(1,10**9),F(1,10**6)):
        print('outside eps_hi+%s:'%s,admissible(dmax,eps_hi+s,Hh,Qh,eH,eQ),
              ' eps_lo-%s:'%s,admissible(dmin,eps_lo-s,Hh,Qh,eH,eQ),
              ' d>dmax+%s:'%s,any(admissible(dmax+s,eps_lo+F(i,10**7),Hh,Qh,eH,eQ) for i in range(0,200)))

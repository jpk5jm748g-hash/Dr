# Root of the 19.12 matching equation f(X)=(X+1)ln(cX/(X+1))-ln X-L2 with c=(3pi/2)Omega_L (Prop. 42.8).
# Sign changes are certified with mpmath interval arithmetic; alpha0/beta = 2X.
from mpmath import mp, iv, mpf, pi, log, sqrt
mp.dps=50; iv.dps=50
def f_iv(X,c,L2):
    X=iv.mpf(X);return (X+1)*iv.log(c*X/(X+1))-iv.log(X)-L2
def root(c,L2):
    a,b=mpf(10),mpf(5000)
    assert (f_iv(a,c,L2)).b<0 and (f_iv(b,c,L2)).a>0
    for _ in range(200):
        m=(a+b)/2;v=f_iv(m,c,L2)
        if v.b<0:a=m
        elif v.a>0:b=m
        else:break
    return a,b
cl=299792458; hbar=mpf('1.054571817e-34'); G=mpf('6.67430e-11'); Mpc=mpf('3.0856775814913673e22')
lP=sqrt(hbar*G/cl**3)
cases=[]
for name,L2 in (("manuscript (L0/R0)^2=2.8585e123",iv.log(iv.mpf('2.8585e123'))),
                ("L0=2pi c/H0, R0=l_P, H0=67.36",None)):
    if L2 is None:
        H0=mpf('67.36')*1000/Mpc;L0=2*pi*cl/H0;L2=iv.log(iv.mpf((L0/lP)**2));print('L0 [m]=',mp.nstr(L0,8),' (L0/lP)^2=',mp.nstr((L0/lP)**2,8))
    for Om in ('0.6774','0.6847','0.6920'):
        c=iv.mpf(3)*iv.pi/2*iv.mpf(Om)
        a,b=root(c,L2)
        print(name,'Omega_L=',Om,'c=',mp.nstr(c.mid,6),' alpha0/beta in [',mp.nstr(2*a,8),',',mp.nstr(2*b,8),']')
c=iv.mpf('2.86');a,b=root(c,iv.log(iv.mpf('2.8585e123')));print('check fiducial c=2.86: alpha0/beta in [',mp.nstr(2*a,8),',',mp.nstr(2*b,8),']')

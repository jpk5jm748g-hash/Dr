# float exploration of the 441 shooting problem (not rigorous)
import numpy as np, os
q=1.602176634e-19; kB=1.380649e-23; e0=8.8541878128e-12; eps=11.7*e0
N=1e22; d=0.2e-6; T=float(os.environ.get('T441','150')); D=51.84241765564262e-6; Lc=D-2*d
VT=kB*T/q
Eg=1.17-4.73e-4*T*T/(T+636); Nc=2.8e25*(T/300)**1.5; Nv=1.04e25*(T/300)**1.5
ni=np.sqrt(Nc*Nv)*np.exp(-Eg/(2*VT))
aD=2*np.exp(0.0455/VT)/Nc; aA=4*np.exp(0.04439/VT)/Nv
from scipy.optimize import brentq
nR=brentq(lambda m:m-ni*ni/m-N/(1+aD*m),1e10,2e22,xtol=1e-6,rtol=1e-15)
pL=brentq(lambda m:m-ni*ni/m-N/(1+aA*m),1e10,2e22,xtol=1e-6,rtol=1e-15)
phR=VT*np.log(nR/ni); phL=-VT*np.log(pL/ni)
print("ni",ni,"phiR-phiL",phR-phL, nR/N, pL/N)
Q=q/eps; K=2*Q*VT
n=lambda f: ni*np.exp(f/VT); p=lambda f: ni*np.exp(-f/VT)
HA=lambda f: VT*(n(f)+p(f))+N*f+N*VT*np.log1p(aA*p(f))
HD=lambda f: VT*(n(f)+p(f))-N*f+N*VT*np.log1p(aD*n(f))
from scipy.integrate import solve_ivp
def g(z,y):
    f=y[0]; base=n(f)-p(f)
    if z<d: base+=N/(1+aA*p(f))
    elif z>D-d: base-=N/(1+aD*n(f))
    return [y[1],Q*base]
def shoot(s):
    sol=solve_ivp(g,[0,D],[phL,s],method='LSODA',rtol=1e-12,atol=1e-14,max_step=2e-9,dense_output=True,
        events=None)
    return sol
def F(s):
    sol=solve_ivp(g,[0,d],[phL,s],method='DOP853',rtol=1e-13,atol=1e-16)
    y=sol.y[:,-1]
    sol=solve_ivp(g,[d,D-d],y,method='DOP853',rtol=1e-13,atol=1e-16)
    y2=sol.y[:,-1]; 
    sol=solve_ivp(g,[D-d,D],y2,method='DOP853',rtol=1e-13,atol=1e-16)
    return sol.y[0,-1]-phR,y,y2,sol.y[:,-1]
for s in [1e3,1e4,3e4,1e5,3e5,1e6]:
    try: print(s,F(s)[0])
    except Exception as e: print(s,e)

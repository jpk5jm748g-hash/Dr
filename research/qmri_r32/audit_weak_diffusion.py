# Independent rational audit of QMRI R32 weak diffusion and matrix-budget composition.
from fractions import Fraction as F
from math import isqrt, ceil, factorial
from itertools import product
S=10**24
def su(x):
 k=ceil(x*S*S);a=isqrt(k);return F(a+(a*a<k),S)
def up(x):return F(ceil(x*S),S)
D=F("2.299459634e-9");gam=F("2.6752218708e8");L=F(1,25000);r=F(1,10**6)
G=list(map(F,["159.920","52.745","66.705"]))
FL=[[".000002671616304",".000006343232607"],[".000010132142938",".000021264285876"],[".000007802411802",".000016604823605"]]
rows=[]
for q in product([0,1,2,-1],repeat=3):
 f=[F(FL[i][abs(q[i])-1]) if q[i] else F(0) for i in range(3)]
 ts=[f[i]+2*r if q[i] else F(0) for i in range(3)]
 ev=sorted({F(0),max(ts)}|{x for i in range(3) if q[i] for x in (r,r+f[i],ts[i])})
 def h(t):
  x,y,z=[G[i]*max(F(0),min(F(1),t/r,(ts[i]-t)/r)) if q[i] else F(0) for i in range(3)]
  return [up(gam*L*su(x*x+z*z/4)),up(gam*L*su(y*y+z*z/4)),up(gam*L*su(x*x+y*y+z*z))]
 hv=[h(t) for t in ev]
 ar=[sum((b-a)*(x[i]+y[i])/2 for a,b,x,y in zip(ev,ev[1:],hv,hv[1:])) for i in range(3)]
 # Integrate in reversed order independently using suffix integral polynomials.
 suffix=[F(0)]*3;E=F(0)
 for lo,hi,x,y in reversed(list(zip(ev,ev[1:],hv,hv[1:]))):
  dt=hi-lo
  for i in range(3):
   b=[suffix[i],dt*y[i],dt*(x[i]-y[i])/2]
   a=[14+ar[i]-b[0],-b[1],-b[2]]
   E+=dt*sum(c*d/F(k+j+1) for k,c in enumerate(b) for j,d in enumerate(a))
   suffix[i]+=b[1]+b[2]
 assert suffix==ar
 rows.append(D/L**2*F(12,8)*E)
diff=su(2*sum(e*e for e in rows))
assert diff<F("0.116695")
# Separately checked certificate summary: not a replay of 3D finite rotation witness.
components=list(map(F,["0.116695","0.032952","0.001834","0.000614","0.000114"]))
floor=F("0.378818")
assert sum(components)<floor and floor-sum(components)>F("0.226")
print("R32 exact independent weak diffusion bound:",float(diff))
print("R32 summary triangle margin:",float(floor-sum(components)))
print("Scope: weak diffusion and supplied summary composition only; finite rotation matrix not replayed.")

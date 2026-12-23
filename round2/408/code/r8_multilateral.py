"""Explicit coupled physical-wall benchmark with four holes in one rock domain.
A harmonic log supersolution plus monotone-domain comparison gives finite-time
heat bounds. This is not a site-specific or unbounded-formation solution."""
import json,numpy as np
from mpmath import iv as I
from pathlib import Path
import study as s
D=Path(__file__).resolve().parent.parent/'data';I.dps=45;M=lambda x:I.mpf(float(x));lo=lambda a:float(np.nextafter(float(a.a),-np.inf));hi=lambda a:float(np.nextafter(float(a.b),np.inf))
def main():
 rb=M(.125);D0=M(400);L=M(2000);k=M(2.7);d=M(16.94122314453125);r=M(s.hydraulics(2000,14.,'combined')[0]);c=M(14)*M(4180)/4;gamma=2*I.pi*rb*k*r
 # Sides x=-50,350, y=-50,50; centers (0,0),(100,0),(200,0),(300,0).
 B=[];U=[]
 for i in range(4):
  br=[];ur=[]
  for j in range(4):
   sep=M(abs(i-j)*100)
   if i==j:br.append(I.log(D0/rb)+gamma/rb);ur.append(I.log(D0/rb))
   else:br.append(I.log(D0/(sep+rb))-gamma/(sep-rb));ur.append(I.log(D0/(sep-rb)))
  B.append(br);U.append(ur)
 nom=np.array([[(float(v.a)+float(v.b))/2 for v in row] for row in B]);a=np.linalg.solve(nom,np.full(4,float(d.a)));assert a.min()>0
 # Proposal only. Direct interval residual check establishes Robin supersolution.
 a=[M(float(x)*(1+1e-9)) for x in a];checks=[sum(v*w for v,w in zip(row,a))-d for row in B];assert min(lo(v) for v in checks)>0
 wall=[sum(v*w for v,w in zip(row,a)) for row in U];assert max(hi(v) for v in wall)<lo(d)
 J=[c*(d-v)*(1-I.exp(-L/(c*r))) for v in wall];lb=lo(sum(J));old=json.loads((D/'r8_wall.json').read_text());ub=old['finite_30y_mean_heat_W'][1];assert 0<lb<ub
 obj=dict(scope='single coupled rectangular homogeneous rock prism, four physical cylindrical holes, local Robin transfer, insulated ends, fixed Dirichlet outer sides; same reference coefficients as R7',cross_section_m=[400,100],length_m=2000,centers_m=[0,100,200,300],log_coefficients_K=[float(v.a) for v in a],robin_residual_lower_K=[lo(v) for v in checks],wall_deficit_upper_K=[hi(v) for v in wall],instantaneous_heat_lower_W=lb,finite_30y_mean_heat_W=[lb,ub],upper_source='domain inclusion vs disjoint 50m annuli')
 (D/'r8_multilateral.json').write_text(json.dumps(obj,indent=2));print(obj,flush=True)
if __name__=='__main__':main()

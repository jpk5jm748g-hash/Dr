"""Energy lower bound for R8 connected four-hole transient. Analytic trace lifting;
mpmath interval arithmetic for constants. No meshing or field data required."""
import json
from pathlib import Path
from mpmath import iv as I
import numpy as np
import study as s
I.dps=45; D=Path(__file__).resolve().parent.parent/'data'; M=lambda x:I.mpf(float(x)); lo=lambda x:float(np.nextafter(float(x.a),-np.inf));hi=lambda x:float(np.nextafter(float(x.b),np.inf))
def main():
 a=M(50);b=M(.125);eps=b/a;f=1/(1-eps);k=M(2.7);L=M(2000);c=M(14)*M(4180)/4;d=M(16.94122314453125);r=M(s.hydraulics(2000,14.,'combined')[0]);N=4
 # F_radial plus compact-in-x streamfunction correction; exact trace flux.
 # Upper integral of |F|^2 over a square hole, dimensionless.
 E0=I.log(I.sqrt(2)/eps)/(2*I.pi)
 cross=(f-M(.5)+eps*(1+I.pi/2))/I.pi**2
 correction=(1+f*f)/(3*I.pi**2)
 E=E0+cross+correction
 # Cauchy-Schwarz in the transient energy identity, outlet term split optimally.
 lam=M(.5)*L/c # exact minimizer, since r+L/(2c) = r+lambda
 Z=L*((r+L/(2*c)-lam)**2+L**2/(12*c**2))/r+2*c*lam**2+L*E/k
 lower=lo(N*d*L**2/Z)
 old=json.loads((D/'r8_multilateral.json').read_text());upper=old['finite_30y_mean_heat_W'][1];assert old['finite_30y_mean_heat_W'][0]<lower<upper
 res=dict(scope=old['scope'],trace_lifting_energy_upper=hi(E),radial_energy_upper=hi(E0),cross_energy_upper=hi(cross),correction_energy_upper=hi(correction),outlet_split_lambda=hi(lam),one_hole_dual_norm_squared_upper=hi(Z),instantaneous_heat_lower_W=lower,finite_30y_mean_heat_W=[lower,upper],prior=old['finite_30y_mean_heat_W']);(D/'r9_coupled.json').write_text(json.dumps(res,indent=2));print(res)
if __name__=='__main__':main()

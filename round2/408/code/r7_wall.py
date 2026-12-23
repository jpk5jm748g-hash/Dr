"""Certified steady and finite-horizon heat bounds for an explicit PHYSICAL
cylindrical annulus benchmark (four isolated annuli, Dirichlet outer radius).
The benchmark does not identify a real multilateral site."""
from mpmath import iv as I
import json,numpy as np
from pathlib import Path
import study as s
I.dps=45;M=lambda a:I.mpf(float(a));D=Path(__file__).resolve().parent.parent/'data'
lo=lambda a:float(np.nextafter(float(a.a),-np.inf));hi=lambda a:float(np.nextafter(float(a.b),np.inf))
def pair(a):return [lo(a),hi(a)]
def main():
 rb=M(.125);R=M(50.);L=M(2000.);k=M(2.7);Cv=M(2.4e6);c=M(14.)*M(4180.)/4;d=M(16.94122314453125);r=M(s.hydraulics(2000,14.,'combined')[0]);T=M(30*s.YEAR);ell=I.log(R/rb);res=ell/(2*I.pi*k);a=r+res;lam=1/(c*a);q=d/a;ex=I.exp(-lam*L);J0=q*(1-ex)/lam
 Iw=R**2/(2*I.pi*k**2)*(M(.25)-I.exp(-2*ell)*(ell**2/2+ell/2+M(.25)))
 q2=q**2*(1-ex**2)/(2*lam);P=k*Iw*lam**2*q2
 corr=-k*Iw*lam**2*q**2*ex*L/d;rem=P/d
 stead=J0+corr+I.mpf([-hi(rem),hi(rem)]);primal=I.sqrt(L*P/(4*r));assert lo(stead)>0
 # Poincare on radial rays, ||v||_2 <= R/2 ||grad v||_2.
 theta=I.sqrt(Cv*Iw*q2)+I.sqrt(Cv)*R/2*I.sqrt(P/k)
 # exact adjoint is negative axial reflection of the stationary deficit / d.
 timeerr=2*theta**2/(d*T);finite=stead+I.mpf([-hi(timeerr),hi(timeerr)])
 # hydraulic acceptance from prior certified marginal (fixed cycle).
 aheat=M(.0311211);hyd=M(14.849);heat=(1/(M(s.ETA_W)*aheat)-1)*hyd;v=M(14.456775141656504)/M(s.RHO);dpressure=hyd/v
 obj=dict(scope='4 isolated annular cylinders, radius 50 m isothermal exterior, insulated axial ends, homogeneous rock and fixed flow/return',outer_radius_m=50.,rock_resistance_KmW=pair(res),trial_steady_W=pair(4*J0),primal_steady_error_W=hi(4*primal),dual_correction_W=pair(4*corr),dual_remainder_W=hi(4*rem),steady_heat_W=pair(4*stead),finite_30y_error_vs_steady_W=hi(4*timeerr),finite_30y_mean_heat_W=pair(4*finite),twist_required_extra_heat_W=hi(heat),twist_extra_pressure_reference_Pa=hi(dpressure),twist_gain_slope_W_per_W=hi(1/(M(s.ETA_W)*aheat)-1),twist_max_added_pressure_for_1kW_heat_Pa=lo(M(1000.)/(v*(1/(M(s.ETA_W)*aheat)-1))))
 (D/'r7_wall.json').write_text(json.dumps(obj,indent=2));print(obj,flush=True)
if __name__=='__main__':main()

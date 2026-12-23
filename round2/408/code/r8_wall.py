"""Positive-semigroup terminal storage bounds for the R7 physical annulus.
All interval evaluation uses mpmath.iv. General coupled-domain comparison is
proved in the manuscript for local Robin coupling; no site simulation claimed."""
from mpmath import iv as I
import json,numpy as np
from pathlib import Path
import study as s
I.dps=45; M=lambda x:I.mpf(float(x)); D=Path(__file__).resolve().parent.parent/'data'
lo=lambda x:float(np.nextafter(float(x.a),-np.inf)); hi=lambda x:float(np.nextafter(float(x.b),np.inf))
def pair(x):return [lo(x),hi(x)]
def main():
 rb=M(.125);R=M(50);L=M(2000);k=M(2.7);Cv=M(2.4e6);c=M(14)*M(4180)/4;d=M(16.94122314453125);r=M(s.hydraulics(2000,14.,'combined')[0]);T=M(30*s.YEAR)
 ell=I.log(R/rb);a=r+ell/(2*I.pi*k);lam=1/(c*a);q=d/a;ex=I.exp(-lam*L);Iw=R**2/(2*I.pi*k**2)*(M(.25)-I.exp(-2*ell)*(ell**2/2+ell/2+M(.25)))
 q2=q**2*(1-ex**2)/(2*lam);P=k*Iw*lam**2*q2
 n0=I.sqrt(Cv*Iw*q2);err=I.sqrt(Cv)*R/2*I.sqrt(P/k);n=n0+err
 overlap0=Cv*Iw*q*q*ex*L;overlaperr=2*n0*err+err*err
 decay=I.exp(-4*k*T/(Cv*R**2));terminal_error=decay*n*n
 # 0<=theta(T)<=theta_s, 0<=Utheta_s. Lower terminal pairing
 # uses exponential norm decay, upper uses order (not triangle factor 2).
 corr_lo=max(0,lo(4*(overlap0-overlaperr-terminal_error)/(d*T)));corr_hi=hi(4*(overlap0+overlaperr)/(d*T))
 old=json.loads((D/'r7_wall.json').read_text());stead=old['steady_heat_W'];l=lo(M(stead[0])+M(corr_lo));u=hi(M(stead[1])+M(corr_hi));assert l>=old['finite_30y_mean_heat_W'][0] and u<=old['finite_30y_mean_heat_W'][1]
 obj=dict(scope=old['scope'],decay_factor_upper=hi(decay),steady_temperature_mass_norm_trial=pair(n0),steady_temperature_mass_norm_error_upper=hi(err),terminal_overlap_trial=pair(overlap0),overlap_error_upper=hi(overlaperr),mean_heat_excess_lower_W=corr_lo,mean_heat_excess_upper_W=corr_hi,steady_heat_W=stead,finite_30y_mean_heat_W=[l,u],prior_finite_30y_mean_heat_W=old['finite_30y_mean_heat_W'],interval_width_reduction=1-(u-l)/(old['finite_30y_mean_heat_W'][1]-old['finite_30y_mean_heat_W'][0]))
 (D/'r8_wall.json').write_text(json.dumps(obj,indent=2));print(obj,flush=True)
if __name__=='__main__':main()

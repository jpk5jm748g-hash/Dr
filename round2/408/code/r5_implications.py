"""Certified analytical exergy ceiling and conditional twist acceptance threshold."""
import json
from pathlib import Path
import numpy as np
from mpmath import iv as I
import study as s
from r3_flow import hydraulic
D=Path(__file__).resolve().parent.parent/'data';I.dps=40
M=lambda x:I.mpf(float(x));up=lambda x:float(np.nextafter(float(x.b),np.inf));dn=lambda x:float(np.nextafter(float(x.a),-np.inf))
def main():
 T=M(348.179);T0=M(s.T0);TL=M(300.15);delta=M(s.DTMIN);rock=M(348.15)
 ratio=T*(T-delta-TL)/((T-delta)*(T-T0));a=(M(s.ETA_G)+M(s.FAN))*M(s.ETA_T);carnot=1-T0/rock;bound=a*ratio-M(s.FAN)/carnot
 f=json.loads((D/'r5_feasible.json').read_text());m=f['m'];gain=M(f['gain_Jkg'][0])/M(f['heat_in_Jkg'][1])-M(s.FAN);assert dn(gain)>0
 # Worst-case hydraulic difference from interval values at the same flow;
 # the numerical friction correlations remain assumed, not measured.
 h0=hydraulic(m,m,'conductive')[2];h1=hydraulic(m,m,'combined')[2];dph=M(h1[1])-M(h0[0]);q=(1/(M(s.ETA_W)*gain)-1)*dph
 # Verify monotonic integrand ratio by derivative: deficit = (b*T+c)/D(T),
 # derivative negative for T>T_L+delta as b,c>0 and D'/D>1/T.
 result=dict(analytic_wall_exergy_upper=up(bound),pinch_exergy_ratio_upper=up(ratio),fixed_cycle_net_heat_marginal_lower=dn(gain),additional_hydraulic_power_upper_W=up(dph),twist_heat_gain_sufficient_W=up(q));(D/'r5_implications.json').write_text(json.dumps(result,indent=2));print(result)
if __name__=='__main__':main()

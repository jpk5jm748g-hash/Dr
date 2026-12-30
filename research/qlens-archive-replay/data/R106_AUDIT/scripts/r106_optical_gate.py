"""A new passive 780 nm finite-cylinder continuum certificate, not a simulated field.
The positive collision ratio and axial incident plane wave are declared new benchmark inputs.
"""
from fractions import Fraction as F
from pathlib import Path
import json, math
BASE=Path(__file__).resolve().parents[2];OUT=BASE/'R106_AUDIT/results'
a=F(1,2000);L=F(1,100);lam=F(780,10**9);R=F(101,10000);T=2*R
beta=F('0.0000545721575');delta=F(1,1000);pi_upper=F(22,7);C_LIGHT=299792458
assert (2*a)**2+L**2<R**2
xmin=F(17,10)*lam/(2*T);assert F(17,10)**2<3
K=2*pi_upper*R/lam
# Exact R105 identities: for x<1/2 transverse <= (1+1/x)/(1-x^2);
# x>=1/2: transverse <=1/x+K/2+1/(1+x). Longitudinal <=1+max(1,1/x).
lo=F(4,3)*(1+1/xmin);hi=K/2+F(8,3);long=1+1/xmin
V=math.floor(max(lo,hi,long))+1
assert F(V)>max(lo,hi,long)
M=math.floor(F(1001)+beta/delta*V)+1;assert F(1001)**2>1+delta**-2
assert F(M)>F(1001)+beta/delta*V
# Axial incidence with transverse y polarization has exactly two cylindrical modes.
# Exact continuum zero-start residual upper: 2*((M-1)/(M+1))^n; tail =0.
threshold=F(13,10**6)
# Logs only choose trial n; the two integer comparisons decide it.
n=math.ceil(math.log(float(threshold/2))/math.log((M-1)/(M+1)))
def good(n):return 2*threshold.denominator*(M-1)**n < threshold.numerator*(M+1)**n
while not good(n):n+=1
while good(n-1):n-=1
assert good(n) and not good(n-1)
ns=n+1000;assert 2*10**6*(M-1)**ns < 7*(M+1)**ns;eta=2*math.exp(ns*math.log((M-1)/(M+1)))
# Bulk edge transmission, local homogeneous Drude, not lens efficiency.
# Re sqrt(eps)>=sqrt(1-beta)>999/1000; Im n=Im eps/(2 Re n).
assert F(999,1000)**2<1-beta
bulk_exp_upper=2*pi_upper/lam*L*beta*delta/F(999,1000)
assert bulk_exp_upper<F(5,1000);Tbulk=1-bulk_exp_upper;assert Tbulk>F(995,1000)
# Same physical density has beta_RF = beta_opt*(f_opt/f_RF)^2.
fr=F(30_000_000_000);fopt=F(C_LIGHT)/lam;ratio=(fopt/fr)**2;opt_in_rf=beta*ratio;rf_in_opt=F(1,2)/ratio
assert opt_in_rf>1 and rf_in_opt<F(1,10**7)
# Strict rational lower bound of -Re eps for optical-density plasma at RF under delta_rf=0.03.
rf_delta=F(3,100);assert 1-opt_in_rf/(1+rf_delta**2)<0
out=dict(scope='New analytical passive optical finite-cylinder model. Declared positive collision ratio and axial input, no executed spatial solution or measured device.',lambda_m=str(lam),a_m=str(a),L_m=str(L),beta=str(beta),delta=str(delta),R_m=str(R),T_m=str(T),q_over_k_min_lower=str(xmin),transverse_low_upper=str(lo),transverse_high_upper=str(hi),longitudinal_upper=str(long),V_norm_upper=V,B_norm_upper=M,angular_modes=[-1,1],continuum_degree_min_for_13uV=n,degree_with_margin=ns,degree_with_margin_diagnostic_eta=eta,degree_with_margin_strict_eta_upper_V_m="7/1000000",bulk_transmission_lower_exact=str(Tbulk),bulk_transmission_lower=float(Tbulk),density_frequency_ratio=float(ratio),optical_edge_density_in_rf_critical_units=float(opt_in_rf),rf_edge_density_in_opt_critical_units=float(rf_in_opt),original_lossless_or_actual_hardware_certified=False)
(OUT/'R106_OPTICAL_FINITE_MODEL_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))

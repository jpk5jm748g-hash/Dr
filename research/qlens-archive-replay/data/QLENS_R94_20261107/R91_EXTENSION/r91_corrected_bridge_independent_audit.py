#!/usr/bin/env python3
"""Independent exact F arithmetic verification of the finite B* correction
certificate anchored to the frozen R91 spatial numerical array. Distinguishes
an exact continuum correction (certified) from saved NPZ alone (uncertified).
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import sys,json,hashlib,numpy as np
sys.set_int_max_str_digits(0)
H=Path(__file__).resolve().parent
x=json.loads((H/'R91_CORRECTED_SPATIAL_EXACT_OPERATOR_BRIDGE.json').read_text())
u=json.loads((H/'R91_ADAPTIVE_EXACT_OPERATOR_CERTIFICATE.json').read_text())
array=H/x['source_array']; frozen=H/x['frozen_basis_file']
assert hashlib.sha256(array.read_bytes()).hexdigest()==x['source_array_sha256']
assert hashlib.sha256(frozen.read_bytes()).hexdigest()==x['frozen_basis_sha256']
with np.load(array) as e, np.load(frozen) as f:
 assert np.array_equal(e['m_orders'],np.arange(-12,14))
 assert np.array_equal(e['radius_nodes_m'],f['radius_nodes_m'])
 assert np.array_equal(e['z_nodes_m'],f['z_nodes_m'])
 assert e['E_r'].shape==(26,16,12)
 assert f['rcard_c'].shape==(4,15,16) and f['zcard_c'].shape==(4,11,12)
E={int(k):F(int(t[0]),int(t[1])) for k,t in u['all_bessel_integral_upper_exact_fraction'].items()}
cap=F(1887,800)
first=2*cap**30/F(factorial(15)**2*17)
tail=first/(1-cap*cap/F(16**2))
theta=E[12]/2+E[13]+F(3,2)*E[14]+2*tail
sr=F(x['radial_cardinal_lebesgue_upper']);sz=F(x['axial_cardinal_lebesgue_upper'])
co=F(x['sum_modal_max_component_square_upper_exact']);q2=F(x['Qh_relative_norm_squared_upper_exact'])
assert q2==F(2)*F(3,100)**2/(1+F(3,100)**2)*(sr*sz)**2*co
K=F(x['Qh_relative_norm_upper_rational']);assert K*K>q2
M=F(295027,500)
R0=F(x['initial_projected_defect_norm_upper_rational_V_m']);assert R0==1+M*K
gamma=(M-1)/(M+1)
n=int(x['chebyshev_selected_robust_index'])
err=theta+4*R0*R0*gamma**(2*n)
assert err==F(int(x['squared_eta_upper_exact_numerator']),int(x['squared_eta_upper_exact_denominator']))
assert err<F(1222,10**8)**2 and err<F(13,10**6)**2
nmin=int(x['chebyshev_minimal_scalar_sufficient_index'])
assert theta+4*R0*R0*gamma**(2*nmin)<F(13,10**6)**2
assert theta+4*R0*R0*gamma**(2*(nmin-1))>=F(13,10**6)**2
assert n==nmin+100
out={'version':'R91','independent_exact_fraction_bridge':'PASS',
 'frozen_cardinal_sha256_verified':True,'executed_new_spatial_npz_sha256_verified':True,
 'exact_correction_polynomial_index':n,'projected_initial_defect_bound_rational':str(R0),
 'upper_eta_less_than_1p2220e_minus5_exact':True,
 'saved_numeric_field_alone_certified':False,'corrected_continuum_operator_field_certified':True,
 'numeric_correction_actually_executed':False}
(H/'R91_CORRECTED_BRIDGE_INDEPENDENT_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
print('R91 corrected spatial -> exact operator bridge independent audit: PASS')
print('n',n,'bound sqrt',float(err)**.5,'source spatial field alone not certified')

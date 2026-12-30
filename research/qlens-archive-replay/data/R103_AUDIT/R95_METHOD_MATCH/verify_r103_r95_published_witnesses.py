#!/usr/bin/env python3
"""Independent integer and provenance replay for the R95 nominal original q4/phi96 computation.
Exact witness moments are re-evaluated by r103_verify_r95_matched_weak.py.
This checker validates modal lower bounds, exact negative-mode coefficient parity,
and the sharp original-R95 global lower integer comparison.
"""
from pathlib import Path
import json,hashlib,numpy as np
root=Path(__file__).resolve().parent
cert=json.loads((root/'R103_R95_METHOD_MATCH_EXACT_WEAK_FIVE_MODE.json').read_text())
rec=cert['outputs'][0]
array=root/rec['new_file']
assert hashlib.sha256(array.read_bytes()).hexdigest()==rec['sha256']
with np.load(array,allow_pickle=False) as d:
 assert np.array_equal(d['m_orders'],np.arange(-12,14))
 assert int(d['quadrature_q'])==4 and int(d['angular_points'])==96 and int(d['polynomial_degree'])==5500
 for m in range(1,13):
  for key,sign in (('E_r',-1),('E_phi',1),('E_z',-1)):
   assert np.array_equal(d[key][12-m],sign*d[key][12+m]),(m,key)
expected={2:412,3:289,4:711,5:648,6:401}
actual={x['m_positive']:x['rigorous_lower_microV_per_m'] for x in rec['per_mode_tests'] if x['witness']=='base_P'}
assert actual==expected,(actual,expected)
sum_sq=2*sum(x*x for x in actual.values())
assert sum_sq==2678982 and sum_sq>1635**2
result={'original_published_positive_mode_microV_per_m':expected,
        'new_r103_exact_fraction_replay_microV_per_m':actual,
        'source_npz_sha256':rec['sha256'],
        'source_npz_original_R95_bytes':False,
        'R95_nominal_quadrature_gauss_per_axis':4,
        'R95_nominal_phi_nodes':96,
        'R95_original_test_thresholds_all_reproduced':True,
        'negative_mode_field_parity_exact_checked':True,
        'reflection_residual_symmetry':'inherited exact reflection symmetry of the finite-cylinder Maxwell model and incident field',
        'orthogonal_signed_mode_squared_bound_microV2_per_m2':sum_sq,
        'integer_comparison':f'{sum_sq} > {1635**2}',
        'strict_global_eta_lower_V_per_m':'1635/1000000',
        'original_binary_recovery':False,
        'original_sampled_RMS_reproduction':False,
        'continuum_upper_under_13e-6_certified':False}
(root/'R103_R95_PUBLISHED_THRESHOLD_REPLAY_CERTIFICATE.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print('PASS R103 R95 historical five exact positive-mode weak thresholds, reflection, 1.635e-3 lower')

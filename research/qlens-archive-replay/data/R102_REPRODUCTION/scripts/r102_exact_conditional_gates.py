#!/usr/bin/env python3
"""Fully rational R96 and R97 conditional handoff comparisons for NEW R102 R95 field.
The inequalities are valid implications, not empirical certifications of their antecedents.
"""
import json
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'
M=F(295027,500); N=5500; gamma=(M-1)/(M+1)
Theta=F(11360750,10**12)
G=json.loads((OUT/'R102_EXACT_CONTINUUM_GRAM_CERTIFICATE.json').read_text())
Q=F(G['results'][0]['Q_over_sqrt_C_strict_or_equal_upper_fraction']);R0=1+M*Q
EF=F(5,10**12);EG=F(1,10**18);D=F(1,10**9)
a=2*gamma**N*R0
b=2*M*M/(1-gamma)**2*(4*EF/(M*M-1)+EG)
c=M*D
res2=Theta**2+(a+b+c)**2
thresh=F(13,10**6)
assert res2<thresh**2
cap=F(12203,10**9) # 1.2203e-5
assert res2<cap**2
print('R96 gate rational PASS:',float(R0),float(a+b+c),'eta<',float(cap))
# R97 one-action acceptance: from outgoing Maxwell full action error+retained residual
rho=F(3,10**6);eps=F(33,10**7)
gate2=Theta**2+(rho+eps)**2
assert gate2<thresh**2
report={'schema':'R102 exact rational implication checks','R95_source_file':G['results'][0]['source_file'],
'R95_source_sha256':G['results'][0]['sha256'],
'model_constants':{'M':str(M),'N':N,'gamma':str(gamma),'Theta_upper':str(Theta),'target':str(thresh)},
'R96_inexact_chebyshev':{'Q_norm_upper':str(Q),'initial_residual_norm_upper':str(R0),
 'per_step_true_operator_defect_cap':str(EF),'per_step_update_error_cap':str(EG),'final_field_lift_cap':str(D),
 'ideal_term_approx':float(a),'all_iterative_errors_approx':float(b),'field_lift_approx':float(c),
 'squared_full_residual_bound_strictly_below_target':bool(res2<thresh*thresh),
 'strict_upper_display_V_per_m':str(cap),
 'exact_decision_was_Fraction':True,'actual_5500_continuum_actions_verified':False},
'R97_one_action':{'rho_certified_required':str(rho),'true_action_error_certified_required':str(eps),
 'square_margin_exact_fraction':str(thresh**2-gate2),
 'strictly_below_target_if_caps_hold':bool(gate2<thresh*thresh),
 'actual_true_operator_error_enclosed':False},
'global_maxwell_residual_accepted':False}
(OUT/'R102_R96_R97_EXACT_CONDITIONAL_GATES.json').write_text(json.dumps(report,indent=2)+'\n')
print('R97 gate rational PASS',float(gate2), '<',float(thresh*thresh))

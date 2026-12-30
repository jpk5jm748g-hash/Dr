#!/usr/bin/env python3
"""R56 mathematically exact constants and R55 interval-power limitation.
No physical continuum field accuracy is claimed by this script.
"""
from pathlib import Path
import json, math
import numpy as np
R=Path(__file__).resolve().parent
base=R.parent
z=np.load(base/'R52_EXTENSION'/'R52_OPEN_COLLOCATION_Q20.npz')
c=json.loads((base/'R55_EXTENSION'/'R55_CERTIFICATE.json').read_text())
a,L,beta,delta=.025,.01,.5,.03
Vol=math.pi*a*a*L
C=beta/(2*delta)*Vol
wmax=beta/delta
alpha=complex(*c['diagnostic_nearest_alpha'])
Ar=np.mean([float(q) for q in c['A_real_interval_W']]);Ai=np.mean([float(q) for q in c['A_imag_interval_W']]);A=complex(Ar,Ai)
B0,B1=map(float,c['B_power_interval_W'])
numface=.5*np.linalg.norm((z['polarization'][1109,:2]-z['polarization'][1110,:2])/z['chi'][1109])
report={
 'model_geometry':'cylinder radius 0.025 m, length 0.010 m; chi=-0.5(r/a)^2/(1+0.03 i) inside',
 'epsilon_real_min_lower_bound':1-beta/(1+delta**2),
 'epsilon_imag_max':beta*delta/(1+delta**2),
 'volume_m3':Vol,
 'weight_wmax':wmax,
 'weight_integral_C_m3':C,
 'L2_electric_residual_sufficient_threshold_V_sqrt_m':1e-5*math.sqrt(C/wmax),
 'R55_fixed_decimal_alpha':[alpha.real,alpha.imag],
 'R55_interval_B_W':[B0,B1],
 'R55_fixed_decimal_alpha_power_mismatch_interval_W':[
     (alpha*A).imag-B1*abs(alpha)**2,(alpha*A).imag-B0*abs(alpha)**2
 ],
 'R55_original_face_half_tangential_jump_V_per_m':float(numface),
 'R56_continuous_matched_candidate_identity':'Let E0=Einc+Vout[P0], P1=chi_cyl*E0; then Einc+Vout[P1]-E0=Vout[P1-P0] on D.',
 'R56_selfconsistent_outgoing_operator':'B=I-Vout Mchi; exact B E=Einc; corrected Landweber E[n+1]=E[n]+tau B*(Einc-B E[n]) converges if B boundedly invertible, 0<tau<2/||B||^2.',
 'status':'Continuum unique-existence and convergent-iteration theory with standard Maxwell assumptions; actual 1e-5 continuum residual has not been numerically evaluated.'
}
(R/'R56_CONTINUUM_AND_INTERVAL_AUDIT.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))

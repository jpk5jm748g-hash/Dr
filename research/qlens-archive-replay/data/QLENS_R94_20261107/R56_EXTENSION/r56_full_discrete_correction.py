#!/usr/bin/env python3
"""Re-run original Q20 outgoing Maxwell collocation; correct R55 alpha by the Maxwell equation, not by a power scalar."""
import json, sys, numpy as np
from pathlib import Path
from scipy.sparse.linalg import LinearOperator, gmres
R=Path(__file__).resolve().parent
B=R.parent
sys.path.insert(0,str(B/'R52_EXTENSION'))
import r52_outgoing_collocation as r52
z=np.load(B/'R52_EXTENSION'/'R52_OPEN_COLLOCATION_Q20.npz')
P=z['polarization']
assert np.allclose(z['points'],r52.points,rtol=0,atol=1e-13)
assert np.allclose(z['chi'],r52.chi_mask,rtol=0,atol=1e-13)
conv,fn=r52.make_operator(r52.create_kernel(20))
A=LinearOperator((3*len(P),3*len(P)),matvec=fn,dtype=complex)
f=(r52.chi_mask[:,None]*r52.Ein_mask).ravel()
alpha=.998184108049566-.0032617312690490508j
p_bad=alpha*P
r_bad=f-A@p_bad.ravel()
res_history=[]
correction,code=gmres(A,r_bad,rtol=1e-12,atol=0,restart=60,maxiter=20,callback=lambda r:res_history.append(float(r)),callback_type='pr_norm')
p_new=p_bad.ravel()+correction
relative=lambda p:float(np.linalg.norm(A@p-f)/np.linalg.norm(f))
report={
    'dataset':'R52_OPEN_COLLOCATION_Q20.npz, original R55 archived binary64 values',
    'operator':'original 20-node per dimension open-dyadic-Green cube collocation, 1264 cells * 3 components',
    'R52_reference_rel_residual':relative(P.ravel()),
    'R55_scaled_rel_residual':relative(p_bad.ravel()),
    'R56_maxwell_GMRES_corrected_rel_residual':relative(p_new),
    'R56_correction_GMRES_code':int(code),
    'R56_correction_GMRES_iterations':len(res_history),
    'R56_correction_relative_error_to_exact_discrete_reference':float(np.linalg.norm(p_new-P.ravel())/np.linalg.norm(P)),
    'original_alpha_magnitude_difference_from_1':float(abs(alpha-1)),
    'alpha_nearest_power_balance':[float(alpha.real),float(alpha.imag)],
    'note':'Corrects the finite-dimensional Q20 collocation equation only, NOT a certified error for the analytic cylinder or full continuous Maxwell operator.'
}
(R/'R56_GMRES_CORRECTION_CERT.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))

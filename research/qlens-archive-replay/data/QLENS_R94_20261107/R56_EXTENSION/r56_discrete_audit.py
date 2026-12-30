import sys, json, numpy as np
from pathlib import Path
from scipy.constants import c
ROOT=Path(__file__).resolve().parent
BASE=ROOT.parent
sys.path.insert(0,str(BASE/'R52_EXTENSION'))
import r52_outgoing_collocation as r52
z=np.load(BASE/'R52_EXTENSION'/'R52_OPEN_COLLOCATION_Q20.npz')
P=z['polarization']; pts=z['points']
assert np.max(abs(pts-r52.points))<1.e-12
assert np.max(abs(z['chi']-r52.chi_mask))<1.e-12
fftk=r52.create_kernel(20)
conv,op=r52.make_operator(fftk)
rhs=(r52.chi_mask[:,None]*r52.Ein_mask).ravel()
alpha=.998184108049566-.0032617312690490508j
out={}
for name,p in [('P_R52_original',P),('P_R55_alpha',alpha*P),('P_R56_repaired',alpha*P+(1-alpha)*P)]:
 res=np.linalg.norm(op(p.ravel())-rhs)/np.linalg.norm(rhs)
 out[name+'_relative_algebraic_residual']=float(res)
out['alpha_51_complex']=[float(alpha.real),float(alpha.imag)]
out['abs_alpha_minus_one']=float(abs(alpha-1))
out['predicted_alpha_relative_residual_from_identity']=[float(abs(alpha-1)-abs(alpha)*out['P_R52_original_relative_algebraic_residual']),float(abs(alpha-1)+abs(alpha)*out['P_R52_original_relative_algebraic_residual'])]
i,j=1109,1110
out['face_baseline_half_tangential_jump_V_per_m']=float(.5*np.linalg.norm((P[i,:2]-P[j,:2])/z['chi'][i]))
out['face_alpha_half_tangential_jump_V_per_m']=float(abs(alpha)*out['face_baseline_half_tangential_jump_V_per_m'])
(ROOT/'R56_DIRECT_RECOMPUTATION.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))

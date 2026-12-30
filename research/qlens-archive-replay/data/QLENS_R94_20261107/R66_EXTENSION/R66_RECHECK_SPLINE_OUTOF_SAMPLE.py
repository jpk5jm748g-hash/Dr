#!/usr/bin/env python3
"""Independent quadrature recheck of saved R66 m0 smooth solution; not an interval cert."""
import sys,time,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import R66_CONTINUOUS_TE0_RECONSTRUCTION as r
s=np.load(ROOT/'R66_CONTINUOUS_TE0_SOLVED.npz');
ro=s['sample_r'];zo=s['sample_z'];cell=s['sample_cell'];vol=s['sample_integral_volume'];E=s['e_phi_m0_nodes']
start=time.monotonic()
V=r.build_matrix(ro,zo,cell,source_nq=9,phi=160,duffy=11)
rho=r.einc(ro,zo)+V@E-r.basismat(ro,zo)@E
w=(r.BETA/r.DELTA)*(ro/r.A)**2
eta=float(np.sqrt(np.sum(vol*w*abs(rho)**2)/r.C))
prior=s['sample_residual'];
diff=float(np.sqrt(np.sum(vol*w*abs(rho-prior)**2)/r.C))
result={'diagnostic':True,'target_sample_count':len(ro),'source_quadrature_nq':9,'phi_midpoints':160,'self_duffy_nq':11,'weighted_residual_diagnostic_V_per_m':eta,'weighted_sampled_quadrature_change_V_per_m':diff,'elapsed_s':time.monotonic()-start,'rigorous_interval_enclosure':False}
(ROOT/'R66_TE0_INDEPENDENT_QUADRATURE_RECHECK.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))

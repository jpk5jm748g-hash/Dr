#!/usr/bin/env python3
"""Direct (matrix-free) TE0 holdout for saved spectral coefficients.
No singular-node coincidence if src even and target odd; diagnostic only.
"""
import os,sys,json,time,hashlib,argparse
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'R74_EXTENSION'))
from r74_m0_refinement import AxisRegularSpectralBasis,apply_green,chi,inc,C,BETA,DELTA,A
pa=argparse.ArgumentParser()
pa.add_argument('--nr',type=int,default=18);pa.add_argument('--nz',type=int,default=12)
pa.add_argument('--src',type=int,default=6);pa.add_argument('--phi',type=int,default=256);pa.add_argument('--obs',type=int,default=3)
x=pa.parse_args()
F=P/'R74_EXTENSION'/f'R74_TE0_{x.nr}x{x.nz}_SOLUTION.npz'
coef=np.load(F)['E_phi'].ravel();b=AxisRegularSpectralBasis(x.nr,x.nz)
t=time.monotonic()
r,z,vol=b.samples(x.obs)
rs,zs,srcvol=b.samples(x.src)
sval=b.evaluate(rs,zs)@coef
pval=srcvol*chi(rs)*sval
val=apply_green(r,z,rs,zs,pval,nphi=x.phi)
tval=b.evaluate(r,z)@coef
wt=np.sqrt((BETA/DELTA)*(r/A)**2*2*np.pi*vol/C)
res=(tval-inc(r,z)-val)*wt
out={'method':'matrix-free direct outgoing TE0 Maxwell Green integral with tensor Gauss radial/axial and midpoint azimuth; diagnostic, no continuum interval enclosure',
'nr':x.nr,'nz':x.nz,'n_unknown':len(coef),'q_obs':x.obs,'q_src':x.src,'phi_N':x.phi,'num_obs':len(r),'num_src':len(rs),'no_exact_gauss_collision':bool(x.obs%2!=1 or x.src%2!=1),
'weighted_l2_residual_V_m':float(np.linalg.norm(res)),'weighted_max_sample_V_m':float(np.max(abs(res))),
'runtime_s':round(time.monotonic()-t,2),'field_sha256':hashlib.sha256(F.read_bytes()).hexdigest()}
if x.obs%2:
 idx=np.arange(x.nr*x.nz)*x.obs*x.obs+(x.obs//2)*x.obs+(x.obs//2)
 out['weighted_center_l2_residual']=float(np.linalg.norm(res[idx]))
 out['weighted_center_max_residual']=float(np.max(abs(res[idx])))
filename=P/f'R75_TE0_{x.nr}x{x.nz}_DIRECT_Q{x.obs}_Q{x.src}_PHI{x.phi}.json'
filename.write_text(json.dumps(out,indent=2)+'\n')
print('RESULT',json.dumps(out,indent=2),flush=True)

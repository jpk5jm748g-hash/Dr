#!/usr/bin/env python3
"""R75 independent TE0 holdout without exact source/target Gauss-node coincidence.
Diagnostic nonrigorous only; no full continuum interval upper.
"""
import os,sys,time,hashlib,json,argparse
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'R74_EXTENSION'))
from r74_m0_refinement import AxisRegularSpectralBasis,make_matrix
parser=argparse.ArgumentParser()
parser.add_argument('--src',type=int,default=6)
parser.add_argument('--phi',type=int,default=256)
parser.add_argument('--out',type=int,default=3)
a=parser.parse_args()
S=P/'R74_EXTENSION'/'R74_TE0_14x10_SOLUTION.npz'
coeff=np.load(S)['E_phi'].ravel()
b=AxisRegularSpectralBasis(14,10)
t=time.monotonic()
F,V,f,wt,(r,z)=make_matrix(b,a.out,a.src,a.phi)
res=((F-V)@coeff-f)*wt
ans={'quadrature_target_gauss_per_cell':a.out,'quadrature_source_gauss_per_cell':a.src,'quadrature_azimuthal_midpoint_n':a.phi,'total_points':len(res),'weighted_residual_l2_V_m':float(np.linalg.norm(res)),
'weighted_residual_max_sample':float(np.max(abs(res))), 'weighted_residual_l2_center':None,
 'no_Gauss_source_target_coincident_nodes':not (a.out%2==1 and a.src%2==1),
 'elapsed_s':round(time.monotonic()-t,3),'field_sha256':hashlib.sha256(S.read_bytes()).hexdigest(),'rigorous_continuum_upper':False}
if a.out%2:
 idx=np.arange(140)*a.out*a.out+(a.out//2)*a.out+(a.out//2)
 ans['weighted_residual_l2_center']=float(np.linalg.norm(res[idx]))
 ans['weighted_residual_max_center']=float(np.max(abs(res[idx])))
 ans['weighted_residual_center_median']=float(np.median(abs(res[idx])))
name=f'R75_NONCOLLIDING_HOLDOUT_Q{a.out}_{a.src}_PHI{a.phi}.json'
(P/name).write_text(json.dumps(ans,indent=2)+'\n')
print('RESULT',json.dumps(ans,indent=2),flush=True)

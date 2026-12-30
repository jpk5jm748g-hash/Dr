#!/usr/bin/env python3
"""Finite-quadrature sensitivity check for the R67 m=0 320-point fit matrix.
NEITHER an interval quadrature certification nor a continuum lower bound.
"""
from pathlib import Path
import numpy as np, json, time
from scipy.linalg import lstsq, svdvals
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,BETA,DELTA,A,C
from r67_least_squares_refine import quadrature_samples
R=Path(__file__).resolve().parent
T=time.time();p=Problem();rr,zz,vol=quadrature_samples(p,2);ns=len(rr)
B=p.basis(rr,zz); bs=np.zeros((3*ns,3*p.n),complex)
for k in range(3):bs[k*ns:(k+1)*ns,k*p.n:(k+1)*p.n]=B
sw=np.tile(np.sqrt((BETA/DELTA)*(rr/A)**2*vol/C),3)
D=np.load(R/'R68_M0_WEIGHTED_COLLOCATION_EXACT_BINARY64_INPUT.npz');M6=D['M'];f=D['f'];u6=D['u']
q=7;phi=224
V=make_operator(p,rr,zz,q=q,phi=phi,modes=[0],log_every=80)
M7=(bs-V[0])*sw[:,None]
u7,_,rank,_=lstsq(M7,f,lapack_driver='gelsy')
min6=float(np.linalg.norm(M6@u6-f));min7=float(np.linalg.norm(M7@u7-f))
transfer_6_to_7=float(np.linalg.norm(M7@u6-f));transfer_7_to_6=float(np.linalg.norm(M6@u7-f))
dmat=M7-M6
res={'mode':0,'fixed_grid':'10x8 global cubic in r,z','weighted_fit_points':320,'columns':240,
 'quadrature_6':[6,192],'quadrature_7':[q,phi],
 'minimum_q6_matrix':min6,'minimum_q7_matrix':min7,
 'q6_optimized_coefficients_evaluated_q7':transfer_6_to_7,'q7_optimized_coefficients_evaluated_q6':transfer_7_to_6,
 'matrix_difference_F_norm':float(np.linalg.norm(dmat)),
 'matrix_diff_2_norm_numerical':float(svdvals(dmat)[0]),
 'matrix_q6_2_norm_numerical':float(svdvals(M6)[0]),
 'matrix_q7_min_singular_numerical':float(svdvals(M7)[-1]),
 'only_numerical_no_interval':True,'duration_s':time.time()-T}
(R/'R68_QUADRATURE_SENSITIVITY.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2),flush=True)

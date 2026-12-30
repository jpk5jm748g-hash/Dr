#!/usr/bin/env python3
"""Independent physical TE0 residual diagnostic with DIFFERENT source and target quadrature;
not interval validation. Reads frozen 14x10 high-q spectral coefficient array."""
import json,time,hashlib
from pathlib import Path
import numpy as np
from r74_m0_refinement import AxisRegularSpectralBasis,make_matrix
W=Path(__file__).resolve().parent
src=W/'R74_TE0_14x10_SOLUTION.npz'
a=np.load(src)
b=AxisRegularSpectralBasis(14,10)
assert np.array_equal(a['r_nodes'],b.rn)
coeff=a['E_phi'].ravel()
t=time.time()
F,V,rhs,wt,obs=make_matrix(b,nobs=3,nsrc=5,nphi=192)
r=np.linalg.norm(((F-V)@coeff-rhs)*wt)
out={'scope':'independent holdout residual for saved 14x10 spectral TE0; Gaussian target 3x3 and source 5x5; azimuth 192 midpoints',
     'array_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
     'residual_diagnostic_V_per_m':float(r),'number_holdout':len(rhs),'no_certified_continuum_upper':True,'elapsed_s':round(time.time()-t,2)}
(W/'R74_TE0_14x10_HIGHQ_HOLDOUT.json').write_text(json.dumps(out,indent=2)+'\n')
print('R74 independent holdout diagnostic',r,'sec',time.time()-t)

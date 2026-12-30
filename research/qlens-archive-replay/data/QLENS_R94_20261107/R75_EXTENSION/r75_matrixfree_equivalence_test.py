import os,sys,json
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P/'R74_EXTENSION'))
from r74_m0_refinement import AxisRegularSpectralBasis,make_matrix,apply_green,chi
b=AxisRegularSpectralBasis(14,10)
c=np.load(P/'R74_EXTENSION/R74_TE0_14x10_SOLUTION.npz')['E_phi'].ravel()
B,V,inc,wt,(r,z)=make_matrix(b,nobs=1,nsrc=2,nphi=32)
sr,sz,sv=b.samples(2)
value=apply_green(r,z,sr,sz,sv*chi(sr)*(b.evaluate(sr,sz)@c),nphi=32)
diff=np.max(np.abs(V@c-value))
assert diff<1e-11
out={'exact_same_tensor_product_kernels':True,'test_nobs_per_cell':1,'source_gauss_per_cell':2,'phi':32,'max_absolute_difference_V_m':float(diff),'acceptance_bound':1e-11}
(P/'R75_DIRECT_MATRIX_EQUIVALENCE.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))

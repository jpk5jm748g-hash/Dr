#!/usr/bin/env python3
"""Generate dyadic rational dual witness for *discrete quadrature matrix* only.

This is NOT a continuum Maxwell certificate: no quadrature error is bounded.
"""
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parent
I=np.load(R/'R68_M0_WEIGHTED_COLLOCATION_EXACT_BINARY64_INPUT.npz')
M=I['M']; f=I['f']; y=I['d']
print('shape', M.shape, 'y', np.linalg.norm(y),flush=True)
L=np.linalg.pinv(M,rcond=1e-12)
sc={'m':30, 'l':13,'f':30,'y':40}
N={}
for n,z in [('M',M),('L',L),('f',f),('y',y)]:
 q=1<<sc[n.lower()];
 for k,part in [('real',z.real),('imag',z.imag)]:
  arr=np.rint(part*q).astype(np.int64)
  assert np.all(np.abs(part*q - arr.astype(np.float64)) <= 0.5)
  N[n+'_'+k]=arr
N.update({k+'_qexponent':np.array(v) for k,v in sc.items()})
np.savez_compressed(R/'R68_DYADIC_DUAL_WITNESS.npz',**N)
print('made dyadic witness', (R/'R68_DYADIC_DUAL_WITNESS.npz').stat().st_size, 'bytes',flush=True)

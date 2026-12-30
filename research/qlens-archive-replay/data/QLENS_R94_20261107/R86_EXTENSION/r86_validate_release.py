#!/usr/bin/env python3
"""Fast independent manifest and structural validation for R86 physical field files."""
from pathlib import Path
import json
import numpy as np
p=Path(__file__).resolve().parent
with np.load(p/'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz') as z:
    orders=z['m_orders']
    assert np.array_equal(orders,np.arange(-12,14))
    f=np.stack([z['E_r'],z['E_phi'],z['E_z']],axis=1)
    assert f.shape==(26,3,120)
    assert np.isfinite(f).all()
    for m in range(1,13):
        i=int(np.where(orders==-m)[0][0]); j=int(np.where(orders==m)[0][0])
        assert np.array_equal(f[i],f[j]*np.array([-1,1,-1])[:,None])
    assert max(z['linear_relative_residual_nonnegative_modes'])<7e-16
with np.load(p/'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz') as z:
    assert np.array_equal(z['m_orders'],np.arange(-12,14))
    assert z['E_z'].shape==(26,120)
cert=json.loads((p/'R86_EXACT_HANDOFF_CERTIFICATE.json').read_text())
assert cert['exact_fraction_proof_passed']
assert cert['26mode_criterion_with_old_27mode_condition']=='FAIL'
assert cert['26mode_criterion_with_new_condition']=='PASS'
print('R86: PASS 26-order support, 26x3x120 shape, exact negative-order parity, finite fields, exact budget certificate')
print('Warning: PASS is structural + finite-algebraic only, not a rigorous continuum Maxwell error certificate')

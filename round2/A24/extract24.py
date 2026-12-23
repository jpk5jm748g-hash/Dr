"""A24: dump the frozen 52-rail core model constants (binary64 values used by the author's code) and references."""
import sys, json, os
src = sys.argv[1]; sys.path.insert(0, src)
os.environ.setdefault('MPLBACKEND', 'Agg')
import numpy as np
import r16_joint_vendor_copper_certificate as J
import r15_coax_tem as C
import r15_sparse_hybrid as R
import r17_hermite_passive_cert as CORE
import r19_design as D
def h(v): return float(v).hex()
ell = C.fit_l(.008, .04)
L, Cc = CORE.hermite_controls(np.ones(24))
out = dict(F0=h(J.F0), W0=h(J.W0), L_PAD=h(J.L_PAD), ell=h(ell), K=h(R.V.K), L=h(R.V.L), R1=h(R.V.R1), C1=h(R.V.C1), R2=h(R.V.R2),
           SIGMA=h(C.SIGMA), a=h(.008), b=h(.04), chip_L=[h(x) for x in L], chip_C=[h(x) for x in Cc],
           CHIP_IDS=J.CHIP_IDS, STUB_IDS=J.STUB_IDS,
           LIN_re=[[h(x.real) for x in r] for r in R.LIN], LIN_im=[[h(x.imag) for x in r] for r in R.LIN],
           B=[[h(x) for x in r] for r in R.B], TAP=[[h(x) for x in r] for r in R.TAP], CP=[h(x) for x in R.CP])
from scipy.constants import mu_0, epsilon_0
out['MU0'] = h(mu_0); out['EPS0'] = h(epsilon_0)
refs = []
for df in [-25.7, -12.5, -3.1, 0.0, 7.7, 12.5, 26.1]:
    f = J.F0 + df * 1e6; S = D.core_s(f)
    refs.append(dict(f=f, S11=[S[0, 0].real, S[0, 0].imag], S21=[S[1, 0].real, S[1, 0].imag]))
out['core_refs'] = refs
print('LIN', R.LIN.shape, 'B', R.B.shape, 'TAP', R.TAP.shape, 'CP', R.CP, 'ell', ell, 'L', L[:2], 'C', Cc[:2])
print('unique chip L', set(map(float, L)), 'unique C', set(map(float, Cc)))
json.dump(out, open(sys.argv[2], 'w'))

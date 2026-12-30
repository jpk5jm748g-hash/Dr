#!/usr/bin/env python3
"""R73 rigorous continuum residual UPPER bound for frozen R67 27-mode array.
Uses the R62 certified exact continuum B operator norm and EXACT dyadic spline Gram
integrals of all original modes; no collocation/heuristic Maxwell quadrature.
"""
import sys,json,time,hashlib
from fractions import Fraction as F
from pathlib import Path
from math import comb
import numpy as np
W=Path(__file__).resolve().parent
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE))
import r72_rational_optical_certificate as R
import r71_exact_exterior_static as T
A=F(1,40); H=F(1,200); L=2*H; DELTA=F(3,100)
D=np.load(BASE/'R70_FROZEN_R67_ALL_MODES.npz',allow_pickle=False)
S=np.load(BASE/'R70_FROZEN_R69_CARDINAL_SPLINES.npz',allow_pickle=False)
assert all(len(D[n])==14 for n in ('E_r','E_phi','E_z'))
assert np.array_equal(D['m_nonnegative'], np.arange(14))
LS=np.load(BASE/'R67_LEAST_SQUARES_ALL_MODES_SOLVED.npz',allow_pickle=False)
assert all(np.array_equal(D[name],LS[name]) for name in ('E_r','E_phi','E_z','m_nonnegative'))
print('freezing sources')
start=time.time()
for nm in ['R70_FROZEN_R67_ALL_MODES.npz','R70_FROZEN_R69_CARDINAL_SPLINES.npz']:
 p=BASE/nm;print(nm, hashlib.sha256(p.read_bytes()).hexdigest())
print('computing exact rational spline gram')
g_r=R.exact_gram(S['r_knots'],S['r_card_coeff'],F(0),A,3)
g_z=R.exact_gram(S['z_knots'],S['z_card_coeff'],-H,H,0)
print('gram done')
Cdat={}; TT=F(0)
for m in range(14):
 acc=F(0)
 for component in ('E_r','E_phi','E_z'):
  e=D[component][m].reshape((10,8))
  # exact dyadic rational complex values
  er=np.empty((10,8),dtype=object); ei=np.empty((10,8),dtype=object)
  for ix in range(10):
   for iz in range(8):
    er[ix,iz]=F.from_float(float(e[ix,iz].real))
    ei[ix,iz]=F.from_float(float(e[ix,iz].imag))
  # bilinear tensor Gram over r,z
  subtotal=F(0)
  for i in range(10):
   for k in range(10):
    rr=F(0)
    for j in range(8):
     for l in range(8):
      rr+=g_z[j][l]*(er[i,j]*er[k,l]+ei[i,j]*ei[k,l])
    subtotal+=g_r[i][k]*rr
  assert subtotal>=0
  acc+=subtotal
 Cdat[m]=acc
 TT+=(2 if m else 1)*acc
 print('m',m,'integral',float(acc),'seconds',round(time.time()-start,2) if 'start' in globals() else 0,flush=True)
# normalize according to normalized r^2 weight w/wmax=(r/a)^2
M=4*TT/(A**4*L)
assert F(1058919786186046,10**15) < M < F(1058919786186047,10**15)
print('M=',float(M),'num_bits',M.numerator.bit_length(),'den_bits',M.denominator.bit_length())
# operator B norm strict <591; \\chi/w=-delta/(1+i delta).
# bound eta <= ||sqrt(w) E_inc||/sqrt(C) + ||B|| ||q||/sqrt(C)
#  = 1 + 591 delta /sqrt(1+delta^2) sqrt(M)
# take ceiling exact integer to make a simple closed rational number. Can show <1+591 delta sqrt(M)
coeff=591*DELTA
for U in [F(j,1000) for j in range(1001,30000)]:
 if (U-1)**2*(1+DELTA**2) > coeff**2*M:
  FINAL=U; break
else:raise RuntimeError('upper not found')
print('strict validated eta <',str(FINAL),'float',float(FINAL))
# also usable analytic certificate for norm using rough factor
proof=(FINAL-1)**2*(1+DELTA**2)-coeff**2*M
assert proof>0
out={'scope':'Saved frozen 27-mode R67 electric field; continuum Maxwell constitutive residual; exact operator bound R62','frozen_input_sha256':{nm:hashlib.sha256((BASE/nm).read_bytes()).hexdigest() for nm in ['R70_FROZEN_R67_ALL_MODES.npz','R70_FROZEN_R69_CARDINAL_SPLINES.npz']}, 'frozen_R67_least_squares_array_exact_match':True, 'frozen_R67_least_squares_sha256':hashlib.sha256((BASE/'R67_LEAST_SQUARES_ALL_MODES_SOLVED.npz').read_bytes()).hexdigest(), 'weighted_norm_square_normalized_M':str(M),'M_decimal_only_display':float(M),'mode_integrals_decimal_display':{str(m):float(v) for m,v in Cdat.items()},'delta':'3/100','operator_norm_upper':591,'alpha_abs_squared':'9/10009','strict_upper_target_V_per_m':str(FINAL),'independently_checkable_strict_rational_gap':str(proof),'eta_upper_estimated_from_operator_without_rounding':1+591*float(DELTA)/(1+float(DELTA)**2)**0.5*float(M)**0.5,'exact_formula':'eta < 1 + 591*delta/sqrt(1+delta^2)*sqrt(M), M=(4/(a^4 L))*sum_m integral r^3 |E_m|^2 dr dz','status':'global upper certificate CLOSED for stated large epsilon; eta<1.3e-5 REFUTED by R72 lower bound'}
(W/'R73_GLOBAL_UPPER_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
print('wrote', W/'R73_GLOBAL_UPPER_CERTIFICATE.json')

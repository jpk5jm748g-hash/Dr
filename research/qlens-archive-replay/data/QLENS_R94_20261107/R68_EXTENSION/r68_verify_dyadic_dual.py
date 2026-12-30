#!/usr/bin/env python3
"""Independently check exact-integer Q-LENS R68 *DISCRETE-MATRIX* certificate.

Input R68_DYADIC_DUAL_WITNESS.npz: quantized M, left inverse L,
right hand side f and approximate dual y, all Gaussian-quadrature data.

Quantization-error bounds when referencing R68-frozen binary64 M,f,y
use the fact that rounding x*2**p is mathematically nearest when the input
is an IEEE-754 binary64 number: power-of-two scaling is exact for normal
numbers; all entries here have finite normal binary64 values. NO statement
about physically exact Maxwell integrals is made.
"""
from pathlib import Path
import json,math,hashlib
import numpy as np
R=Path(__file__).resolve().parent
D=np.load(R/'R68_DYADIC_DUAL_WITNESS.npz')
X={k:D[k] for k in ['M_real','M_imag','L_real','L_imag','f_real','f_imag','y_real','y_imag']}
MR,MI,LR,LI,fR,fI,yR,yI=[X[k] for k in ['M_real','M_imag','L_real','L_imag','f_real','f_imag','y_real','y_imag']]
Qm=1<<int(D['m_qexponent']);Ql=1<<int(D['l_qexponent']);Qf=1<<int(D['f_qexponent']);Qy=1<<int(D['y_qexponent'])
assert MR.shape==(960,240) and LR.shape==(240,960) and fR.shape==(960,) and yR.shape==(960,)
# Provenance handoff: compare each quantized entry to the R68-frozen R67-code-generated
# binary64 numerical matrix/rhs and dyadic dual. This is exact because a power-of-two
# multiply is exact for all normal finite input values; np.rint rounds to nearest.
O=np.load(R/'R68_M0_WEIGHTED_COLLOCATION_EXACT_BINARY64_INPUT.npz')
for name,base,scale in [('M',O['M'],Qm),('f',O['f'],Qf),('y',O['d'],Qy)]:
 for part in ['real','imag']:
  a=getattr(base,part)
  assert np.isfinite(a).all()
  assert np.array_equal(np.rint(a*scale).astype(np.int64),X[name+'_'+part]), 'quantization provenance mismatch '+name+'_'+part
# R67 recipe consistency: the row-weighted incident RHS is stored unchanged.
assert O['M'].shape==(960,240) and O['f'].shape==(960,) and O['d'].shape==(960,)
# Exact int64 dot products: the ABSOLUTE sum of each product is proven to be
# less than 2**61, so signed int64 partial sums cannot overflow, regardless of
# the multiplication accumulation order.
max_abs_M=max(np.abs(MR).max(),np.abs(MI).max())
max_row_L=max(int(np.max(np.sum(np.abs(LR),axis=1,dtype=np.int64))),int(np.max(np.sum(np.abs(LI),axis=1,dtype=np.int64))))
assert 2*int(max_abs_M)*int(max_row_L) <2**61, (max_abs_M,max_row_L)
ERe=(LR@MR)-(LI@MI)
EIm=(LR@MI)+(LI@MR)
ERe=(Ql*Qm)*np.eye(240,dtype=np.int64)-ERe
EIm=-EIm
# Exact arbitrary-integer squares avoid int64 overflow.
def exact_squares(*array):
 return sum(int(x)*int(x) for A in array for x in A.flat)
E2=exact_squares(ERe,EIm)
L2=exact_squares(LR,LI)
M2=exact_squares(MR,MI)
f2=exact_squares(fR,fI)
y2=exact_squares(yR,yI)
assert 100*E2<(Ql*Qm)**2, '||I-LqMq||F >=0.1'
assert L2 < (2100*Ql)**2
assert M2 < (3*Qm)**2
assert f2*100**2<(26*Qf)**2
assert y2*100_000**2<(118*Qy)**2
# Rigorous quantization perturbation checks based solely on number of entries:
# ||M-Mq||F <= sqrt(n_entries/2)/Qm <4e-7
# ||f-fq||2 <=sqrt(n/2)/Qf <3e-8
# ||y-yq||2 <=sqrt(n/2)/Qy <3e-11
assert (960*240)*(10**7)**2 < 2 * (4*Qm)**2, 'dM should be <4e-7' # WARNING algebra checked below
# better explicit square bounds (eps=A/B): n/(2Q^2) < A^2/B^2
assert 960*240*10**14 <2*(4**2)*Qm**2 # dM <4/10^7
assert 960*10**16 <2*(3**2)*Qf**2 # df <3/10^8
assert 960*10**22 <2*(3**2)*Qy**2 # dy <3/10^11
# Since (1-.1)/2100-4e-7 >4e-4, sigma_min(original binary64 M)>4e-4.
# More explicitly 9/21000 - 4/10^7 >4/10^4.
from fractions import Fraction
s0=Fraction(9,21000)-Fraction(4,10**7)
assert s0>Fraction(4,10**4)
# Compute dual moment with exact integer arithmetic.
# y^* f : Re=sum(yR fR+yI fI), Im=sum(yR fI-yI fR)
pair_re=sum(int(a)*int(b)+int(c)*int(d) for a,b,c,d in zip(yR,fR,yI,fI))
pair_im=sum(int(a)*int(b)-int(c)*int(d) for a,b,c,d in zip(yR,fI,yI,fR))
# Re(yq^*fq) abs >1.35e-6 = 135/1e8.
assert abs(pair_re)*10**8>135*Qy*Qf, 'dual nonzero moment fails'
# y matrix residual Mq^* yq exactly (Python arbitrary-precision dot-products)
N=MR.shape[1]
gR=[];gI=[]
for j in range(N):
 re=0;im=0
 for a,b,c,d in zip(MR[:,j],MI[:,j],yR,yI):
  ar,ai,yr,yi=int(a),int(b),int(c),int(d)
  re+=ar*yr+ai*yi
  im+=ar*yi-ai*yr
 gR.append(re);gI.append(im)
g2=sum(a*a+b*b for a,b in zip(gR,gI))
# ||Mq^* yq|| < 4e-10
assert g2*10**20 < 16*(Qm*Qy)**2, 'dual normal residual too large'
# Original IEEE binary64 M, y perturbation yields
# ||M^* y|| < 4e-10 +4e-7 * .00118 + 3 *3e-11 +4e-7*3e-11
# < 1e-9. (check as fractions)
bound_mty=Fraction(4,10**10)+Fraction(4,10**7)*Fraction(118,10**5)+3*Fraction(3,10**11)+Fraction(4,10**7)*Fraction(3,10**11)
assert bound_mty<Fraction(1,10**9), bound_mty
# |y^* f| >1.35e-6 -(||yq||*||f-fq|| +||fq||*||y-yq||+cross)
lower_yf=Fraction(135,10**8)-Fraction(118,10**5)*Fraction(3,10**8)-Fraction(26,100)*Fraction(3,10**11)-Fraction(3,10**8)*Fraction(3,10**11)
# ||f||<.26+3e-8, ||y||<.00118+3e-11; smin M>.0004
lower_r=(lower_yf-Fraction(1,10**9)*(Fraction(26,100)+Fraction(3,10**8))/Fraction(4,10**4))/(Fraction(118,10**5)+Fraction(3,10**11))
assert lower_r > Fraction(5,10**4), 'failed 0.0005 bound'
# Note lower_r is a conservative rational guaranteed lower bound, not optimal.
show={
 'title':'Exact integer dual certificate: fixed R67 quadrature-matrix m=0 subspace',
 'scope':'Dyadic data and R68-frozen R67-code-generated IEEE binary64 matrix only; NOT the continuum Maxwell operator',
 'source':'R68_DYADIC_DUAL_WITNESS.npz',
 'matrix_rows':960,'complex_unknowns':240,
 'quantized_matrix_exponent':30,'quantized_left_inverse_exponent':13,
 'quantized_rhs_exponent':30,'quantized_dual_exponent':40,
 'verified':{
   'I_minus_LM_F_under_0p1':True,
   'L_F_under_2100':True,
   'M_F_under_3':True,
   'f_norm_under_0p26':True,
   'y_norm_under_0p00118':True,
   'original_binary64_M_smin_above_0p0004':True,
   'dual_real_moment_abs_above_1p35e_minus6':True,
   'quantized_dual_normal_norm_below_4e_minus10':True,
   'original_binary64_dual_normal_norm_below_1e_minus9':True,
   'EVERY_coefficient_vector_discrete_residual_above_0p0005_V_per_m':True
 },
 'bounded_quantities':{
   'I_minus_LM_F':float(math.sqrt(E2)/(Ql*Qm)),
   'L_F':float(math.sqrt(L2)/Ql),
   'M_F':float(math.sqrt(M2)/Qm),
   'y_norm':float(math.sqrt(y2)/Qy),
   'f_norm':float(math.sqrt(f2)/Qf),
   'real_dual_rhs':float(pair_re/(Qy*Qf)),
   'MqH_yq_norm':float(math.sqrt(g2)/(Qm*Qy)),
   'strict_proved_min_discrete_residual_gt_V_per_m':0.0005,
   'conservative_derived_analytic_bound_V_per_m':float(lower_r),
   'target_V_per_m':1e-5,
   'ratio_min_over_target_gt':50
 },
 'scope_exclusion':'not validated singular quadrature or continuum integral, and hence no analytic lower bound on continuum residual',
 'integer_dot_overflow_precluded':True,
 'provenance_stored_binary64_quantization_exact':True
}
out=R/'R68_DISCRETE_DUAL_CERTIFICATE.json'
out.write_text(json.dumps(show,indent=2)+'\n')
print(json.dumps(show,indent=2),flush=True)

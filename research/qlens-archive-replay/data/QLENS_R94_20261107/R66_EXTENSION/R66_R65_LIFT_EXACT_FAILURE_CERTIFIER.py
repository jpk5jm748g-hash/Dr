#!/usr/bin/env python3
"""Exact rational certificate of global weighted Maxwell residual lower bound.

Original R65 axis lift of saved R64 80-cell m=0 toroidal Nyström array.
Only rational comparisons on the exact binary64 stored array; no quadrature
and no assumption that an approximate matrix inverse is an exact Maxwell field.
"""
from fractions import Fraction as F
from pathlib import Path
import json,hashlib
import numpy as np
ROOT=Path(__file__).resolve().parent
BASE=ROOT/'src' if (ROOT/'src'/'R64_EXTENSION').is_dir() else ROOT.parent
DATA=BASE/'R64_EXTENSION'/'R64_TE0_HIGH_ORDER_SOLUTION.npz'

def fraction_float(x):return F.from_float(float(x))
def sqabs_complex(z):
    return fraction_float(np.real(z))**2 + fraction_float(np.imag(z))**2

def cabs2(re,im):return re*re+im*im

def main():
    z=np.load(DATA)
    p=z['p_phi0'].reshape(10,8)
    r=z['r'].reshape(10,8)
    rhi=z['rhi'].reshape(10,8)
    a=F(1,40); length=F(1,100); delta=F(3,100); beta=F(1,2)
    k_bound=F(629); d_bound=F(13,250) # 0.052 m > sqrt((2a)^2+L^2)
    assert d_bound*d_bound > (2*a)**2+length**2
    pmax_bound=F(1,4)
    # At every source point r_i the material-factor lift is p_i (r/r_i)^2.
    for ix in range(10):
        for jx in range(8):
            ri=fraction_float(r[ix,jx]);radhi=fraction_float(rhi[ix,jx]);
            assert ri>0 and radhi>ri
            # upper bound of the exact component squared: |p|^2 (r_high/r_center)^4
            assert sqabs_complex(p[ix,jx])*(radhi/ri)**4 < pmax_bound**2, (ix,jx)
    # An internal z-cell interface at i=3, j=6/7, where Psharp/chi has a sharp jump.
    ix=3;jx=6
    ri=fraction_float(r[ix,jx]); assert ri==fraction_float(r[ix,jx+1])
    # Exactly 1/chi(ri) = -(1+i*delta)/(beta*(ri/a)^2).
    qscale= -1/(beta*(ri/a)**2)
    dp=p[ix,jx+1]-p[ix,jx]
    dre=fraction_float(float(np.real(p[ix,jx+1])))-fraction_float(float(np.real(p[ix,jx])))
    dim=fraction_float(float(np.imag(p[ix,jx+1])))-fraction_float(float(np.imag(p[ix,jx])))
    jump_sq=qscale*qscale*cabs2(dre-delta*dim,dim+delta*dre)
    jump_low=F(11,25) # 0.44 V/m, exact strict comparison
    assert jump_sq>jump_low**2, float(jump_sq)
    # Since div Psharp=0, Maxwell volume = k^2 G_k * Psharp.
    # Fundamental theorem + radial Coulomb derivative bound:
    # |d_z(Einc_0 + k^2 G*Psharp)| <= k+k^2 Pmax (k d^2/2 + d).
    lip_upper_expr=k_bound+k_bound**2*pmax_bound*(k_bound*d_bound**2/2+d_bound)
    lip_ceiling=F(100000)
    assert lip_upper_expr<lip_ceiling
    # Select rational inner subannulus entirely inside first tested ring i=3,
    # to avoid binary64 endpoint ambiguity in the original npz mesh.
    ra=F(19,2500)  # .0076
    rb=F(99,10000) # .0099
    assert fraction_float(z['rlo'].reshape(10,8)[ix,jx])<ra
    assert rb<fraction_float(rhi[ix,jx])
    zhi=fraction_float(z['zhi'].reshape(10,8)[ix,jx])
    zlo_next=fraction_float(z['zlo'].reshape(10,8)[ix,jx+1]);
    assert zhi==zlo_next
    h=F(1,1000000) # 1 micrometer on either side of axial interface
    assert h < zhi-fraction_float(z['zlo'].reshape(10,8)[ix,jx])
    assert h < fraction_float(z['zhi'].reshape(10,8)[ix,jx+1])-zhi
    gap=jump_low-2*lip_ceiling*h
    assert gap>0
    # For each fixed r,phi, vector rho+-rho- = (smooth F+ - F-) - (q+ -q-)
    # and |rho+|^2+|rho-|^2 >= gap^2/2.
    # C = ∫_D w dV, w=(beta/delta)(r/a)^2.
    radial_fraction=(rb/a)**4-(ra/a)**4
    eta_sq_lower=h/(2*length)*gap*gap*radial_fraction
    eta_lower_rounded=F(2,10000) # 2e-4 V/m
    assert eta_sq_lower > eta_lower_rounded**2
    assert eta_lower_rounded>F(1,100000)
    result={
      'data':DATA.name,
      'source_npz_sha256':hashlib.sha256(DATA.read_bytes()).hexdigest(),
      'status':'CERTIFIED STRICT LOWER BOUND; R65 LIFT CANNOT PASS 1e-5 V/m TARGET',
      'mode':'m=0 toroidal (full-wave residual >= this retained-mode residual)',
      'tested_cells':{'radial_index_0_based':ix,'axial_indices_0_based':[jx,jx+1]},
      'exact_dyadic_p_j':{'re':repr(fraction_float(np.real(p[ix,jx]))),'im':repr(fraction_float(np.imag(p[ix,jx])))},
      'exact_dyadic_p_jplus1':{'re':repr(fraction_float(np.real(p[ix,jx+1]))),'im':repr(fraction_float(np.imag(p[ix,jx+1])))},
      'jump_sq_exact_gt_0p44_squared':True,
      'jump_numerical_magnitude_in_V_per_m':float(jump_sq)**.5,
      'p_sharp_sup_norm_strict_lt_V_per_m':0.25,
      'maxwell_smooth_part_z_lipschitz_upper_expr':float(lip_upper_expr),
      'maxwell_smooth_part_z_lipschitz_strict_lt':100000,
      'tested_radial_interval_m':[float(ra),float(rb)],
      'tested_axial_halfwidth_m':float(h),
      'exact_proof_eta_sq_lower_gt':repr(eta_sq_lower),
      'numerical_eta_lower_from_exact_rational':float(eta_sq_lower)**.5,
      'certified_eta_strict_gt_V_per_m':float(eta_lower_rounded),
      'target_V_per_m':1e-5,
      'all_80_stored_cell_coefficients_exactly_checked_for_Psharp_sup_bound':True,
      'physical_assumptions':['original finite curved-cylinder geometry and chi(r)',
         'Psharp/chi exactly constant on each source cell',
         'outgoing free-space Helmholtz Green scalar on divergence-free m0 sector'],
      'scope':'R65 axis-admissible lift of existing R64 numeric coefficients only, not arbitrary smooth discretization or exact continuum solution'
    }
    (ROOT/'R66_EXACT_LOWER_BOUND_CERTIFICATE.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k in ['status','jump_numerical_magnitude_in_V_per_m','maxwell_smooth_part_z_lipschitz_upper_expr','numerical_eta_lower_from_exact_rational','certified_eta_strict_gt_V_per_m','tested_radial_interval_m']},indent=2))
if __name__=='__main__':main()

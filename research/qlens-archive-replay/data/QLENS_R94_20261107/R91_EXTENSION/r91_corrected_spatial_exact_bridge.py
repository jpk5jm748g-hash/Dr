#!/usr/bin/env python3
"""R91 certificate for an exact operator-CORRECTED field anchored to the NEW
saved 16x12 binary64 Maxwell grid. The corrected field is EXACT CONTINUUM
OPERATOR-VALUED; the correction is not numerically evaluated on a grid.

New result: safe universal full L2 bound for the saved cubic spline lift
computed solely with exactly frozen binary64 polynomial cardinal bounds.
Together with R57/R62 operator bound, this certifies a FINITE correction
polynomial with residual < target, *without* assuming Green quadrature accuracy.
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import math,hashlib,json,sys
sys.set_int_max_str_digits(0)
import numpy as np
BASE=Path(__file__).resolve().parent
A=F(1,40);L=F(1,100);DE=F(3,100);M=F(295027,500)
G=(M-1)/(M+1)
D=BASE/'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz'
B=BASE/'R91_ADAPTIVE_EXACT_OPERATOR_CERTIFICATE.json'

def frac(x):return F.from_float(float(x))

def cardinal_sup_bound(coeffs,knots,start,end):
    """Upper bound on sum_i |card_i(x)| for all x in the physical domain.
    Frozen SciPy not-a-knot PPoly uses knots as anchors, extrapolated first or
    last segment. Exact rational polynomials in exact binary64 knot coordinates.
    Bound each segment sum_i |sum_{d=0}^3 c_{d,k,i}(x-anchor)^d|
    by sum_i sum_{d=0}^3 |c| max|x-anchor|^d.
    """
    n=len(knots)
    assert coeffs.shape==(4,n-1,n)
    knots=[frac(x) for x in knots]
    breakpoints=[start]+knots+[end]
    bounds=[]
    for s in range(n+1):
        xlo,xhi=breakpoints[s:s+2]
        assert xhi>xlo
        seg=max(0,min(n-2,s-1))
        anchor=knots[seg]
        h=max(abs(xlo-anchor),abs(xhi-anchor))
        sup=F(0)
        for i in range(n):
            sup += sum((abs(frac(coeffs[3-d,seg,i]))*h**d for d in range(4)),F(0))
        bounds.append(sup)
    return max(bounds),bounds

def main():
    data=np.load(D)
    assert np.array_equal(data['m_orders'],np.arange(-12,14))
    assert len(data['radius_nodes_m'])==16 and len(data['z_nodes_m'])==12
    frozen=BASE/'R91_FROZEN_16x12_CARDINAL_BINARY64.npz'
    f=np.load(frozen)
    assert np.array_equal(data['radius_nodes_m'],f['radius_nodes_m'])
    assert np.array_equal(data['z_nodes_m'],f['z_nodes_m'])
    assert np.array_equal(f['radius_nodes_m'],f['rcard_x']) and np.array_equal(f['z_nodes_m'],f['zcard_x'])
    sr,rs=cardinal_sup_bound(f['rcard_c'],f['radius_nodes_m'],F(0),A)
    sz,zs=cardinal_sup_bound(f['zcard_c'],f['z_nodes_m'],-L/2,L/2)
    assert sr>1 and sz>1
    assert sr<F(20856406,10**6) and sz<F(20856210,10**6)
    # Sum of squared L-infinity modal amplitude bounds (E components):
    coef_sq=F(0); maxim=F(0)
    for fld in ('E_r','E_phi','E_z'):
        a=data[fld]
        assert a.shape==(26,16,12)
        for m in range(26):
            coarse=max((abs(frac(v.real))+abs(frac(v.imag)) for v in a[m].ravel()))
            coef_sq+=coarse*coarse
            maxim=max(maxim,coarse)
    # Exact Q_h = chi E_h /sqrt(w), so |Q_h|^2 = Im chi |E_h|^2.
    # Im chi = (beta*delta/(1+delta^2))(r/a)^2.
    # C/(pi*a^2*L) = beta/(2*delta).
    # Thus ||Q_h||^2 / C <= (2 delta^2/(1+delta^2))*(sr*sz)^2 * sum_{m,vector}|coef|_1^2.
    assert coef_sq<F(6695573,10**6)
    qnorm_sq=F(2)*DE*DE/(1+DE*DE)*(sr*sz)**2 * coef_sq
    upper_sqrt=F(math.ceil(math.sqrt(float(qnorm_sq))*1_000_000)+1,1_000_000)
    assert upper_sqrt*upper_sqrt>qnorm_sq
    # Exact operator norm bound gives R0 <= 1 + M ||Q_h|| /sqrt C.
    R0=1+M*upper_sqrt
    assert R0<F(28165456,1000)
    cert=json.loads(B.read_text())
    from math import log
    # Import exact Bessel energy bound ratios from archived certificate, no floating proof.
    upper_energies={int(j):F(int(v[0]),int(v[1])) for j,v in cert['all_bessel_integral_upper_exact_fraction'].items()}
    cap=F(1887,800)
    t15=(2*cap**30/F(factorial(15)**2*17))/(1-cap*cap/F(16**2))
    theta=upper_energies[12]/2+upper_energies[13]+F(3,2)*upper_energies[14]+2*t15
    eps=F(13,10**6)
    assert eps*eps>theta
    # A single exact correction polynomial index n for the full 26-mode projected defect.
    n=max(1,int(log(float((eps*eps-theta)/(4*R0*R0)))/(2*log(float(G)))))
    while theta+4*R0*R0*G**(2*n)>=eps*eps:n+=1
    while n>1 and theta+4*R0*R0*G**(2*(n-1))<eps*eps:n-=1
    assert theta+4*R0*R0*G**(2*n)<eps*eps
    assert theta+4*R0*R0*G**(2*(n-1))>=eps*eps
    # For stronger margin choose +100; exact verdict below.
    n_safe=n+100
    upper=theta+4*R0*R0*G**(2*n_safe)
    assert upper<eps*eps
    assert upper<F(1222,10**8)**2  # <1.2220e-5 V/m
    print('R91 corrected exact-continuum field anchored to new spatial array: PASS')
    print('exact cardinal Lebesgue envelopes sr,sz',float(sr),float(sz))
    print('squared modal coefficient upper',float(coef_sq),'Qnorm ratio<',float(upper_sqrt))
    print('initial defect ratio R0<',float(R0))
    print('minimal scalar sufficiency index',n,'selected',n_safe)
    print('corrected field eta upper',math.sqrt(float(upper)))
    # data are exact rational values; presentation decimal is outward rounded from Fraction.
    out={
     'version':'R91','source_array':D.name,'source_array_sha256':hashlib.sha256(D.read_bytes()).hexdigest(),
     'frozen_cubic_interpolant_basis_binary64':'SciPy CubicSpline not-a-knot original, frozen coefficient cardinal files, exact dyadic interpretation',
     'frozen_basis_file':frozen.name,'frozen_basis_sha256':hashlib.sha256(frozen.read_bytes()).hexdigest(),
     'radial_cardinal_lebesgue_upper':str(sr),'axial_cardinal_lebesgue_upper':str(sz),
     'sum_modal_max_component_square_upper_exact':str(coef_sq),
     'Qh_relative_norm_squared_upper_exact':str(qnorm_sq),
     'Qh_relative_norm_upper_rational':str(upper_sqrt),
     'rational_rounded_public_upper':{'S_r_lt':'20.856406','S_z_lt':'20.856210','coefficient_square_sum_lt':'6.695573','initial_defect_lt':'28165.456'},
     'B_operator_norm_upper_rational':str(M),
     'initial_projected_defect_norm_upper_rational_V_m':str(R0),
     'chebyshev_minimal_scalar_sufficient_index':n,
     'chebyshev_selected_robust_index':n_safe,
     'theta_squared_rational_source':'R91_Bessel_exact_U_n cert',
     'squared_eta_upper_exact_numerator':str(upper.numerator),
     'squared_eta_upper_exact_denominator':str(upper.denominator),
     'squared_eta_upper_decimal':format(float(upper),'.17g'),
     'eta_upper_decimal_diagnostic':math.sqrt(float(upper)),
     'goal':str(eps),'strict_fraction_comparison_pass':True,
     'corrected_field_eta_lt_1p2220e_minus5':True,
     'exact_field_definition':'Q_corrected = Q_h + B* q_{n-1}(H) (Pi_S c-B Q_h), H=BB*, q_{n-1}(H)=(I-p_n(H))/H; P_corrected=sqrt(w) Q_corrected',
     'proof':'The initial projected residual norm is <= 1+||B|| ||Q_h||/sqrt C. Exact spline coefficient supremum bounds provide the Q_h norm. The Chebyshev correction contracts this projected defect by <=2 gamma^n. Orthogonal unretained source has exact tail theta.',
     'numerically_executed_B_or_Bstar_correction_applications':0,
     'certified_saved_spatial_npz_without_correction':False,
     'certified_exact_continuum_correction_anchored_to_new_npz':True,
    }
    (BASE/'R91_CORRECTED_SPATIAL_EXACT_OPERATOR_BRIDGE.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':main()

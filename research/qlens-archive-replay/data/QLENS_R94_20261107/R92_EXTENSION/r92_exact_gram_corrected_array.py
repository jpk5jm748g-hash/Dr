#!/usr/bin/env python3
"""R92: rigorous whole-volume dyadic Gram bound for the saved R91 26-mode
spatial field and a shorter exact-continuum Chebyshev correction.

Finite exact arithmetic throughout; no sampled Maxwell quadrature, no
numerical application of the correction claimed. Independent from R91's
large sup-norm cardinal enclosure and uses the actual saved coefficients.
"""
from pathlib import Path
import sys,hashlib,json,math
from fractions import Fraction as F
from functools import reduce
from math import factorial
import numpy as np

BASE=Path(__file__).resolve().parent
DATA_ROOT=BASE if (BASE/'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz').exists() else BASE.parent/'R91_EXTENSION'
DATA=DATA_ROOT/'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz'
CARD=DATA_ROOT/'R91_FROZEN_16x12_CARDINAL_BINARY64.npz'
SOURCE=DATA_ROOT/'R91_ADAPTIVE_EXACT_OPERATOR_CERTIFICATE.json'
OUT=BASE/'R92_EXACT_DYADIC_GRAM_CONTINUUM_CORRECTION.json'
A=F(1,40); L=F(1,100); DE=F(3,100)
M=F(295027,500); GAMMA=(M-1)/(M+1)
EPS=F(13,10**6)
PR=64             # binary dyadic rounding for Gram matrices (only)
Q=128             # exactly represents all frozen binary64 E coefficients

def f64(x): return F.from_float(float(x))

def exact_piecewise_gram(c, xx, start, stop, integral_weight_power, scale):
    """G_{ij}=∫ x^pow L_i(x)L_j(x) dx / scale, exact dyadic-rational.
    c is 4 x (n-1) x n SciPy PPoly coefficients, in descending powers
    of (x - xx[k]) and potentially extrapolated first/last segments.
    """
    n=len(xx); xs=[f64(x) for x in xx]; poles=[start,*xs,stop]
    assert c.shape==(4,n-1,n) and poles==sorted(poles)
    ans=[[F(0) for _ in range(n)] for _ in range(n)]
    for seg in range(len(poles)-1):
        xlo,xhi=poles[seg:seg+2]
        at=max(0,min(seg-1,n-2)); anchor=xs[at]
        u0=xlo-anchor;u1=xhi-anchor
        # (u+anchor)^weightpow with expansion in u.
        base=[F(math.comb(integral_weight_power, k))*anchor**(integral_weight_power-k) for k in range(integral_weight_power+1)]
        moments=[sum((b*(u1**(d+j+1)-u0**(d+j+1))/F(d+j+1) for j,b in enumerate(base)),F(0))/scale for d in range(7)]
        cp=[[f64(c[3-d,at,i]) for d in range(4)] for i in range(n)]
        for i in range(n):
            ai=cp[i]
            for j in range(i,n):
                aj=cp[j]
                z=sum((ai[d]*aj[e]*moments[d+e] for d in range(4) for e in range(4)),F(0))
                ans[i][j]+=z
                if j!=i:ans[j][i]+=z
    assert all(ans[i][j]==ans[j][i] for i in range(n) for j in range(n))
    return ans

def rounding_matrices(g):
    """Exact nearest dyadic, errors at most 2^(-PR-1) individually."""
    den=1<<PR
    def rn(x):
        xx=x*den
        if xx>=0:return (xx.numerator*2+xx.denominator)//(2*xx.denominator)
        return -rn(-x)
    ar=[[rn(x) for x in row] for row in g]
    assert all(abs(g[i][j]-F(ar[i][j],den))<=F(1,2*den) for i in range(len(ar)) for j in range(len(ar)))
    return ar

def multilinear(x, gr, gz):
    """Exact signed Gram contraction of one frozen field component; integers."""
    nr,nz=x.shape
    y=[[sum((gz[j][k]*int(x[i,k]) for k in range(nz)),0) for j in range(nz)] for i in range(nr)]
    yy=[[sum((gr[i][h]*y[h][j] for h in range(nr)),0) for j in range(nz)] for i in range(nr)]
    return sum((int(x[i,j])*yy[i][j] for i in range(nr) for j in range(nz)),0)

def main():
    d=np.load(DATA);z=np.load(CARD)
    assert np.array_equal(d['m_orders'],np.arange(-12,14))
    assert np.array_equal(z['radius_nodes_m'],d['radius_nodes_m'])
    assert np.array_equal(z['z_nodes_m'],d['z_nodes_m'])
    rad=exact_piecewise_gram(z['rcard_c'],z['rcard_x'],F(0),A,3,A**4)
    ax=exact_piecewise_gram(z['zcard_c'],z['zcard_x'],-L/2,L/2,0,L)
    # Partition of unity certificate: sum_j cardinal L_j(x) = 1 is NOT
    # assumed exact for binary64 precomputed coefficients: check direct
    # norm identity only and avoid any interpolant partition shortcut.
    # Exact dyadic approximation and scalar enclosure.
    R=rounding_matrices(rad);Z=rounding_matrices(ax)
    gr_file=BASE/'R92_DYADIC_GRAM_MATRICES_2POW64.npz'
    assert max(abs(v) for row in R for v in row)<2**63
    assert max(abs(v) for row in Z for v in row)<2**63
    np.savez_compressed(gr_file,radial_gram_scaled=np.asarray(R,dtype=np.int64),
             axial_gram_scaled=np.asarray(Z,dtype=np.int64), dyadic_denominator_exponent=np.array(PR),
             radial_weight_power=np.array(3),axial_weight_power=np.array(0),
             reference='Exact rational dyadic matrix entries from binary64 spline PPoly; verified entry rounding <=2^-65')
    sr=max(sum(abs(i) for i in row) for row in R)
    sz=max(sum(abs(i) for i in row) for row in Z)
    nr=len(R); nz=len(Z); B2=1<<PR
    E=F(1,2*B2)
    # ||dR||_2 <= nr * E and likewise for axial. For tensor Gram,
    # |true - rounded| <= ||dR|| ||Z'|| + ||R'|| ||dZ||+||dR|| ||dZ||.
    gram_error=F(nr)*E*F(sz,B2)+F(sr,B2)*F(nz)*E+F(nr*nz)*E*E
    exact_scale=1<<Q
    approx_total=0
    sqsum=0
    per_mode=[]
    for m in range(26):
        mode_approx=0
        for fld in ('E_r','E_phi','E_z'):
            c=d[fld][m]
            for comp in ('real','imag'):
                cr=getattr(c,comp)
                x=np.empty(cr.shape,dtype=object)
                for idx,v in np.ndenumerate(cr):
                    y=f64(v)*exact_scale
                    if y.denominator != 1:
                        raise AssertionError(f'Q={Q} not enough for exact frozen binary64 at {fld} mode={m} idx={idx}: denom {y.denominator}')
                    x[idx]=y.numerator
                mode_approx+=multilinear(x,R,Z)
                sqsum+=sum(int(q)**2 for q in x.flat)
        approx_total+=mode_approx
        per_mode.append((m-12,str(F(mode_approx,exact_scale**2*B2**2))))
    avg=F(approx_total,exact_scale**2*B2**2)
    assert avg>0
    # All coefficients and Gram approximants are exact; this is the
    # rigorous whole-volume energy ENVELOPE for original complex field.
    source_field_l2_r3_upper = avg+gram_error*F(sqsum,exact_scale**2)
    assert source_field_l2_r3_upper>0
    Q2 = F(4)*DE*DE/(1+DE*DE)*source_field_l2_r3_upper
    # exact rational integer square root upper bound, no float sign checks.
    scale=10**12
    nn= (Q2.numerator*scale**2 +Q2.denominator-1)//Q2.denominator
    def isqrt_ceil(t):
        y=math.isqrt(t)
        return y if y*y==t else y+1
    norm=F(isqrt_ceil(nn),scale)
    assert norm*norm>=Q2
    R0=1+M*norm
    source=json.loads(SOURCE.read_text())
    upper_energies={int(j):F(int(v[0]),int(v[1])) for j,v in source['all_bessel_integral_upper_exact_fraction'].items()}
    cap=F(1887,800)
    t15=(2*cap**30/F(factorial(15)**2*17))/(1-cap*cap/F(16**2))
    theta=upper_energies[12]/2+upper_energies[13]+F(3,2)*upper_energies[14]+2*t15
    assert theta<EPS*EPS
    # Determine exact-minimal sufficient polynomial index from a floating
    # starting estimate and then two-sided exact Fraction comparisons.
    guess=int(math.log(float((EPS**2-theta)/(4*R0**2)))/(2*math.log(float(GAMMA))))
    n=max(1,guess)
    while theta+4*R0*R0*GAMMA**(2*n)>=EPS**2:n+=1
    while n>1 and theta+4*R0*R0*GAMMA**(2*(n-1))<EPS**2:n-=1
    assert theta+4*R0*R0*GAMMA**(2*n)<EPS**2
    assert theta+4*R0*R0*GAMMA**(2*(n-1))>=EPS**2
    # Use the SAME explicit correction order as minimum; exact margin
    # and optional 50 extra iterations for a robust public bound.
    n_robust=n+50
    upper=theta+4*R0*R0*GAMMA**(2*n_robust)
    assert upper<EPS*EPS
    print('Dyadic-rational actual-grid continuous norm Gram certification: PASS',flush=True)
    print('weighted full-cylinder r^3 Gram value approx exact',float(avg),'upper',float(source_field_l2_r3_upper),flush=True)
    print('Qh /sqrt C',float(norm),'previous 47.731997',flush=True)
    print('initial R0',float(R0),'previous 28165.456',flush=True)
    print('minimal corrected polynomial degree n',n,'robust',n_robust,'previous 6860',flush=True)
    print('corrected residual upper', math.sqrt(float(upper)),flush=True)
    print('margin target',float(EPS)-math.sqrt(float(upper)),flush=True)
    up_den=10**18
    upper_short=F((upper*up_den).__ceil__(),up_den)
    assert upper<=upper_short<EPS*EPS
    out={
      'version':'R92','date_KST':'2026-11-06',
      'frozen_rounded_gram_matrix_file':gr_file.name,
      'sha256_frozen_rounded_gram_matrix':hashlib.sha256(gr_file.read_bytes()).hexdigest(),
      'frozen_coefficient_array':DATA.name,'sha256_coefficients':hashlib.sha256(DATA.read_bytes()).hexdigest(),
      'frozen_cardinal_basis':CARD.name,'sha256_basis':hashlib.sha256(CARD.read_bytes()).hexdigest(),
      'retained_modal_angular_orders':list(range(-12,14)),
      'proof_space':'3D continuous finite cylinder; spline coefficients exact binary64 dyadics and exact polynomial integrals in r and z',
      'radial_gram_definition':'R_ij = integral_0^a r^3 L_i(r)L_j(r) dr / a^4',
      'axial_gram_definition':'Z_kl = integral_{-L/2}^{L/2} Z_k(z)Z_l(z) dz / L',
      'gram_dyadic_rounding_power':PR,
      'gram_entry_rounding_absolute_error_max':'1/2^'+str(PR+1),
      'coefficient_exact_dyadic_power':Q,
      'gram_radial_max_absolute_row_sum_rational':str(F(sr,B2)),
      'gram_axial_max_absolute_row_sum_rational':str(F(sz,B2)),
      'tensor_gram_error_operator_norm_rational':str(gram_error),
      'sum_coeff_abs_squared_exact_rational':str(F(sqsum,exact_scale**2)),
      'approx_total_energy_r3_exact_numerator':str(avg.numerator),
      'approx_total_energy_r3_exact_denominator':str(avg.denominator),
      'upper_total_energy_r3_exact_numerator':str(source_field_l2_r3_upper.numerator),
      'upper_total_energy_r3_exact_denominator':str(source_field_l2_r3_upper.denominator),
      'whole_cylinder_Qh_norm_squared_relative_C_upper_rational':str(Q2),
      'whole_cylinder_Qh_norm_upper_rational':str(norm),
      'source_projected_initial_residual_upper_rational':str(R0),
      'tail_squared_source':'R91_ADAPTIVE_EXACT_OPERATOR_CERTIFICATE.json Bessel energy table',
      'correction_minimum_scalar_index':n,'correction_robust_index':n_robust,
      'correction_residual_squared_upper_rational_rounded_up_1e18':str(upper_short),
      'correction_residual_upper_decimal_diagnostic':math.sqrt(float(upper)),
      'target_V_m':'13/1000000','goal_strict_exact_fraction_pass':bool(upper<EPS*EPS),
      'previous_R91_correction_robust_index':6860,
      'saved_original_NPZ_residual_certified':False,
      'corrected_continuum_field_certified':True,
      'correction_numerically_executed_on_grid':False,
      'algorithm':'Q_corr = Q_h + B* q_{n-1}(BB*) (Pi_S c - B Q_h), q polynomial with Hq=I-p_n(H); eta^2 <= theta^2 +4 gamma^(2n)R0^2',
    }
    OUT.write_text(json.dumps(out,indent=2)+'\n')
    print('CERTIFICATE',OUT,flush=True)

if __name__=='__main__': main()

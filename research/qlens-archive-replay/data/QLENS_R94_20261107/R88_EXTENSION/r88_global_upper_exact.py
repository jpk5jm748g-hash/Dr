#!/usr/bin/env python3
"""Independent, integer-enclosed global Maxwell residual UPPER certificate.
R86 original collocation/LSQ 26 Fourier mode arrays, exactly frozen R87 dyadic
SciPy cubic-cardinal basis. Error estimates are analytical and checked rationally.
No singular Green numerical quadrature; transfers the earlier certified R62
continuum operator bound |B|<590.054. Do not equate with a tight residual bound.
"""
import time,json,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import comb
import numpy as np
HERE=Path(__file__).resolve().parent
BASE=HERE if (HERE/'R87_EXTENSION').is_dir() else HERE.parent
NR,NZ=12,10
PGRAM=60
PCOEFF=48
DEN_G=1<<PGRAM
DEN_E=1<<PCOEFF
FERR_G=F(1,2*DEN_G)
FERR_E=F(1,2*DEN_E)
NTERMS=2*26*3*(NR*NZ)**2

def dyad(x):return F.from_float(float(x))
def rnd(f,den):
  num=f.numerator*den; d=f.denominator
  a,b=divmod(num,d)
  return a+(int(2*b>=d))
def gram(knots,cs,scale,power):
    """Exact rational Gram of saved cardinal cubic splines in dimensionless x."""
    knots=[dyad(v)/scale for v in knots]; n=len(knots)
    assert cs.shape==(4,n-1,n)
    edges=[F(0) if power==3 else F(-1)]+knots+[F(1)]
    g=[[F(0)]*n for _ in range(n)]
    # Coeff in descending powers, locally anchored at knots[j]
    for seg in range(len(edges)-1):
        lo,hi=edges[seg:seg+2]
        assert 0<=lo<hi if power==3 else -1<=lo<hi
        j=max(0,min(n-2,seg-1))
        anchor=knots[j]
        # x^power*(x-anchor)^n moments, x 07 [-1,1], power 0 on z
        mm=[]
        for deg in range(7):
            mm.append(sum((F(comb(deg,k))*(-anchor)**(deg-k)*(hi**(power+k+1)-lo**(power+k+1))/F(power+k+1) for k in range(deg+1)),F(0)))
        coeff=[[dyad(cs[3-deg,j,i])*scale**deg for deg in range(4)] for i in range(n)]
        for i in range(n):
            for j2 in range(i,n):
                v=sum((coeff[i][p]*coeff[j2][q]*mm[p+q] for p in range(4) for q in range(4)),F(0))
                g[i][j2]+=v
                if i!=j2:g[j2][i]+=v
    assert all(g[i][j]==g[j][i] for i in range(n) for j in range(n))
    return g

def integer_quadratic(ghR,ghZ,ui):
    """Exact integer 2D tensor quadratic, for one real/imag coefficient matrix."""
    # matrices as Python-int objects, _exact_ CPU arithmetic
    return int(np.sum(ui * (ghR @ ui @ ghZ)))

def main():
    t=time.time()
    p=BASE/'R87_EXTENSION/R87_FROZEN_CARDINAL_DYADICS.npz'
    S=np.load(p)
    print('Constructing exact rational Gram matrices',flush=True)
    gr=gram(S['rn'],S['rcard_c'],F(1,40),3)
    gz=gram(S['zn'],S['zcard_c'],F(1,200),0)
    for g in (gr,gz):
      assert max(abs(x) for row in g for x in row)<F(2)
    ir=np.array([[rnd(g, DEN_G) for g in row] for row in gr],dtype=object)
    iz=np.array([[rnd(g, DEN_G) for g in row] for row in gz],dtype=object)
    assert all(abs(gr[i][j]-F(int(ir[i,j]),DEN_G))<=FERR_G for i in range(NR) for j in range(NR))
    assert all(abs(gz[i][j]-F(int(iz[i,j]),DEN_G))<=FERR_G for i in range(NZ) for j in range(NZ))
    errterm = F(4)*(4*FERR_E+2*FERR_E**2) + F(2)*(1+FERR_E)**2*(4*FERR_G+FERR_G**2)
    err_total = NTERMS*errterm
    assert err_total < F(1,10**7)
    print('Gram done after',round(time.time()-t,2),'s, error margin <1e-7',flush=True)
    results=[]
    for filename in ('R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz','R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'):
        path=BASE/'R86_EXTENSION'/filename; D=np.load(path)
        assert np.array_equal(D['m_orders'],np.arange(-12,14))
        # Fourier angular orthogonality, Cartesian unit vectors e_r, e_phi, e_z
        acc=0; magn=F(0); minv=0; maxv=0
        for m in range(26):
            for field in ('E_r','E_phi','E_z'):
                a=D[field][m].reshape(NR,NZ)
                for part in (a.real,a.imag):
                    assert all(abs(dyad(x))<1 for x in part.ravel())
                    U=np.array([[rnd(dyad(v), DEN_E) for v in row] for row in part],dtype=object)
                    # assert roundoff certificate for each entry of stored binary64
                    assert all(abs(dyad(part[i,j])-F(int(U[i,j]),DEN_E))<=FERR_E for i in range(NR) for j in range(NZ))
                    acc+=integer_quadratic(ir,iz,U)
        # M = 2* integral dx dy x^3 abs(sum Fourier modes)^2
        Mhat = F(2*acc,DEN_G*DEN_G*DEN_E*DEN_E)
        assert Mhat>0
        Mlo=Mhat-err_total; Mhi=Mhat+err_total
        assert Mlo>0
        # R62 exact continuum estimate |B|<590.054; alpha=delta/(1+i delta)
        # strict upper if (U-1)^2(1+delta^2)> (591 delta)^2 Mhi
        delta=F(3,100)
        coeff=F(295027,500)*delta
        for n in range(1, 100_000):
            Ubound=F(n,1000)
            if Ubound>1 and ((Ubound-1)**2*(1+delta**2)>coeff**2*Mhi):
                break
        else:raise AssertionError('unexpected upper bound')
        assert ((Ubound-1)**2*(1+delta**2)>coeff**2*Mhi)
        computed_estimate=1+float(coeff)*np.sqrt(float(Mhat)/(1+float(delta)**2))
        result={
          'array':filename,'array_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
          'Mhat_binary_rational':str(Mhat),'Mhat_decimal_diagnostic':format(float(Mhat),'.16g'),
          'M_lower_strict':format(float(Mlo),'.16g'),'M_upper_strict':format(float(Mhi),'.16g'),
          'total_M_abs_error_bound':str(err_total),
          'strict_global_residual_upper_V_per_m':str(Ubound),
          'upper_decimal':float(Ubound), 'estimated_analytic_operator_bound_V_per_m':computed_estimate,
          'rational_gap':str((Ubound-1)**2*(1+delta**2)-coeff**2*Mhi),
          'R87_certified_global_residual_lower_V_per_m':'0.000370' if filename.startswith('R86_EXEC') else '0.000115',
          'bounds_proven_for':'full outgoing Maxwell residual of this exact frozen two-dimensional tensor-product bicubic cardinal lift, all 26 angular modes, whole D'
        }
        print('RESULT',filename,'Mhat=',float(Mhat),'upper=',float(Ubound),'runtime=',time.time()-t,flush=True)
        results.append(result)
    obj={'version':'R88','date_KST':'2026-11-06',
      'basis_file_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),
      'basis':'R87 exact binary64 saved not-a-knot radial and axial cubic-cardinal basis',
      'norm_definition':'M=2*sum_m,c int_{x=0}^1 int_{y=-1}^1 x^3 |E_{m,c}(a*x, L*y/2)|^2 dy dx',
      'integer_gram_fraction_bits':PGRAM,'integer_coefficient_fraction_bits':PCOEFF,
      'entrywise_gram_abs_perturbation_max':str(FERR_G),'entrywise_coeff_abs_perturbation_max':str(FERR_E),
      'per_term_M_abs_error':str(errterm),'total_terms_with_real_imag_and_outer_prefactor':NTERMS,
      'total_M_abs_error_bound':str(err_total),'Gram_matrices_exact_rational_verified':True,
      'tensor_quadratic_integer_arithmetic':True,
      'model':{'radius_m':'1/40','height_m':'1/100','susceptibility':'-(1/2)(r/a)^2/(1+(3/100)i)','weight':'((1/2)/(3/100))(r/a)^2','w_integral':'pi*a^2*L*(1/2)/(2*(3/100))'},
      'operator_norm_certificate':'R62 exact continuum max norm B<590.054, reused (not recomputed)',
      'bound_formula':'eta<=1+(295027/500)*(3/100)/sqrt(1+(3/100)^2)*sqrt(M)',
      'results':results,
      'limitations':'No sharp upper from evaluated full Maxwell Green residual. These rigorous upper bounds are much larger than 1.3e-5 V/m; R87 lower bounds remain in force. Not a close numerical acceptance certificate.',
      'elapsed_seconds_diagnostic':time.time()-t}
    (HERE/'R88_EXACT_GLOBAL_UPPER_CERTIFICATE.json').write_text(json.dumps(obj,indent=2)+'\n')
    print('PASS',flush=True)

if __name__=='__main__':main()

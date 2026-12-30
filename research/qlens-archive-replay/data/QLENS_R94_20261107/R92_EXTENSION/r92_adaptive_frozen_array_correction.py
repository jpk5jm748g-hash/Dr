#!/usr/bin/env python3
"""Mode-wise finite continuum Chebyshev correction of the EXACT frozen
R91 spatial array, all validation with Fraction exact arithmetic.

Distinct from an executed spatial correction. The array of 26 polynomial
indices is truly saved and based on the original NPZ coeffs.
"""
import json, math,csv,hashlib
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from math import factorial
import r92_exact_gram_corrected_array as r92
p=Path(__file__).resolve().parent
source=json.loads(r92.SOURCE.read_text())
U={int(j):F(int(v[0]),int(v[1])) for j,v in source['all_bessel_integral_upper_exact_fraction'].items()}
T15=(2*F(1887,800)**30/F(factorial(15)**2*17))/(1-F(1887,800)**2/F(16**2))
THETA=U[12]/2+U[13]+3*U[14]/2+2*T15
EPS=F(13,10**6)
BUDGET=(EPS**2-THETA)/F(4*26)
M=F(295027,500);G=(M-1)/(M+1);DE=F(3,100)
SCALE=10**12

def sqrt_upper(v):
 assert v>=0
 nn=math.isqrt((v.numerator*SCALE*SCALE + v.denominator-1)//v.denominator)
 while F(nn,SCALE)**2<v:nn+=1
 return F(nn,SCALE)

def degree(r):
 if r*r < BUDGET:return 0
 n=max(0,int(math.log(float(BUDGET/(r*r)))/(2*math.log(float(G)))))
 while r*r*G**(2*n)>=BUDGET:n+=1
 while n>0 and r*r*G**(2*(n-1))<BUDGET:n-=1
 assert r*r*G**(2*n)<BUDGET
 if n>0: assert r*r*G**(2*(n-1))>=BUDGET
 return n

def main():
 d=np.load(r92.DATA)
 card=np.load(r92.CARD)
 gr=r92.exact_piecewise_gram(card['rcard_c'],card['rcard_x'],F(0),F(1,40),3,F(1,40)**4)
 gz=r92.exact_piecewise_gram(card['zcard_c'],card['zcard_x'],-F(1,200),F(1,200),0,F(1,100))
 R=r92.rounding_matrices(gr); Z=r92.rounding_matrices(gz)
 Rmax=max(sum(abs(i) for i in row) for row in R)
 Zmax=max(sum(abs(i) for i in row) for row in Z)
 DEN=1<<r92.PR; coeffscale=1<<r92.Q
 err=F(len(R),2*DEN)*F(Zmax,DEN)+F(Rmax,DEN)*F(len(Z),2*DEN)+F(len(R)*len(Z),4*DEN**2)
 assert len(d['m_orders'])==26
 rows=[];summand=F(0)
 for mi,m in enumerate(range(-12,14)):
    num=0; sq=0
    for fld in ('E_r','E_phi','E_z'):
     c=d[fld][mi]
     for comp in ('real','imag'):
        A=np.empty(c.shape,dtype=object)
        for ix,x in np.ndenumerate(getattr(c,comp)):
          n=r92.f64(x)*coeffscale
          assert n.denominator==1
          A[ix]=n.numerator
        num+=r92.multilinear(A,R,Z)
        sq+=sum(int(t)**2 for t in A.flat)
    mode_j=F(num,coeffscale**2*DEN**2)+err*F(sq,coeffscale**2)
    assert mode_j>=0
    q2=F(4)*DE*DE/(1+DE*DE)*mode_j
    j=abs(m)
    src=U[1] if j==0 else (U[j-1]+U[j+1])/2
    q=sqrt_upper(q2);c=sqrt_upper(src)
    rb=c+M*q
    n=degree(rb)
    summand+=4*rb*rb*G**(2*n)
    rows.append({'mode':m,'initial_defect_rational':str(rb),
                 'initial_defect_approximate':float(rb),
                 'Qh_norm_rational_upper':str(q),
                 'incident_source_rational_upper':str(c),
                 'correction_degree':n,'scalar_contribution_approx':float(4*rb*rb*G**(2*n))})
 final=THETA+summand
 assert final<EPS**2
 # Save exact-rational upper with short outward rounding to make certificates portable.
 rat_ceil=lambda v,den:F((v*den).__ceil__(),den)
 finalpub=rat_ceil(final,10**19)
 assert final<=finalpub<EPS**2
 total=sum(r['correction_degree'] for r in rows)
 print('PASS R92 adaptive frozen 26-mode polynomial')
 print('total degree',total,'max',max(r['correction_degree'] for r in rows))
 print('per-mode degrees',[(r['mode'],r['correction_degree']) for r in rows])
 print('residual upper',math.sqrt(float(final)),'target',float(EPS))
 obj={'version':'R92','date_KST':'2026-11-06',
      'physical_array':'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz',
      'physical_array_sha256':hashlib.sha256(r92.DATA.read_bytes()).hexdigest(),
      'basis':'R91_FROZEN_16x12_CARDINAL_BINARY64.npz',
      'basis_sha256':hashlib.sha256(r92.CARD.read_bytes()).hexdigest(),
      '26_frozen_NPZ_dependent_indices':rows,
      'index_sum':total,'maximum_index':max(r['correction_degree'] for r in rows),
      'uniform_robust_index_4660_sum':4660*26,
      'uniform_R91_index_6860_sum':6860*26,
      'r91_from_zero_adaptive_modal_index_sum':80718,
      'per_mode_budget_rational':str(BUDGET),
      'unretained_angular_tail_squared_rounded_up_1e19':str(rat_ceil(THETA,10**19)),
      'residual_squared_total_upper_rounded_up_1e19':str(finalpub),
      'residual_upper_decimal_diagnostic':math.sqrt(float(final)),
      'exact_fraction_strict_goal_pass':True,
      'corrected_field_definition': 'Qcorr_m = Qh_m + B* q_(n_m-1)(BB*) (P_m c - B Qh_m), sum over modes -12..13; for n_m=0, q_-1=0',
      'exact_operator_polynomials_defined':True,
      'correction_actions_numerically_executed':0,
      'uncorrected_saved_spatial_npz_continuum_residual_certified':False,
      'corrected_operator_valued_field_continuum_residual_certified':True,
      'proof':'All modal Qh norms are exact-frozen spline Gram integrals with dyadic outward rounded Gram enclosure and per-mode exact coefficient squares; incident norms bounded by R91 rational Bessel source energies. Each initial modal defect <= sqrt(u_m)+M||Qh_m||/sqrt(C), and Chebyshev transfer ||p_n(H)|| <=2 gamma^n. Orthogonality of each angular mode gives eta^2 <= tail + sum 4 r_m^2 gamma^(2 n_m). Exact Fraction comparison.'}
 (p/'R92_ADAPTIVE_FROZEN_ARRAY_CORRECTION.json').write_text(json.dumps(obj,indent=2)+'\n')
 with (p/'R92_26MODE_FROZEN_ARRAY_CORRECTION_INDEX.csv').open('w',newline='') as fh:
  w=csv.writer(fh);w.writerow(['mode','index_n','certified_initial_defect_rational','initial_defect_approx_V_m'])
  for r in rows:w.writerow([r['mode'],r['correction_degree'],r['initial_defect_rational'],format(r['initial_defect_approximate'],'.12g')])

if __name__=='__main__':main()

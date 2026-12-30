#!/usr/bin/env python3
"""Exact rational R93 norm certificate on the actual saved 20x16 field.
Independent polynomial Gram methods; no outgoing Green residual upper bound.
Also defines (but DOES NOT EXECUTE) exact Hilbert-space Chebyshev correction.
"""
import os,sys,json,hashlib,math
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from fractions import Fraction as F
import numpy as np
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path[:0]=[str(BASE/'R92_EXTENSION'),str(BASE/'R67_EXTENSION')]
from r67_vector_26_modes import Problem
import r92_exact_gram_corrected_array as r92
from r92_independent_rational_newton_cotes import nc_gram
A=F(1,40);L=F(1,100);DE=F(3,100);M=F(295027,500);G=(M-1)/(M+1);EPS=F(13,10**6)
DATA=BASE/'R93_REFINED_26MODE_20x16_SPATIAL_CANDIDATE.npz'
CARD=HERE/'R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
CERT=HERE/'R93_20x16_EXACT_GRAM_AND_CONTINUUM_POLYNOMIAL.json'
GRAM=HERE/'R93_20x16_DYADIC_GRAM_2POW64.npz'

def main():
 P=Problem(20,16)
 np.savez_compressed(CARD,rcard_c=P.rcard.c,zcard_c=P.zcard.c,
  radius_nodes_m=P.rn,z_nodes_m=P.zn,
  rcard_x=P.rcard.x,zcard_x=P.zcard.x,
  method=np.array('exact frozen binary64 SciPy cubic spline not-a-knot'))
 d=np.load(DATA);z=np.load(CARD)
 assert np.array_equal(d['radius_nodes_m'],z['radius_nodes_m'])
 assert np.array_equal(d['z_nodes_m'],z['z_nodes_m'])
 rad=r92.exact_piecewise_gram(z['rcard_c'],z['rcard_x'],F(0),A,3,A**4)
 ax=r92.exact_piecewise_gram(z['zcard_c'],z['zcard_x'],-L/2,L/2,0,L)
 # Independent degree 9 / 6 exact Newton-Cotes algebraic quadrature, no floating compare.
 rad2=nc_gram(z['rcard_c'],z['rcard_x'],F(0),A,3,A**4)
 ax2=nc_gram(z['zcard_c'],z['zcard_x'],-L/2,L/2,0,L)
 assert rad2==rad and ax2==ax
 print('PASS R93 independent exact 20x20 and 16x16 Gram entries',flush=True)
 r=r92.rounding_matrices(rad);a=r92.rounding_matrices(ax);den=2**64
 assert max(abs(v) for row in r for v in row)<2**63
 assert max(abs(v) for row in a for v in row)<2**63
 np.savez_compressed(GRAM,radial_gram_scaled=np.array(r,dtype=np.int64),axial_gram_scaled=np.array(a,dtype=np.int64),exponent=64)
 maxr=max(sum(abs(v) for v in row) for row in r)
 maxa=max(sum(abs(v) for v in row) for row in a)
 err=F(20,2*den)*F(maxa,den)+F(16,2*den)*F(maxr,den)+F(20*16,4*den*den)
 coeffden=2**136;val=0;sq=0
 for mi in range(26):
  for fld in ('E_r','E_phi','E_z'):
   for part in ('real','imag'):
    c=getattr(d[fld][mi],part)
    xx=np.empty((20,16),dtype=object)
    for ind,y in np.ndenumerate(c):
     dy=F.from_float(float(y))*coeffden
     assert dy.denominator==1
     xx[ind]=dy.numerator
    val+=r92.multilinear(xx,r,a)
    sq+=sum(int(z)**2 for z in xx.flat)
 J=F(val,coeffden**2*den**2)
 Jupper=J+err*F(sq,coeffden**2)
 assert J>0 and Jupper>=J
 Qsq=4*DE*DE/(1+DE*DE)*Jupper
 scale=10**12
 ss=(Qsq.numerator*scale*scale + Qsq.denominator-1)//Qsq.denominator
 norm=F(math.isqrt(ss)+1,scale)
 assert norm*norm>Qsq
 R0=1+M*norm
 source=json.loads((BASE/'R91_EXTENSION/R91_ADAPTIVE_EXACT_OPERATOR_CERTIFICATE.json').read_text())
 UU={int(k):F(int(v[0]),int(v[1])) for k,v in source['all_bessel_integral_upper_exact_fraction'].items()}
 cap=F(1887,800)
 t15=2*cap**30/F(math.factorial(15)**2*17)/(1-cap*cap/16**2)
 tail=UU[12]/2+UU[13]+F(3,2)*UU[14]+2*t15
 assert tail<EPS**2
 n=4500
 while tail+4*R0*R0*G**(2*n)>=EPS*EPS:n+=1
 while n>0 and tail+4*R0*R0*G**(2*(n-1))<EPS*EPS:n-=1
 robust=n+50
 exact_rhs=tail+4*R0*R0*G**(2*robust)
 assert exact_rhs<EPS*EPS
 rounded_up=F(math.ceil(exact_rhs*10**18),10**18)
 assert rounded_up<EPS**2
 result={'version':'R93','array':DATA.name,'array_sha256':hashlib.sha256(DATA.read_bytes()).hexdigest(),
 'frozen_20x16_cardinal':CARD.name,'cardinal_sha256':hashlib.sha256(CARD.read_bytes()).hexdigest(),
 'dyadic_gram':GRAM.name,'dyadic_gram_sha256':hashlib.sha256(GRAM.read_bytes()).hexdigest(),
 'integral_methods_exactly_equal':True,'radial_gram_dimension':20,'axial_gram_dimension':16,
 'sum_J_exact_rounded_gram_rational':str(J),'J_rational_upper':str(Jupper),
 'Qh_over_sqrt_C_upper_rational':str(norm),'Qh_over_sqrt_C_diagnostic':float(norm),
 'initial_source_defect_upper_rational':str(R0),
 'chebyshev_polynomial_minimum_sufficient_index':n,'chebyshev_robust_index':robust,
 'exact_squared_eta_upper_rounded_up_1e18':str(rounded_up),
 'corrected_operator_field_eta_diagnostic_upper':math.sqrt(float(exact_rhs)),
 'target_V_m':float(EPS),'target_pass_for_EXACT_CONTINUUM_OPERATOR_EXPR':True,
 'continuous_operator_polynomial_evaluated_on_grid':False,
 'new_20x16_raw_NPZ_global_eta_upper_certified':False,
 'corrected_finite_Hilbert_operator_defined_as':'Qh+B* q_n-1(BB*) (Pi_S c - B Qh)',
 'numerical_matrix_correction_is_different_from_exact_Hilbert_operator':True}
 CERT.write_text(json.dumps(result,indent=2)+'\n')
 print('PASS exact R93 full-cylinder Qh norm upper',float(norm),'Cheb necessary index',n,'robust',robust,'continuous expression bound',result['corrected_operator_field_eta_diagnostic_upper'],flush=True)
if __name__=='__main__':main()

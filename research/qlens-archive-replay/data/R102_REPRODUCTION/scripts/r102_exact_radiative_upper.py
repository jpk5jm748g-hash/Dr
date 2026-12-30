#!/usr/bin/env python3
"""Strict rational bound for radiative outgoing Maxwell positive quadratic form.
The exact radiative identity is bounded by ||P||_1^2 <= Vol(D)||P||_2^2.
Computes ||P||_2^2 with rational radial r^5/axial-cardinal Gram forms,
independently replayed with polynomial-exact Newton--Cotes quadrature.
Results are for newly reconstructed R95 20x16 array, NOT original R95.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys, math,hashlib,json
from fractions import Fraction as F
import numpy as np
ROOT=Path(os.environ.get('QLENS_R102_ROOT',Path(__file__).resolve().parents[2]))
R94=ROOT/'QLENS_R94_20261107';OUT=Path(os.environ.get('QLENS_R102_RESULTS',Path(__file__).resolve().parent.parent/'results'))
sys.path[:0]=[str(R94/'R92_EXTENSION'),str(R94/'R87_EXTENSION')]
from r92_exact_gram_corrected_array import exact_piecewise_gram,rounding_matrices,multilinear
from r92_independent_rational_newton_cotes import nc_gram
from r87_exact_two_arrays import pi_iv
SRC=OUT/'R102_R95_5500_DISCRETE_CHEB_26MODE_20x16_RECREATED.npz'
CARD=R94/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
A=F(1,40);L=F(1,100);DELTA=F(3,100);BETA=F(1,2);DEN=2**64

def ceil_frac(x,scale): return F((x.numerator*scale+x.denominator-1)//x.denominator,scale)

def main():
 c=np.load(CARD,allow_pickle=False);dat=np.load(SRC,allow_pickle=False)
 r=exact_piecewise_gram(c['rcard_c'],c['rcard_x'],F(0),A,5,A**6)
 z=exact_piecewise_gram(c['zcard_c'],c['zcard_x'],-L/2,L/2,0,L)
 r2=nc_gram(c['rcard_c'],c['rcard_x'],F(0),A,5,A**6)
 z2=nc_gram(c['zcard_c'],c['zcard_x'],-L/2,L/2,0,L)
 assert r==r2 and z==z2
 R=rounding_matrices(r);Z=rounding_matrices(z)
 sr=max(sum(abs(v) for v in row) for row in R)
 sz=max(sum(abs(v) for v in row) for row in Z)
 e=F(1,2*DEN)
 egram=F(20)*e*F(sz,DEN)+F(sr,DEN)*F(16)*e+F(320)*e*e
 CS=2**136
 count=0;sqsum=0
 for key in ('E_r','E_phi','E_z'):
  for m in range(26):
   for part in ('real','imag'):
    x=np.empty((20,16),dtype=object)
    for ind,val in np.ndenumerate(getattr(dat[key][m],part)):
     v=F.from_float(float(val))*CS;assert v.denominator==1
     x[ind]=int(v.numerator)
    count+=multilinear(x,R,Z)
    sqsum+=sum(int(v)**2 for v in x.flat)
 J_approx=F(count,CS**2*DEN**2)
 J_up=J_approx+egram*F(sqsum,CS**2)
 assert J_up>0
 pi_lo,pi_hi=pi_iv()
 # W(P) <= k^3/(4pi) Vol(D)||P||_2^2.
 # P=chi E, ||P||^2 <= 2*pi*beta^2/(1+delta^2)*A^2*L*J5
 # k=2*pi*f/c; eliminate 1/pi from formula to avoid interval ordering.
 f_over_c=F(30_000_000_000,299_792_458)
 W_upper=F(4)*pi_hi**4*f_over_c**3*BETA**2/(1+DELTA**2)*(A*A*L)**2*J_up
 printed=ceil_frac(W_upper,10**10)
 assert printed>W_upper>=0
 out={'source':SRC.name,'source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),
 'cardinal_sha256':hashlib.sha256(CARD.read_bytes()).hexdigest(),
 'radial_r5_gram_exact_primitive_and_independent_12node_NC_equal':True,
 'axial_gram_exact_primitive_and_independent_7node_NC_equal':True,
 'binary64_coefficients_contracted_as_exact_fractions':True,
 'rounding_error_in_2pow64_Gram_outward_bound':True,
 'radiative_identity':'W=(k^3/(16 pi^2)) integral_S2 ||(I-ss^T) P_hat(k ss)||^2 dOmega',
 'operator_bound':'0<=W<= k^3/(4 pi) Vol(D) ||P||_{L2(D)}^2',
 'proven_upper_W_numerical_outward_rational':str(printed),
 'upper_W_decimal_V2m_units':float(printed),
 'original_R97_field_reproduced':False,'continuous_full_Maxwell_residual_upper_certified':False}
 (OUT/'R102_R97_EXACT_RADIATIVE_UPPER_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
 print('EXACT W RADIATIVE UPPER PASS',printed,'=',float(printed))
if __name__=='__main__':main()

#!/usr/bin/env python3
"""R102 independent exact whole-cylinder Gram norm for reconstructed R95 20x16 array.
The cardinal basis is frozen binary64. Rational polynomial integrals and
2^-64 rounded Gram entries are revalidated; rational error margin controls
rounding of 20x20 and 16x16 Gram tensors. No Maxwell residual upper follows.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,time,json,hashlib,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=Path(os.environ.get('QLENS_R102_ROOT',HERE.parent.parent))/'QLENS_R94_20261107'
DATA_DIR=Path(os.environ.get('QLENS_R102_RESULTS',HERE.parent/'results'))
sys.path[:0]=[str(ROOT/'R92_EXTENSION'),str(ROOT/'R93_EXTENSION')]
from r92_exact_gram_corrected_array import exact_piecewise_gram,rounding_matrices,multilinear
DATA=[DATA_DIR/'R102_NINE_SOURCE_REDUCED_BASIS_26MODE_20x16_NONORIGINAL.npz']
CARD=ROOT/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
GFILE=ROOT/'R93_EXTENSION/R93_20x16_DYADIC_GRAM_2POW64.npz'
A=F(1,40);L=F(1,100);delta=F(3,100)

def main():
  now=time.monotonic(); c=np.load(CARD,allow_pickle=False)
  g=np.load(GFILE,allow_pickle=False)
  r=exact_piecewise_gram(c['rcard_c'],c['rcard_x'],F(0),A,3,A**4)
  z=exact_piecewise_gram(c['zcard_c'],c['zcard_x'],-L/2,L/2,0,L)
  R=rounding_matrices(r);Z=rounding_matrices(z)
  assert np.array_equal(g['radial_gram_scaled'],np.array(R,dtype=np.int64))
  assert np.array_equal(g['axial_gram_scaled'],np.array(Z,dtype=np.int64))
  den=2**64
  sr=max(sum(abs(v) for v in row) for row in R)
  sz=max(sum(abs(v) for v in row) for row in Z)
  E=F(1,2*den)
  egram=F(20)*E*F(sz,den)+F(sr,den)*F(16)*E+F(20*16)*E*E
  coeff_scale=2**136
  out=[]
  for file in DATA:
    dat=np.load(file,allow_pickle=False)
    count=0;sqsum=0
    for k in ('E_r','E_phi','E_z'):
      for m in range(26):
        for part in ('real','imag'):
          x=np.empty((20,16),dtype=object)
          for ix,v in np.ndenumerate(getattr(dat[k][m],part)):
            t=F.from_float(float(v))*coeff_scale
            assert t.denominator==1
            x[ix]=int(t.numerator)
          count+=multilinear(x,R,Z)
          sqsum+=sum(int(v)**2 for v in x.flat)
    approx=F(count,coeff_scale**2*den**2)
    upper=approx+egram*F(sqsum,coeff_scale**2)
    assert approx>0 and upper>=approx
    q2=F(4)*delta**2/(1+delta**2)*upper
    scale=10**12
    t=(q2.numerator*scale*scale+q2.denominator-1)//q2.denominator
    n=math.isqrt(t)
    n+=n*n<t
    Qnorm=F(n,scale)
    assert Qnorm*Qnorm>=q2
    z={'source_file':file.name,'sha256':hashlib.sha256(file.read_bytes()).hexdigest(),
       'exact_rounded_gram_20x20_16x16_revalidated':True,
       'Q_over_sqrt_C_strict_or_equal_upper_fraction':str(Qnorm),
       'Q_over_sqrt_C_upper_decimal':float(Qnorm),
       'Qnorm_upper_squared_exact_bound_satisfied':bool(Qnorm**2>=q2),
       'actual_continuum_maxwell_residual_upper_not_computed':True}
    out.append(z)
    print(file.name,'||Q||/sqrt C <=',float(Qnorm),flush=True)
  result={'method':'Exact Fraction spline Gram + rational matrix rounding',
          'cardinal_sha256':hashlib.sha256(CARD.read_bytes()).hexdigest(),
          'stored_rounded_gram_sha256':hashlib.sha256(GFILE.read_bytes()).hexdigest(),
          'rounded_gram_verified_from_polynomial_integrals':True,
          'global_full_maxwell_residual_certified':False,
          'results':out,'seconds':time.monotonic()-now}
  (DATA_DIR/'R102_NINE_SOURCE_EXACT_GRAM_CERTIFICATE.json').write_text(json.dumps(result,indent=2)+'\n')
  print('PASS exact whole-domain norm upper for new arrays',result['seconds'])
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Independent high-order Gaussian piecewise evaluation of frozen R91 field.
This crosscheck is numerical evidence only, not a replacement for Fraction Gram.
"""
from pathlib import Path
import json,numpy as np
from scipy.interpolate import PPoly
from numpy.polynomial.legendre import leggauss
p=Path(__file__).resolve().parent
data_root=p if (p/'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz').exists() else p.parent/'R91_EXTENSION'
arr=np.load(data_root/'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz')
f=np.load(data_root/'R91_FROZEN_16x12_CARDINAL_BINARY64.npz')

def quadgrid(x,low,high,n=8):
  nodes=np.r_[low,x,high]; g,w=leggauss(n)
  pts=[];wei=[]
  for lo,hi in zip(nodes[:-1],nodes[1:]):
    pts.extend((lo+hi)/2+(hi-lo)*g/2)
    wei.extend(w*(hi-lo)/2)
  return np.array(pts), np.array(wei)

rr,wr=quadgrid(f['rcard_x'],0.,1/40)
zz,wz=quadgrid(f['zcard_x'],-.005,.005)
BR=PPoly(f['rcard_c'],f['rcard_x'])(rr)
BZ=PPoly(f['zcard_c'],f['zcard_x'])(zz)
assert BR.shape==(len(rr),16) and BZ.shape==(len(zz),12)
coeff=np.stack([arr[k] for k in ('E_r','E_phi','E_z')],axis=1)
evalz=np.einsum('mzij,lj->mzil',coeff,BZ,optimize=True)
evalrz=np.einsum('li,mzij->mzlj',BR,evalz,optimize=True)
W= (rr**3/(.025**4)*wr)[:,None] * (wz/.01)[None,:]
exact_basis_total = np.einsum('mclz,lz->',np.abs(evalrz)**2,W,optimize=True).real
certificate=json.loads((p/'R92_EXACT_DYADIC_GRAM_CONTINUUM_CORRECTION.json').read_text())
from fractions import Fraction as F
cert=F(int(certificate['approx_total_energy_r3_exact_numerator']),int(certificate['approx_total_energy_r3_exact_denominator']))
rel=abs(float(cert)-exact_basis_total)/max(abs(float(cert)),1e-100)
assert rel<1e-10
report={
  'script':'r92_independent_gauss_crosscheck.py','method':'independent scipy PPoly basis evaluation at composite 8 x 8 Gauss nodes, per-cell integration of modulus squared',
  'radial_nodes':len(rr),'axial_nodes':len(zz),
  'composite_gauss_energy_diagnostic':float(exact_basis_total),
  'fraction_gram_rounded_energy_decimal':float(cert),
  'relative_discrepancy':float(rel),'crosscheck_pass':True,
  'not_an_interval_certificate':True
}
(p/'R92_INDEPENDENT_GAUSS_CROSSCHECK.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))

#!/usr/bin/env python3
"""Outward interval Gauss-law obstruction for archived R47 Gaussian lift.
Input: exact binary64 numbers stored in R46 NPZ, represented as exact decimal strings.
Uses 60-digit mpmath interval arithmetic, no surface quadrature and no Maxwell Green integration.
"""
from pathlib import Path
from decimal import Decimal
import numpy as np
import mpmath as mp
import json, sys, time
T=time.time();mp.iv.dps=55;mp.mp.dps=75
iv=mp.iv; mpf=mp.mpf
ROOT=Path(__file__).resolve().parent
SOURCE=next(d for d in [ROOT.parent, ROOT.parent/'QLENS_R47_20261101', ROOT/'QLENS_R47_20261101'] if (d/'R46_EXTENSION/R46_COARSE_PHYSICAL_LIFT_INPUT.npz').exists())
z=np.load(SOURCE/'R46_EXTENSION/R46_COARSE_PHYSICAL_LIFT_INPUT.npz')
C=z['cell_centers_m']; W=z['scattered_E_coefficient']

def I(x):
    if isinstance(x,str):return iv.mpf(x)
    return iv.mpf(str(Decimal.from_float(float(x))))

center=['0.009','0.018','0.002']; delta='0.000005'
x=[iv.mpf([str(mpf(v)-mpf(delta)),str(mpf(v)+mpf(delta))]) for v in center]
sigma=I(z['h_m'].item());
G=iv.mpf('0.5')/(iv.mpf('0.025')**2*(1+iv.mpc(0,'0.03')))
K0=2*iv.pi*I(z['frequency_Hz'].item())/I(299792458.)
KT=iv.mpf('0.30')*K0;KZ=iv.sqrt(K0*K0-KT*KT)
D=iv.mpf(0)
Q=[iv.mpc(0) for _ in range(3)]
M=[iv.mpf(0) for _ in range(3)]
B=[iv.mpc(0) for _ in range(3)]
for j in range(len(C)):
    cc=[I(v) for v in C[j]]
    ex=sum((x[k]-cc[k])**2 for k in range(3))
    weight=iv.exp(-ex/(2*sigma*sigma))
    D+=weight
    for k in range(3):
        w=iv.mpc(I(W[j,k].real),I(W[j,k].imag))
        Q[k]+=weight*w
        M[k]+=weight*cc[k]
        B[k]+=weight*cc[k]*w
Q=[a/D for a in Q]; M=[a/D for a in M];B=[a/D for a in B]
div=sum((B[k]-M[k]*Q[k])/(sigma*sigma) for k in range(3))
eps=1-G*(x[0]*x[0]+x[1]*x[1])
phase=KT*x[0]+KZ*x[2]
inc=iv.mpc(iv.cos(phase),iv.sin(phase))
DER=eps*div-2*G*(x[0]*Q[0]+x[1]*(Q[1]+inc))
print('duration',time.time()-T)
print('divEpsilon exact interval real',DER.real,'imag',DER.imag)
print('epsilon',eps)
print('denom',D)
print('candidate sigma',sigma)
# lower bound on |Re rho| via box: cube volume/area=(2delta)/6=delta/3.
# R=Einc - (I-Vchi)F, ∇·R = -∇·(epsilon F), by dyadic outgoing Maxwell div identity.
# Hence ||rho||inf >= (delta/3) * inf_B |Re div(epsilon F)|, if real part sign fixed.
low_s,high_s=str(DER.real).strip('[]').split(', ')
low=mp.mpf(low_s);high=mp.mpf(high_s)
assert low>0,(low,high)
lb=low*mp.mpf(delta)/3
print('CERTIFIED LOWER BOUND of |rho|∞ V/m:',mp.nstr(lb,20))
out={
  'model':'archived R47 Gaussian interpolant of archived R46 complex 1376 cell field',
  'work_date_KST':'2026-11-01',
  'center_m':center,'halfside_m':delta,
  'enclosure_real_div_epsilon_F_V_m2':[low_s,high_s],
  'enclosure_imag_div_epsilon_F_V_m2':str(DER.imag).strip('[]').split(', '),
  'provable_VIE_residual_Linfty_lower_V_m':mp.nstr(lb,25),
  'target_VIE_residual_Linfty_upper_V_m':1e-5,
  'certified_failure_of_target':bool(lb>mp.mpf('0.00001')),
  'precision_decimal_digits':55,
  'artifact_sha256_to_be_recorded_separately':True,
  'logic':'Divergence identity + interval enclosure over interior cube + volume/surface ratio; no Helmholtz dyadic numerical approximation used',
  'note':'The certificate rejects the specific inherited Gaussian lift; it does not prove no other candidate could be certified.'}
(ROOT/'R48_INTERVAL_GAUSS_LAW_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
print('saved JSON')

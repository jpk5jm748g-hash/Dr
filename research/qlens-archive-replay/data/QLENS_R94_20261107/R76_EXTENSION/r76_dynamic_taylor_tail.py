#!/usr/bin/env python3
"""R76 uniform-in-panel *tail* of the outgoing dynamic expansion for one
R74 TE0 singular panel. No claim that the finite Taylor sum was evaluated.
"""
import json,hashlib,math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
arr=P/'source'/'QLENS_R75_20261105'/'R75_EXTENSION'/'R74_EXTENSION'/'R74_TE0_14x10_SOLUTION.npz'
a=np.load(arr)['E_phi']
S=sum((abs(Q(float(c.real)))+abs(Q(float(c.imag))) for c in a.ravel()),Q(0))
# radius r0=13/1120 and s<=14/1120=1/80, axial offset <=1/2000.
# R <= r0+s + |z-t| <= 27/1120+1/2000 <1/40.
assert Q(27,1120)+Q(1,2000)<Q(1,40)
# k =2*pi*f/c < 630 using pi <22/7.
assert 2*Q(22,7)*Q(30_000_000_000,299_792_458)<630
# e^(kR) < e^16 < 2^24 (ln 2 > 2/3).
assert Q(630,40)<16
# Absolute bound Mmax of P over one source panel = S / 16.
M=S/16
# integral s ds dz <= smax area = 1/80 * 1/560000 m^3
area=Q(1,560)*Q(1,1000)

results=[]
for N in [40,60,80,100,120]:
 tail_kernel=(Q(630)**(N+1))*Q(1,40)**N*Q(2)**24/math.factorial(N+1)
 # angular integral |cos|=4, k²/(4π)*4 <630²/3.
 Ebound=Q(630**2,3)*Q(1,80)*area*M*tail_kernel
 results.append({'truncated_n_1_to_N':N,'certified_tail_bound_V_m':format(float(Ebound),'.12e'), 'bound_LT_1e_minus_20':Ebound<Q(1,10**20),'bound_LT_1e_minus_30':Ebound<Q(1,10**30),'bound_LT_1p05e_minus_33':Ebound<Q(105,10**35)})
print('sum of absolute saved coefficient parts',float(S))
for x in results:print(x)
out={'claim':'certified uniform bound of the omitted Taylor tail of outgoing dynamic Green kernel on a single R75 TE0 source panel',
'npz_sha256':hashlib.sha256(arr.read_bytes()).hexdigest(),
'coefficient_sum_upper_bound':str(float(S)),
'physical_fixed_parameters':'a=1/40 m, L=1/100 m, frequency=30 GHz, chi=-0.5(r/a)^2/(1+0.03i)',
'spatial_interval':'r0=13/1120 m, |s-r0|<=1/1120 m, |z-t|<=1/2000 m',
'exact_enclosures':'R<=27/1120+1/2000<1/40 m, k<630 1/m, exp(kR)<2^24, |P|<=S/16',
'inequality':'|kernel remainder after n=1..N| <= k^(N+1)R^N exp(kR)/(N+1)!',
'exact_upper_bound_formula':'(630^2/3)*(1/80)*(1/560000)*(S/16)*(630^(N+1)*(1/40)^N*2^24/(N+1)!)',
'results':results,
'caveat':'Only Taylor truncation tail, not finite polynomial sum, not all source cells or 27-mode residual.'}
(P/'R76_DYNAMIC_TAYLOR_TAIL_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')

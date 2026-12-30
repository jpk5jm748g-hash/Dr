"""R105: frozen-input midpoint normalization, exact witness numerators and denominator intervals."""
from pathlib import Path
import sys,math,hashlib,json,csv
from fractions import Fraction as F
import numpy as np
BASE=Path(__file__).resolve().parents[2]; O=BASE/'R105_RECONSTRUCTION/results'; OLD=BASE/'R104_REPLAY/results'
# exact midpoint r^3 sum identity, independent of the calculated field
N=20;sum3=sum((2*j-1)**3 for j in range(1,N+1));assert F(sum3,2*N**4)==1-F(1,2*N**2)
ratio=1-F(1,2*N**2);assert ratio==F(799,800)
with np.load(OLD/'R104_R98_RAW_ACTION_s6_128_physical_midpoint_volume.npz') as d:
 w=d['weights'];rows=[]
 for j,pub in enumerate(['0.0075034474','0.0037918522','0.0031804086']):
  # Each stored float is treated exactly; compare squared quantity to the
  # interval that rounds to the displayed decimal. No fitting to values.
  den=sum(F(float(x)) for x in w);num=F(0);field=d[f'D{j}']
  for m in range(26):
   for a in range(3):
    num+=sum(F(float(w[t]))*(F(float(z.real))**2+F(float(z.imag))**2) for t,z in enumerate(field[m,a]))
  sq=ratio*num/den;v=F(pub);half=F(1,2*10**10);assert (v-half)**2<sq<(v+half)**2
  rows.append({'step':j,'published':pub,'recomputed':math.sqrt(float(sq)),'exact_squared':str(sq),'printed_rounding_verified':True})
(O/'R105_R98_NORMALIZATION_CERTIFICATE.json').write_text(json.dumps({'midpoint_factor_exact':str(ratio),'rms_factor':'sqrt(799/800)','input_sha256':hashlib.sha256((OLD/'R104_R98_RAW_ACTION_s6_128_physical_midpoint_volume.npz').read_bytes()).hexdigest(),'rows':rows,'scope':'Exact rounding of actual binary64 quadrature residuals; not a continuum error enclosure.'},indent=2));print('PASS all three displayed R98 midpoint residuals',flush=True)
sys.path.insert(0,str(BASE/'R104_REPLAY/scripts'))
from r104_r100_rebuild import R94,t,calc,cardinal_moments,pi_iv
c=np.load(R94/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz');mr=cardinal_moments(c['rcard_c'],c['rcard_x'],F(1,40),F(0),F(1),range(2,55));mz=cardinal_moments(c['zcard_c'],c['zcard_x'],F(1,200),F(-1),F(1),range(0,21));pi=pi_iv();k=F(60_000_000_000,299_792_458);k2=(k*k*pi[0]*pi[0],k*k*pi[1]*pi[1]);records=[]
for f in [OLD/'R104_R98_FINAL_26MODE.npz',O/'R105_R100_SEVEN_DISTINCT_UNWEIGHTED.npz',O/'R105_R100_SEVEN_DISTINCT_WEIGHTED.npz']:
 d=np.load(f); assert np.array_equal(d['m_orders'],np.arange(-12,14))
 for key,sgn in [('E_r',-1),('E_phi',1),('E_z',-1)]:assert np.array_equal(d[key][:12],sgn*d[key][24:12:-1])
 rows=[]
 for m in range(2,7):
  which='R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz' if m<=3 else 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz';P=t.exact_test(t.WITNESSES[which]);re,im,D,lo,hi=calc(d,mr,mz,m,P,k2);val=lo/D[1];n=math.isqrt((val*10**18).numerator//(val*10**18).denominator);assert F(n,10**9)**2<=val
  rows.append({'m':m,'real_numerator_interval':[str(a) for a in re],'imag_numerator_interval':[str(a) for a in im],'denominator_interval':[str(a) for a in D],'norm_numerator_squared_interval':[str(lo),str(hi)],'squared_lower_exact':str(val),'nanoV_lower':n,'per_mode_lower_V_m':math.sqrt(float(val))});print(f.name,m,math.sqrt(float(val)),flush=True)
 ss=2*sum(r['nanoV_lower']**2 for r in rows);micro=max(0,math.isqrt(ss)//1000-1);assert ss>(1000*micro)**2
 records.append({'file':f.name,'sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'rows':rows,'global_strict_lower_microV':micro,'signed_square_sum_nanoV2':ss});print('global strict lower microV/m',micro,flush=True)
(O/'R105_FULL_EXACT_WITNESS_INTERVALS.json').write_text(json.dumps(records,indent=2))

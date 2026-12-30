"""Exact replay of the 15 previously unfinished R105 witness intervals.
Uses common-denominator integer bilinear contractions, not float rounding.
Standalone from the archive; outputs to R106_AUDIT/results.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from fractions import Fraction as F
from math import lcm,isqrt
from functools import lru_cache
import sys,hashlib,json,time,numpy as np
sys.set_int_max_str_digits(0)
BASE=Path(__file__).resolve().parents[2]
R94=BASE/'QLENS_R94_20261107'; O=BASE/'R106_AUDIT/results'; O.mkdir(parents=True,exist_ok=True)
sys.path[:0]=[str(R94/x) for x in ['R90_EXTENSION','R87_EXTENSION','R94_EXTENSION']]
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments,pi_iv,add_iv,scale_iv,mul_iv,minabs
from r94_two_witness_exact_lite import calc as old_calc

def integerize(a):
    q=np.array([F(x) for x in np.asarray(a).ravel()],dtype=object);d=lcm(*(x.denominator for x in q));return np.array([x.numerator*(d//x.denominator) for x in q],dtype=object).reshape(np.shape(a)),d

def main():
    start=time.monotonic()
    card=R94/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'; c=np.load(card)
    specs={}; rpow=set();zpow=set()
    for s in range(2,7):
        name='R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz' if s<=3 else 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'
        P=t.exact_test(t.WITNESSES[name]); H,K,K1=t.poly_components(P,s)
        for poly in (P,H,K,K1):
            for p,q in poly:rpow.update([s+2*p,s+2*p+2]);zpow.add(q)
        specs[s]=(P,H,K,K1,t.exact_D(P,H,K,K1,s))
    # No unused high powers: exact integration is unchanged for every needed power.
    mr=cardinal_moments(c['rcard_c'],c['rcard_x'],F(1,40),F(0),F(1),sorted(rpow)); mz=cardinal_moments(c['zcard_c'],c['zcard_x'],F(1,200),F(-1),F(1),sorted(zpow))
    R={p:integerize(v) for p,v in mr.items()};Z={p:integerize(v) for p,v in mz.items()}
    pi=pi_iv();k=F(60_000_000_000,299_792_458);k2=(k*k*pi[0]*pi[0],k*k*pi[1]*pi[1]);print('exact moments ready',round(time.monotonic()-start,2),flush=True)
    paths=[BASE/'R104_REPLAY/results/R104_R98_FINAL_26MODE.npz',BASE/'R105_RECONSTRUCTION/results/R105_R100_SEVEN_DISTINCT_UNWEIGHTED.npz',BASE/'R105_RECONSTRUCTION/results/R105_R100_SEVEN_DISTINCT_WEIGHTED.npz']
    records=[]; crosschecks=0
    for f in paths:
      with np.load(f) as d0:d={k:d0[k] for k in ('m_orders','E_r','E_phi','E_z')}
      assert np.array_equal(d['m_orders'],np.arange(-12,14));
      for key,sgn in [('E_r',-1),('E_phi',1),('E_z',-1)]:assert np.array_equal(d[key][:12],sgn*d[key][24:12:-1])
      rows=[]
      for s,(P,H,K,K1,(D0,D1,D2)) in specs.items():
        D=add_iv(add_iv((D0,D0),scale_iv(k2,D1)),scale_iv(mul_iv(k2,k2),D2));assert D[0]>0
        ints={}
        for label,key in [('r','E_r'),('p','E_phi')]:
          ar=d[key][s+12];ints[label]=[integerize(np.vectorize(lambda x:F.from_float(float(x)),otypes=[object])(v)) for v in (ar.real,ar.imag)]
        @lru_cache(None)
        def mom(field,p,q,chi):
          rv,rd=R[s+2*p+chi]; zv,zd=Z[q];return tuple(F(2*int(rv@a@zv),rd*ad*zd) for a,ad in ints[field])
        chi=(-t.BETA/(1+t.DELTA*t.DELTA),t.BETA*t.DELTA/(1+t.DELTA*t.DELTA));nim=(F(0),F(-s));neg=(F(-1),F(0))
        n0=n1=t.Z
        for (p,q),v in H.items():n0=t.cadd(n0,t.cmul(t.cmul(nim,t.cconj(v)),mom('r',p,q,0)))
        for (p,q),v in K.items():n0=t.cadd(n0,t.cmul(t.cmul(neg,t.cconj(v)),mom('p',p,q,0)))
        for label,poly,fac in [('r',P,nim),('p',K1,neg)]:
          for (p,q),v in poly.items():
            wt=t.cmul(fac,t.cconj(v));n1=t.cadd(n1,t.cmul(wt,mom(label,p,q,0)));n1=t.cadd(n1,t.cmul(t.cmul(wt,chi),mom(label,p,q,2)))
        re=add_iv((n0[0],n0[0]),scale_iv(k2,n1[0]));im=add_iv((n0[1],n0[1]),scale_iv(k2,n1[1]));lo=minabs(re)**2+minabs(im)**2;hi=max(map(abs,re))**2+max(map(abs,im))**2;val=lo/D[1]
        # Crosscheck one mode with the unchanged direct Fraction contraction.
        if s==2:
          assert (re,im,D,lo,hi)==old_calc(d,mr,mz,s,P,k2);crosschecks+=1
        n=isqrt((val*10**18).numerator//(val*10**18).denominator);assert F(n,10**9)**2<=val
        rows.append(dict(m=s,real_numerator_interval=list(map(str,re)),imag_numerator_interval=list(map(str,im)),denominator_interval=list(map(str,D)),norm_numerator_squared_interval=[str(lo),str(hi)],nanoV_lower=n,per_mode_lower_V_m=float(val)**.5))
        print(f.name,s,n,flush=True)
      ss=2*sum(r['nanoV_lower']**2 for r in rows);micro=max(0,isqrt(ss)//1000-1);assert ss>(1000*micro)**2
      records.append(dict(file=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),rows=rows,global_strict_lower_microV=micro,signed_square_sum_nanoV2=ss,goal_rejected=ss>(13000)**2))
      print('global lower',micro,flush=True)
    result=dict(scope='Exact rational whole-domain lower bounds for actual saved fields; not upper bounds.',basis_sha256=hashlib.sha256(card.read_bytes()).hexdigest(),integer_contraction_identity='2*(r_int.T @ E_int @ z_int)/(r_den*E_den*z_den)',legacy_direct_fraction_crosschecks=crosschecks,records=records,elapsed_seconds=round(time.monotonic()-start,3))
    (O/'R106_FULL_EXACT_WITNESS_INTERVALS.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',crosschecks,'direct fraction crosschecks',result['elapsed_seconds'],flush=True)
if __name__=='__main__':main()

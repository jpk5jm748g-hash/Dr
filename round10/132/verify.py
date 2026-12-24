#!/usr/bin/env python3
"""Pool shard JSONs per (s, twist): stable-well and outside fractions, transition rate with a
Poisson (Garwood) 95% interval, lifted-phase increment variance / (2 lag) per lag. For s=1 with
zero transitions report the 95% upper rate 3.689/T. Fit ln(rate) against 1/s (Arrhenius form)
over s with >= 10 transitions. Numerical estimates only. Exit 1 if no shard output."""
import sys,json,glob,math
from collections import defaultdict
def garwood(k,T):
    # chi-square quantiles via Wilson-Hilferty (adequate for reporting)
    def chi2q(p,df):
        if df<=0: return 0.
        z={0.025:-1.959964,0.975:1.959964}[p]; return df*(1-2/(9*df)+z*math.sqrt(2/(9*df)))**3
    return (chi2q(0.025,2*k)/2/T if k>0 else 0., chi2q(0.975,2*k+2)/2/T)
G=defaultdict(list)
for f in glob.glob(sys.argv[1]+'/**/r_s*.json',recursive=True):
    try: d=json.load(open(f))
    except Exception as e: print('unreadable',f,e); continue
    G[(d['s'],d['twist'])].append(d)
if not G: print('FAIL: no output'); sys.exit(1)
fit=defaultdict(list)
for (s,tw),L in sorted(G.items()):
    T=sum(d['sim_time_s'] for d in L); k=sum(d['transitions'] for d in L)
    occ=[sum(d['occ'][i] for d in L)/T for i in range(3)]; out=sum(d['outside'] for d in L)/T
    lo,hi=garwood(k,T)
    D=[]
    for l in range(len(L[0]['lags_ns'])):
        c=sum(d['incr_count'][l] for d in L); D.append(sum(d['incr_sq_sum'][l] for d in L)/c/(2*L[0]['lags_ns'][l]*1e-9) if c else None)
    nf=sum(1 for d in L if not d['final'])
    print(f"{'twist' if tw else 'ring '} s={s:g} shards={len(L)} partial={nf} T={T:.4e}s wells={['%.6f'%o for o in occ[:L[0]['wells']]]} outside={out:.3e} transitions={k} rate={k/T:.4e}/s CI95=[{lo:.3e},{hi:.3e}] D(lag)={['%.3e'%x if x else '-' for x in D]} rad^2/s")
    if k>=10: fit[tw].append((1/s,math.log(k/T)))
for tw,P in fit.items():
    if len(P)>=2:
        n=len(P); mx=sum(p[0] for p in P)/n; my=sum(p[1] for p in P)/n
        b=sum((p[0]-mx)*(p[1]-my) for p in P)/sum((p[0]-mx)**2 for p in P); a=my-b*mx
        print(f"{'twist' if tw else 'ring '} Arrhenius fit ln(rate)=a+b/s: a={a:.3f} b={b:.1f}; extrapolated log10 rate at s=1: {(a+b)/math.log(10):.1f} (extrapolation, not a certificate)")
print('PASS')

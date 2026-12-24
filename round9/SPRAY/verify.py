"""Acceptance for round9/SPRAY. For every case file: parse METRIC/FLUX lines,
report the last time reached (0.075 = completed), the max split-flux step residual,
and the max exact-ledger defect |v-v0-regrid-between-pending|/v0. Exit 0 iff every
present case has >=1 METRIC line and ledger defect <= 1e-9."""
import sys, glob, os, re
d=sys.argv[1]; ok=True; n=0
for fn in sorted(glob.glob(os.path.join(d,'*.txt'))):
    if os.path.basename(fn).startswith(('SHA','verify')): continue
    met=[l for l in open(fn,errors='replace') if l.startswith('METRIC')]
    flx=[l for l in open(fn,errors='replace') if l.startswith('FLUX')]
    if not met: print(os.path.basename(fn),'NO METRIC LINES'); ok=False; continue
    g=lambda l,k: float(re.search(r'\b%s=([^ ]+)'%k,l).group(1))
    tmax=max(g(l,'t') for l in met); led=max(g(l,'ledger') for l in met)
    res=max((g(l,'maxstepres') for l in flx),default=float('nan'))
    rel=g(met[-1],'rel')
    st=open(fn[:-4]+'.status').read().strip() if os.path.exists(fn[:-4]+'.status') else '?'
    done='COMPLETE' if tmax>=0.075-1e-9 else 'PARTIAL'
    print('%-18s %s t_last=%.4f rel_volume=%.3e ledger=%.3e max_step_flux_residual=%.3e %s'%(os.path.basename(fn),done,tmax,rel,led,res,st))
    n+=1
    if not led<=1e-9: ok=False
print('cases',n,'PASS' if ok and n>0 else 'FAIL'); sys.exit(0 if ok and n>0 else 1)

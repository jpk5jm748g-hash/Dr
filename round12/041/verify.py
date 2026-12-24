import json,sys
from flint import arb
r=json.load(open(sys.argv[1]))
fl={'source':0.0107633674,'escape':0.0030814318,'absorption':0.0076819356,'fraction':0.28628882}
ok=True
for k,v in fl.items():
    b=arb(r[k]); lo=float(b.lower()); hi=float(b.upper())
    good=(hi-lo)<1e-12 and abs((lo+hi)/2-v)<6e-11*(1 if k!='fraction' else 1)
    print(k,r[k],'table',v,'OK' if good else 'MISMATCH'); ok&=good
sys.exit(0 if ok else 1)

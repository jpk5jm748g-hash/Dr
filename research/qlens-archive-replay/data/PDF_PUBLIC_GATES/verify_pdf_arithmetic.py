"""Re-evaluates only publicly printed integer comparisons in R99/R100 PDF.
This is NOT a substitute for field-dependent exact moment certificates.
"""
import json
from pathlib import Path
R99={'bounds_positive_m':[219,27,67,93,53], 'target_microvolt':358, 'sum_squares_double':129274}
R100_WG={'bounds_positive_m':[11,5,1,0,0], 'target_microvolt':13, 'sum_squares_double':294}
R100_RB={'bounds_positive_m':[54,151,367,303,173], 'target_microvolt':750, 'sum_squares_double':564288}
for r in [R99,R100_WG,R100_RB]:
    assert 2*sum(v*v for v in r['bounds_positive_m'])==r['sum_squares_double']
    assert r['sum_squares_double']>r['target_microvolt']**2
f=Path(__file__).with_suffix('.json')
f.write_text(json.dumps({'R99':R99,'R100_weak':R100_WG,'R100_reduced_basis':R100_RB,
  'WARNING':'Only printed public integer gates. Missing input-specific exact moment files and original original NPZ cannot be recovered from integer arithmetic alone.'},indent=2)+'\n')
print('Printed-paper integer gates PASS (not full input-field certification)')

"""A24: write core24.h (binary64 model constants as exact hex-float literals) from core24.json (extract24.py)."""
import json, sys
d = json.load(open(sys.argv[1])); o = []
def arr(name, v): o.append('static const double %s[%d] = {%s};' % (name, len(v), ','.join(v)))
for k in ['F0', 'W0', 'L_PAD', 'ell', 'K', 'L', 'R1', 'C1', 'R2', 'SIGMA', 'a', 'b', 'MU0', 'EPS0']:
    o.append('static const double C_%s = %s;' % (k, d[k]))
assert len(set(d['chip_L'])) == 1 and len(set(d['chip_C'])) == 1
o.append('static const double C_chipL = %s, C_chipC = %s;' % (d['chip_L'][0], d['chip_C'][0]))
o.append('static const int STUB0 = %d, STUB1 = %d;' % tuple(d['STUB_IDS']))
arr('LINre', [x for r in d['LIN_re'] for x in r]); arr('LINim', [x for r in d['LIN_im'] for x in r])
arr('Bm', [x for r in d['B'] for x in r]); arr('TAPm', [x for r in d['TAP'] for x in r]); arr('CPv', d['CP'])
o.append('#define NREF %d' % len(d['core_refs']))
o.append('static const double REFS[NREF][5] = {%s};' % ','.join('{%r,%r,%r,%r,%r}' % (r['f'], *r['S11'], *r['S21']) for r in d['core_refs']))
open(sys.argv[2], 'w').write('\n'.join(o) + '\n')
print('ok')

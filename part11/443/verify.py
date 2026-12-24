"""Check the Arb enclosures against the printed decimals of Tables 6 and 7 (book pp. 5380, 5382).
A printed value with k decimals PASSES if the whole enclosure lies within half a unit of its last digit."""
import json, glob, sys, re
from fractions import Fraction as Fr
def ball(s):
    m = re.match(r'\[\s*([-+0-9.eE]+)\s*\+/-\s*([-+0-9.eE]+)\s*\]', s)
    if m: return Fr(m.group(1)), Fr(m.group(2))
    return Fr(s), Fr(0)          # exact value printed without radius
def check(name, enc, printed):
    m, r = ball(enc); k = len(printed.split('.')[1]) if '.' in printed else 0
    v = Fr(printed); half = Fr(1, 2 * 10 ** k)
    ok = (m - r >= v - half) and (m + r <= v + half)
    print('%-22s printed %-14s enclosure %s  %s' % (name, printed, enc, 'PASS' if ok else 'FAIL'))
    return ok
P6 = {5: ('9.6375353', '2322.69293', '123450.683', '52.43728'), 10: ('2.3094747', '646.00781', '122381.387', '7.92110'),
      20: ('-0.2573284', '164.57358', '122302.394', '0.55555'), 40: ('-0.1467656', '33.79799', '122304.175', '0.02356')}
P7 = {5: ('2029.5941', '123433.9982', '0.1964513', '98.5201'), 10: ('641.9078', '122379.7039', '0.1947733', '94.0894'),
      20: ('165.7485', '122302.2816', '0.1946501', '78.6446'), 40: ('39.1783', '122304.1683', '0.1946531', '32.8205')}
allok = True; seen = 0
for f in sorted(glob.glob(sys.argv[1] + '/result_D*_*.json')):
    r = json.load(open(f)); D = r['D']; seen += 1
    print('== D = %d m, mu0 %s, %.0f s' % (D, r['mu0'], r['seconds']))
    z11, z21 = r['Z11'], r['Z21']
    for nm, enc, pr in [('Re Z11', z11[0], '19.8171381'), ('Im Z11', z11[1], '-122304.419'),
                        ('Re Z21', z21[0], P6[D][0]), ('Im Z21', z21[1], P6[D][1]),
                        ('RL* (R5)', r['RL'], P6[D][2]), ('100 eta* (R5)', r['eta_res_pct'], P6[D][3]),
                        ('r* (R6)', r['r_star'], P7[D][0]), ('x* (R6)', r['x_star'], P7[D][1]),
                        ('L* (R6)', r['L_star_H'], P7[D][2]), ('100 eta* (R6)', r['eta_cplx_pct'], P7[D][3])]:
        allok &= check(nm, enc, pr)
print('shards read:', seen, ' OVERALL:', 'PASS' if (allok and seen == 8) else 'NOT ALL PASS')

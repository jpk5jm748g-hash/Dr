#!/usr/bin/env python3
"""Verdict for round10/B4. Usage: verify.py <logs_dir>"""
import sys, json, glob, os
hits = sorted(glob.glob(os.path.join(sys.argv[1], '**', 'b4_*.json'), recursive=True))
ok = bool(hits)
for h in hits:
    d = json.load(open(h))
    print(os.path.basename(h), 'N=%d wall < %.9f nm, volt < %.9f V' % (d['N_phase'], d['wall_upper_nm'], d['volt_upper_V']),
          'hypothesis (1) holds:', d['hyp1_wall_lt_23.602898'] and d['hyp1_volt_lt_0.40613850'])
    ok &= d['hyp1_wall_lt_23.602898'] and d['hyp1_volt_lt_0.40613850'] and d['max_E_inf'] < 1e-6 and d['max_W_rowsum'] < 1
print('VERDICT:', 'PASS' if ok else 'FAIL')

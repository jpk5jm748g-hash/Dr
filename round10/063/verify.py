#!/usr/bin/env python3
"""Verdict for round10/063. Usage: verify.py <logs_dir>"""
import sys, json, glob, os
logs = sys.argv[1]
def get(name):
    h = sorted(glob.glob(os.path.join(logs, '**', name), recursive=True))
    return json.load(open(h[0])) if h else None
lo, up = get('lower.json'), get('upper.json')
ok = bool(lo and up)
if lo: print('lower: archived 24.234 mV passes again:', lo.get('archived_lo_passes'), ' certified r* >', lo['r_lo_nV'] * 1e-6, 'mV', ' complete:', lo.get('complete'))
if up: print('upper: explicit violating point', up.get('critical_point'), ' r* <=', up['r_hi_nV'] * 1e-6, 'mV', ' complete:', up.get('complete'))
if ok:
    ok = lo.get('archived_lo_passes') is True and lo['r_lo_nV'] < up['r_hi_nV']
    print('bracket width (uV):', (up['r_hi_nV'] - lo['r_lo_nV']) * 1e-3)
print('VERDICT:', 'PASS' if ok else 'FAIL')

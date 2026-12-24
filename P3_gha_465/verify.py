# usage: python3 verify.py coq.log lean.log  -> PASS iff all six OK markers present
import sys,re
txt=''.join(open(f,errors='replace').read() for f in sys.argv[1:])
need=[f'COQ_OK R{n}' for n in (7,8,9)]+[f'LEAN_OK R{n}' for n in (7,8,9)]
miss=[m for m in need if m not in txt]
print('PASS' if not miss else 'FAIL missing '+', '.join(miss))

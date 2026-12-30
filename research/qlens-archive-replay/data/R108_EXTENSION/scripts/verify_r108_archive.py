#!/usr/bin/env python3
"""Verify all input archive members and the appended R108 data against manifest.
Run against the extracted archive root before replaying any scripts."""
from pathlib import Path
import hashlib,csv
ROOT=Path(__file__).resolve().parents[2]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
for name in ['R107_INPUT_SHA256.tsv','R108_NEW_SHA256.tsv']:
 with (ROOT/'R108_EXTENSION'/name).open(newline='',encoding='utf-8') as f:
  rows=list(csv.DictReader(f,delimiter='\t'))
 for r in rows:assert sha(ROOT/r['path'])==r['sha256'],r['path']
 print('PASS',name,len(rows))

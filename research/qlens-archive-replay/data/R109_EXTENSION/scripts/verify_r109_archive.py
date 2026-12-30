#!/usr/bin/env python3
from pathlib import Path
import csv,hashlib
root=Path(__file__).resolve().parents[2];base=root/'R109_EXTENSION'
for name in ('R108_INPUT_SHA256.tsv','R109_NEW_SHA256.tsv'):
 rows=list(csv.DictReader((base/name).open(encoding='utf-8'),delimiter='\t'))
 for r in rows:
  p=root/r['path'];h=hashlib.sha256()
  with p.open('rb') as f:
   for b in iter(lambda:f.read(1<<20),b''):h.update(b)
  assert p.stat().st_size==int(r['bytes']) and h.hexdigest()==r['sha256'],r['path']
 print('PASS',name,len(rows))

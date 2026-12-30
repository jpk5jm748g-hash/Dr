from pathlib import Path
import hashlib,csv,json
ROOT=Path(__file__).resolve().parents[1]
manifest=ROOT/'R104_REPLAY/R104_SHA256_MANIFEST.tsv'
with manifest.open() as f:
 for row in csv.DictReader(f,delimiter='\t'):
  p=ROOT/row['relative_path'];assert p.is_file(),p;assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256'],p
print('PASS R104 manifest')

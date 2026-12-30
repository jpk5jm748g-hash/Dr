#!/usr/bin/env python3
"""Q-LENS R36 cumulative builder + exact preservation and ZIP hash checks."""
from pathlib import Path
import hashlib, json, shutil, zipfile
from pypdf import PdfReader,PdfWriter
SRC=Path('/mnt/data/QLENS_R35_20261031_SLIM_CUMULATIVE.pdf')
NEW=Path('/mnt/data/QLENS_R36_20261101_SLIM_CUMULATIVE.pdf')
EXT=Path('/mnt/data/qlens_r36_work')
R35ROOT=EXT/'QLENS_R35_20261031'
ROOT=EXT/'QLENS_R36_20261101'
ZIPP=Path('/mnt/data/QLENS_R36_20261101_SLIM_CUMULATIVE.zip')
SUP=EXT/'R36_VECTOR_MAXWELL_SUPPLEMENT_EN.pdf'

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()

# Merge existing PDF page objects without replacing, rasterizing or altering their page contents.
old=PdfReader(str(SRC)); sup=PdfReader(str(SUP)); assert len(old.pages)==272 and len(sup.pages)==7
writer=PdfWriter();writer.append(old);writer.append(sup)
writer.add_metadata({'/Title':'Q-LENS R36 Cumulative Authority (R35 preserved + R36)','/Author':'Han Jae Jun', '/Subject':'Maxwell full-vector pre-experimental verification; synthetic only'})
with NEW.open('wb') as f:writer.write(f)
merged=PdfReader(str(NEW));assert len(merged.pages)==279
for n in range(272):
 p=old.pages[n];q=merged.pages[n]
 c1=p.get_contents();c2=q.get_contents()
 assert (c1.get_data() if c1 else b'') == (c2.get_data() if c2 else b''), ('content_stream',n)
 assert p.extract_text()==q.extract_text(), ('text',n)
print('PRESERVED 272/272; SUPPLEMENT 7; TOTAL 279')
# Slim ZIP: retain all original unique file bytes except superseded root cumulative PDF.
if ROOT.exists():shutil.rmtree(ROOT)
ROOT.mkdir()
for f in sorted(R35ROOT.rglob('*')):
 if not f.is_file():continue
 rel=f.relative_to(R35ROOT)
 if str(rel)=='QLENS_R35_20261031_SLIM_CUMULATIVE.pdf':continue
 target=ROOT/rel;target.parent.mkdir(parents=True,exist_ok=True)
 shutil.copy2(f,target)
shutil.copy2(NEW,ROOT/NEW.name)
rd=ROOT/'R36_EXTENSION';rd.mkdir()
files=['R36_VECTOR_MAXWELL_SUPPLEMENT_EN.tex','r36_vector_verifier.py','r36_audit_and_plot.py','R36_NUMERICAL_CERTIFICATE.json','R36_TE_TM_GRID.png','R36_ANGULAR_TAIL.png','R36_VERIFY_LOG.txt','R36_AUDIT_LOG.txt','R36_STATUS_KO.md','R36_BUILD_SPEC_EN.md','R36_ACCEPTANCE_MATRIX.csv','README_REPRODUCE_R36.md','r36_package.py','R36_LATEX_PASS3.log']
for f in files:shutil.copy2(EXT/f,rd/f)
stat=dict(date_KST='2026-11-01',parent_R35_sha256=sha(SRC),R36_pdf_sha256=sha(NEW),parent_pages=272,append_pages=7,total_pages=279,integrity_preserved_pages=272,addendum_claim='m0 TM finite-box benchmark, exact angular vector harmonics and input bound',experiment='none')
(rd/'R36_INTEGRITY.json').write_text(json.dumps(stat,indent=2))
# All-archive SHA hashes; the current manifest itself excluded from its own entries.
manifest=ROOT/'SHA256_MANIFEST_R36.txt'
body='# Q-LENS R36 archive inventory. Legacy manifests retained verbatim for provenance.\n# Only current ZIP root PDF is the latest cumulative PDF.\n'
for f in sorted(ROOT.rglob('*')):
 if f.is_file() and f!=manifest:
  body+=f'{sha(f)}  {f.stat().st_size:>12}  {f.relative_to(ROOT)}\n'
manifest.write_text(body)
# Zip with unique paths, then verify CRC and hashed content against current manifest.
with zipfile.ZipFile(ZIPP,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
 for f in sorted(ROOT.rglob('*')):
  if f.is_file():z.write(f, arcname=str(f.relative_to(ROOT.parent)))
with zipfile.ZipFile(ZIPP) as z:
 assert z.testzip() is None
 members=z.namelist();assert len(set(members))==len(members)
 for f in ROOT.rglob('*'):
  if not f.is_file():continue
  key=str(f.relative_to(ROOT.parent));assert hashlib.sha256(z.read(key)).hexdigest()==sha(f),key
print('ZIP PASSED',ZIPP,'items',len(members))
print('PDF sha256',sha(NEW),'zip sha256',sha(ZIPP))

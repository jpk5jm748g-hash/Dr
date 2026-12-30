#!/usr/bin/env python3
"""Build a slim non-nested R29 ZIP with unchanged cumulative PDF and source audit manifest."""
from pathlib import Path
import zipfile, hashlib, shutil, json

root=Path('/mnt/data')
work=root/'qlens_r29_work'
original=root/'qlens_check'/'QLENS_R28_20261031'
pdf=root/'QLENS_R29_20261031_SLIM_CUMULATIVE.pdf'
output=root/'QLENS_R29_20261031_SLIM_CUMULATIVE.zip'
assert pdf.is_file() and original.is_dir()
base='QLENS_R29_20261031'
files={}
files[f'{base}/QLENS_R29_20261031_SLIM_CUMULATIVE.pdf']=pdf
for f in sorted(original.rglob('*')):
 if not f.is_file():continue
 if f.name=='QLENS_R28_20261031_CUMULATIVE.pdf':continue # exact first 214 pages are integrated into R29 cumulative.
 if f.suffix in ('.aux','.toc','.out','.synctex.gz'):continue
 files[f'{base}/R28_PRESERVED/{f.relative_to(original).as_posix()}']=f
for name in ['R29_MAIN.tex','R29_MAIN.pdf','R29_STATUS_KO.md','R29_BUILD_SPEC_EN.md',
             'README_REPRODUCE_R29.md','R29_VERIFICATION_REPLAY_LOG.txt',
             'r29_verifier.py','r29_exact_audit.py','r29_build_package.py']:
 f=work/name
 assert f.is_file(),name
 files[f'{base}/R29_EXTENSION/{name}']=f
for directory in ['data','figures']:
 for f in sorted((work/directory).rglob('*')):
  if f.is_file():
   files[f'{base}/R29_EXTENSION/{directory}/{f.relative_to(work/directory).as_posix()}']=f

orig_zip=root/'QLENS_R28_20261031_SLIM_CUMULATIVE.zip'
orig_pdf=original/'QLENS_R28_20261031_CUMULATIVE.pdf'
meta={
 'classification':'Theory-and-simulation cumulative R29; no fabricated apparatus',
 'pdf_pages':223,
 'preserved_r28_pages':214,
 'appended_r29_pages':9,
 'r28_original_zip_sha256':hashlib.sha256(orig_zip.read_bytes()).hexdigest(),
 'r28_original_cumulative_pdf_sha256':hashlib.sha256(orig_pdf.read_bytes()).hexdigest(),
 'r29_cumulative_pdf_sha256':hashlib.sha256(pdf.read_bytes()).hexdigest(),
 'r28_full_original_pdf_is_the_render_identical_prefix':'Pages 1 to 214 of the R29 cumulative PDF',
 'note':'Old R28 checksum manifest is historical; old PDF intentionally not separately duplicated.'}
metadata=json.dumps(meta,ensure_ascii=False,indent=2).encode() + b'\n'

# Build SHA list for all actual content and metadata, except manifest itself.
entries=[]
for name,f in sorted(files.items()):
 entries.append((name,hashlib.sha256(f.read_bytes()).hexdigest()))
meta_name=f'{base}/R29_PACKAGE_ORIGINS.json'
entries.append((meta_name,hashlib.sha256(metadata).hexdigest()))
manifest='\n'.join(f'{h}  {name}' for name,h in sorted(entries))+'\n'
output.unlink(missing_ok=True)
with zipfile.ZipFile(output,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as z:
 for name,f in sorted(files.items()):z.write(f,name)
 z.writestr(meta_name,metadata)
 z.writestr(f'{base}/SHA256_MANIFEST.txt',manifest)

with zipfile.ZipFile(output) as z:
 assert z.testzip() is None
 names=z.namelist()
 assert len(names)==len(files)+2
 assert not any(x.endswith('.zip') for x in names)
 for name,h in entries:
  assert hashlib.sha256(z.read(name)).hexdigest()==h
 assert z.read(f'{base}/QLENS_R29_20261031_SLIM_CUMULATIVE.pdf')==pdf.read_bytes()
print(json.dumps({'zip_path':str(output),'zip_sha256':hashlib.sha256(output.read_bytes()).hexdigest(),
 'pdf_sha256':meta['r29_cumulative_pdf_sha256'], 'files':len(names),
 'compressed_mb':round(output.stat().st_size/1e6,3),
 'pdf_mb':round(pdf.stat().st_size/1e6,3),'source_r28_pages':214,'new_pages':9,'total_pages':223},indent=2))

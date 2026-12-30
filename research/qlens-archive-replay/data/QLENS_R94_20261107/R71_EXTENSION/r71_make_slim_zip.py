#!/usr/bin/env python3
"""Make slim R71 cumulative ZIP preserving every R70 byte except superseded cumulative PDF."""
from zipfile import ZipFile,ZIP_DEFLATED
from pathlib import Path
import hashlib,json
W=Path(__file__).resolve().parent;B=Path('/mnt/data')
oldzip=B/'QLENS_R70_20261105_SLIM_CUMULATIVE.zip'
newzip=B/'QLENS_R71_20261105_SLIM_CUMULATIVE.zip'
oldroot='QLENS_R70_20261105/';newroot='QLENS_R71_20261105/'
new_map={
 'QLENS_R71_20261105_CUMULATIVE.pdf': B/'QLENS_R71_20261105_CUMULATIVE.pdf',
 'QLENS_R71_20261105_STATUS_KO.txt': W/'R71_STATUS_KO.txt',
 'README_R71_CUMULATIVE.md': W/'README_R71_CUMULATIVE.md',
}
for fn in [
 'QLENS_R71_EXECUTED_FINITE_T_STATIC_INTEGRALS_EN.tex',
 'r71_exact_exterior_static.py','r71_exact_full_static_exterior.py',
 'r71_independent_exterior_quadrature.py','r71_independent_full_static.py','r71_interior_m0_duffy.py',
 'R70_FROZEN_R67_ALL_MODES.npz','R70_FROZEN_R69_CARDINAL_SPLINES.npz',
 'R70_STATIC_GAUSSIAN_TAIL_CERTIFICATE.json',
 'R71_EXTERIOR_27MODE_FINITE_T_CERTIFICATE.json',
 'R71_FULL_STATIC_27MODE_FINITE_T_CERTIFICATE.json',
 'R71_LEGENDRE_CONVERGENCE.json',
 'R71_INDEPENDENT_DIRECT_3D_DIAGNOSTIC.json',
 'R71_INDEPENDENT_FULL_STATIC_DIRECT_QUADRATURE.json',
 'R71_INTERIOR_M0_DUFFY_DIAGNOSTIC.json',
 'R71_EXACT_POLARIZATION_REPLAY.log','R71_EXACT_FULL_STATIC_REPLAY.log',
 'R71_PAGE_INTEGRITY.json', 'r71_build_cumulative.py','r71_make_slim_zip.py',
]:new_map['R71_EXTENSION/'+fn]=W/fn
renames={'SHA256_MANIFEST_R70.txt':'R70_EXTENSION/R70_SHA256_MANIFEST_LEGACY.txt','QLENS_R70_20261105_STATUS_KO.txt':'R70_EXTENSION/R70_STATUS_KO_LEGACY.txt'}
hashes={}
with ZipFile(oldzip,'r') as orig,ZipFile(newzip,'w',compression=ZIP_DEFLATED,compresslevel=6,allowZip64=True) as out:
 for info in orig.infolist():
  if info.is_dir():continue
  assert info.filename.startswith(oldroot),info.filename
  suffix=info.filename[len(oldroot):]
  if suffix=='QLENS_R70_20261105_CUMULATIVE.pdf':continue
  suffix=renames.get(suffix,suffix)
  name=newroot+suffix
  dat=orig.read(info)
  out.writestr(name,dat,compress_type=ZIP_DEFLATED,compresslevel=6)
  assert name not in hashes
  hashes[name]=hashlib.sha256(dat).hexdigest()
 for suffix,local in new_map.items():
  assert local.is_file(),str(local)
  name=newroot+suffix
  assert name not in hashes,name
  dat=local.read_bytes()
  out.writestr(name,dat,compress_type=ZIP_DEFLATED,compresslevel=6)
  hashes[name]=hashlib.sha256(dat).hexdigest()
 manifest=''.join(f'{hashes[name]}  {name}\n' for name in sorted(hashes))
 out.writestr(newroot+'SHA256_MANIFEST_R71.txt',manifest.encode(),compress_type=ZIP_DEFLATED,compresslevel=6)
with ZipFile(newzip) as check:
 assert check.testzip() is None
 allnames=check.namelist()
 assert len(allnames)==len(hashes)+1 and len(allnames)==len(set(allnames))
 assert len([s for s in allnames if s.endswith('.pdf')])==1
 for fn,expected in hashes.items():
  assert hashlib.sha256(check.read(fn)).hexdigest()==expected,fn
 assert check.read(newroot+'SHA256_MANIFEST_R71.txt').decode()==manifest
status={'date_KST':'2026-11-05','cumulative_pdf_pages':424,'old_pdf_pages_preserved':421,'new_appendix_pages':3,'cumulative_pdf_sha256':hashlib.sha256((B/'QLENS_R71_20261105_CUMULATIVE.pdf').read_bytes()).hexdigest(),'zip_sha256':hashlib.sha256(newzip.read_bytes()).hexdigest(),'sha256_manifest_entries':len(hashes),'zip_entries_total':len(hashes)+1,'zip_crc_test':'PASS','manifest_sha256_all_files':'PASS','only_one_pdf_in_zip':True,'static_27mode_exterior_finite_T_integral':'CLOSED','original_interior_full_Maxwell_residual':'NOT CLOSED'}
(B/'QLENS_R71_20261105_INTEGRITY.json').write_text(json.dumps(status,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(status,ensure_ascii=False,indent=2));print('ZIP bytes',newzip.stat().st_size)

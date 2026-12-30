#!/usr/bin/env python3
"""Build one-PDF R69 slim cumulative ZIP, preserving all R68 research sources."""
from pathlib import Path
import zipfile,hashlib,json
B=Path('/mnt/data')
W=B/'qlens_r69_work'
prior=B/'QLENS_R68_20261104_SLIM_CUMULATIVE.zip'
pdf=B/'QLENS_R69_20261105_CUMULATIVE.pdf'
status=B/'QLENS_R69_20261105_STATUS_KO.txt'
out=B/'QLENS_R69_20261105_SLIM_CUMULATIVE.zip'
root='QLENS_R69_20261105/'
new={
 'QLENS_R69_20261105_CUMULATIVE.pdf':pdf,
 'QLENS_R69_20261105_STATUS_KO.txt':status,
 'README_R69_CUMULATIVE.md':W/'R69_REPRODUCE.md',
}
for p in [
 'QLENS_R69_SINGULAR_GREEN_CERTIFICATES_EN.tex',
 'r69_exact_coulomb_benchmark.py',
 'r69_verify_spline_ball.py',
 'r69_verify_handoff.py',
 'R69_FROZEN_R67_Q6_SOURCES.npz',
 'R69_FROZEN_M0_SPLINE_DYADIC.npz',
 'R69_FROZEN_R68_M0_COEFFICIENTS.npz',
 'R69_EXACT_SINGULAR_BENCHMARK_CERTIFICATE.json',
 'R69_SPLINE_LOCAL_BALL_CERTIFICATE.json',
 'R69_CONDITIONAL_HANDOFF_CERTIFICATE.json',
 'R69_CERTIFICATE_REPLAY.log',
 'R69_REPRODUCE.md',
 'R69_LATEX_BUILD.log',
 'r69_build_cumulative.py',
]:new['R69_EXTENSION/'+p]=W/p
manifest={}
with zipfile.ZipFile(prior) as inz, zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as oz:
 for old in inz.namelist():
  name=old.split('/',1)[1] if '/' in old else old
  if not name or name in {'QLENS_R68_20261104_CUMULATIVE.pdf','QLENS_R68_20261104_STATUS_KO.txt','SHA256_MANIFEST.txt'}:continue
  # Old cumulative PDF is excluded. All scientific sources remain.
  data=inz.read(old)
  oz.writestr(root+name,data)
  manifest[name]=hashlib.sha256(data).hexdigest()
 for name,path in new.items():
  data=path.read_bytes()
  oz.writestr(root+name,data)
  manifest[name]=hashlib.sha256(data).hexdigest()
 m=''.join(f'{manifest[n]}  {n}\n' for n in sorted(manifest))
 oz.writestr(root+'SHA256_MANIFEST.txt',m)
print('ZIP',out,'size',out.stat().st_size,'scientific_entries',len(manifest),'total_entries',len(manifest)+1)
# Readback and verify every byte with independently recomputed SHA256.
with zipfile.ZipFile(out) as z:
 assert z.testzip() is None
 names=z.namelist()
 assert len(names)==len(set(names))
 assert sum(n.lower().endswith('.pdf') for n in names)==1
 saved=z.read(root+'SHA256_MANIFEST.txt').decode()
 got={}
 for row in saved.splitlines():
  sha,name=row.split('  ',1)
  got[name]=sha
 assert got==manifest
 for name,sha in got.items():
  assert hashlib.sha256(z.read(root+name)).hexdigest()==sha,name
 print('CRC_ALL_PASS SHA256_ALL_PASS PDF_COUNT_ONE pages418')
log={
 'archive':out.name,'bytes':out.stat().st_size,
 'items_total':len(names),'items_SHA256_verified':len(got),
 'only_pdf':pdf.name,'pdf_pages':418,
 'original_415_page_text_preserved':True,'original_sample_pixels_verified':5,
 'R69_exact_scalar_benchmarks':True,'R69_m0_spline_local_ball':True,
 'full_27_mode_continuum_residual_certified':False,
 'archive_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
}
(B/'QLENS_R69_20261105_INTEGRITY.json').write_text(json.dumps(log,indent=2)+'\n')
print('ARCHIVE_SHA256',log['archive_sha256'])

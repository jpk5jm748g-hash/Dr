#!/usr/bin/env python3
"""Append 10 proved-model pages without modifying 233 inherited pages;
package one cumulative PDF and sources/logs/figures; no nested prior ZIPs.
"""
from pathlib import Path
import zipfile,shutil,hashlib,json,fitz,os
ROOT=Path('/mnt/data'); WORK=ROOT/'qlens_r31_work'
PREV_PDF=ROOT/'QLENS_R30_20261031_SLIM_CUMULATIVE.pdf'
PREV_ZIP=ROOT/'QLENS_R30_20261031_SLIM_CUMULATIVE.zip'
ADD_PDF=WORK/'R31_PROOFS_EN.pdf'
FINAL=ROOT/'QLENS_R31_20261031_SLIM_CUMULATIVE.pdf'
FINALZIP=ROOT/'QLENS_R31_20261031_SLIM_CUMULATIVE.zip'
VIDEO=ROOT/'QLENS_R31_20261031_SYNTHETIC_SCREEN_30FPS.mp4'
shutil.copy2(WORK/'QLENS_R31_SYNTHETIC_ENERGY_SCREEN_30FPS.mp4',VIDEO)

PACK=WORK/'package'/'QLENS_R31_20261031'
PACK.mkdir(parents=True,exist_ok=True)
def sha(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for buf in iter(lambda:f.read(1<<20),b''):h.update(buf)
 return h.hexdigest()

with zipfile.ZipFile(PREV_ZIP) as iz:
 bad=iz.testzip(); assert bad is None
 oldmem=[i for i in iz.infolist() if not i.is_dir()]
 for item in oldmem:
  rel=Path(*Path(item.filename).parts[1:])
  # Old cumulative PDF is fully preserved as the first 233 pages of the new one.
  if rel.name in {'QLENS_R30_20261031_SLIM_CUMULATIVE.pdf','SHA256_MANIFEST.txt'}:
   continue
  path=PACK/rel; path.parent.mkdir(parents=True,exist_ok=True)
  with iz.open(item) as src, path.open('wb') as dst: shutil.copyfileobj(src,dst)

with fitz.open(PREV_PDF) as old, fitz.open(ADD_PDF) as new:
 assert len(old)==233, len(old)
 assert len(new)==10, len(new)
 with fitz.open() as combined:
  combined.insert_pdf(old,links=True,annots=True)
  combined.insert_pdf(new,links=True,annots=True)
  combined.set_metadata({'title':'Q-LENS R31 - Cumulative Research Authority (R28-R31 preserved)',
                         'author':'Han Jae Jun',
                         'subject':'Verified standard-physics model proofs, counterexamples, experimental acceptance ledger; no hardware demonstration',
                         'keywords':'Glauber, Maxwell, quantum optics, plasma, imaging, inverse problem, R31'})
  combined.save(FINAL,garbage=3,deflate=True)

# Full 233-page inherited text & rendered pixel equality, not only sampled pages.
with fitz.open(PREV_PDF) as p, fitz.open(FINAL) as v:
 assert len(v)==243
 comparable=0
 m=fitz.Matrix(.55,.55)
 for j in range(len(p)):
  assert p[j].get_text()==v[j].get_text(), ('TEXT',j+1)
  assert p[j].rect==v[j].rect, ('DIM',j+1)
  a=p[j].get_pixmap(matrix=m,alpha=False,colorspace=fitz.csRGB)
  b=v[j].get_pixmap(matrix=m,alpha=False,colorspace=fitz.csRGB)
  assert (a.width,a.height,a.samples)==(b.width,b.height,b.samples),('RENDER',j+1)
  comparable+=1
 # Verify last page is appended text of the new supplement, and document endpoint is correct.
 assert 'Q-LENS R31' in v[233].get_text()
 assert 'Optics Letters' in v[-1].get_text() and '10.1364/OL.544786' in v[-1].get_text()

ext=PACK/'R31_EXTENSION'
ext.mkdir(parents=True,exist_ok=True)
for name in ['R31_PROOFS_EN.tex','R31_PROOFS_EN.pdf','R31_STATUS_KO.md','R31_BUILD_SPEC_EN.md','README_REPRODUCE_R31.md','R31_ACCEPTANCE_MATRIX.csv','r31_verifier.py','r31_screen_movie.py','r31_build_package.py']:
 shutil.copy2(WORK/name,ext/name)
(ext/'data').mkdir(exist_ok=True,parents=True)
for name in ['R31_VERIFICATION.json','R31_VIDEO_VERIFICATION.json']:
 shutil.copy2(WORK/'data'/name,ext/'data'/name)
(ext/'figures').mkdir(exist_ok=True,parents=True)
for name in ['R31_SYNTHETIC_4MODE_SCREEN.png','R31_SPATIAL_PHOTON_SNR.png','R31_SYNTHETIC_MONITOR_STILL.png']:
 shutil.copy2(WORK/'figures'/name,ext/'figures'/name)
(ext/'logs').mkdir(exist_ok=True,parents=True)
for name in ['R31_VERIFY_LOG.txt','R31_SCREEN_VIDEO_LOG.txt','R31_LATEX_PASS4.log']:
 shutil.copy2(WORK/'logs'/name,ext/'logs'/name)
for name in ['R31_REPLAY_R28.log','R31_REPLAY_R29.log','R31_REPLAY_R30.log']:
 shutil.copy2(ROOT/'qlens_r30_work'/name,ext/'logs'/name)
shutil.copy2(VIDEO,ext/VIDEO.name)
shutil.copy2(FINAL,PACK/FINAL.name)
integ={'date_kst':'2026-10-31','source_version':'R30',
 'source_r30_pdf_sha256':sha(PREV_PDF),'source_r30_zip_sha256':sha(PREV_ZIP),
 'source_r30_zip_members':len(oldmem),'prior_pages':233,'r31_extension_pages':10,'new_total_pages':243,
 'inherited_pages_text_equal':comparable,'inherited_pages_raster_equal':comparable,
 'pixmap_render_matrix_scale':.55,'new_pdf_sha256':sha(FINAL),'new_appendix_sha256':sha(ADD_PDF),
 'new_synthetic_video_sha256':sha(VIDEO),'video_frames':60,'video_fps':30,
 'old_archive_zips_embedded':False,'hardware_measured':False,'status':'PASS'}
(ext/'data'/'R31_PAGE_INTEGRITY.json').write_text(json.dumps(integ,indent=2)+'\n',encoding='utf8')
(PACK/'R31_PACKAGE_ORIGINS.json').write_text(json.dumps(integ,indent=2)+'\n',encoding='utf8')
sha_entries=[]
for p in sorted(PACK.rglob('*')):
 if p.is_file() and p.name!='SHA256_MANIFEST.txt':
  sha_entries.append(f'{sha(p)}  {p.relative_to(PACK).as_posix()}')
(PACK/'SHA256_MANIFEST.txt').write_text('\n'.join(sha_entries)+'\n',encoding='utf8')
with zipfile.ZipFile(FINALZIP,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as zz:
 for p in sorted(PACK.rglob('*')):
  if p.is_file():zz.write(p,arcname=f'{PACK.name}/{p.relative_to(PACK).as_posix()}')
with zipfile.ZipFile(FINALZIP) as zz:
 assert zz.testzip() is None
 assert not any(q.endswith('.zip') for q in zz.namelist())
 assert len([a for a in zz.namelist() if 'SLIM_CUMULATIVE.pdf' in a])==1
end={'status':'PASS','cumulative_pdf':str(FINAL),'pdf_pages':243,'pdf_sha256':sha(FINAL),
 'pdf_megabytes':round(FINAL.stat().st_size/1e6,3),'zip_file':str(FINALZIP),
 'zip_sha256':sha(FINALZIP),'zip_megabytes':round(FINALZIP.stat().st_size/1e6,3),
 'inherited_r30_pages_verified_text_and_raster':comparable,'appendix_pages':10,
 'video_file':str(VIDEO),'video_megabytes':round(VIDEO.stat().st_size/1e6,3),'files_manifested':len(sha_entries),
 'actual_qlens_instrument_measured':False}
(WORK/'data'/'R31_PACKAGE_VERIFICATION.json').write_text(json.dumps(end,indent=2)+'\n')
print(json.dumps(end,indent=2))

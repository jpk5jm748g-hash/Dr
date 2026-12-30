#!/usr/bin/env python3
"""Build and verify Q-LENS R42 cum authority without deleting the original content."""
import os,json,hashlib,zipfile,sys
from pathlib import Path
import fitz
BASE=Path('/mnt/data');WORK=BASE/'qlens_r42_work'
PREV_PDF=BASE/'QLENS_R41_20261101_SLIM_CUMULATIVE.pdf'
PREV_ZIP=BASE/'QLENS_R41_20261101_SLIM_CUMULATIVE.zip'
SUP=WORK/'R42_MODAL_RESIDUAL_THERMAL_TIMING_SUPPLEMENT_EN.pdf'
OUT_PDF=BASE/'QLENS_R42_20261101_SLIM_CUMULATIVE.pdf'
OUT_ZIP=BASE/'QLENS_R42_20261101_SLIM_CUMULATIVE.zip'
NEWROOT='QLENS_R42_20261101/'
def sha(b):return hashlib.sha256(b).hexdigest()
with fitz.open(str(PREV_PDF)) as old, fitz.open(str(SUP)) as sup:
 assert old.page_count==306
 assert sup.page_count==6
 merged=fitz.open();merged.insert_pdf(old);merged.insert_pdf(sup)
 merged.set_metadata({'title':'Q-LENS R42 Cumulative Authority','author':'Han Jae Jun','subject':'R41 306 pages unmodified + R42 exact proofs and numerical 29-vector DDA test'})
 merged.save(str(OUT_PDF),garbage=4,deflate=False)
 merged.close()
with fitz.open(str(PREV_PDF)) as old,fitz.open(str(OUT_PDF)) as new:
 assert new.page_count==312
 streams_equal=0;text_equal=0;geo_equal=0
 for i in range(old.page_count):
  pa,pb=old[i],new[i]
  a=[old.xref_stream(x) for x in pa.get_contents()]
  b=[new.xref_stream(x) for x in pb.get_contents()]
  assert len(a)==len(b) and all(u==v for u,v in zip(a,b)),f'content stream page {i+1}'
  streams_equal+=1
  assert pa.get_text('text')==pb.get_text('text'),f'text page {i+1}'
  text_equal+=1
  assert tuple(pa.rect)==tuple(pb.rect),f'geometry page {i+1}'
  geo_equal+=1
 pixel_checks=[]
 for i in [0,17,88,160,233,299,305]:
  a=old[i].get_pixmap(matrix=fitz.Matrix(1,1),alpha=False).samples
  b=new[i].get_pixmap(matrix=fitz.Matrix(1,1),alpha=False).samples
  assert a==b
  pixel_checks.append(i+1)
info={'old_pdf_pages':306,'new_supplement_pages':6,'final_pdf_pages':312,'old_page_content_streams_identical':streams_equal,
 'old_page_texts_identical':text_equal,'old_page_geometry_identical':geo_equal,'sample_old_page_pixel_equality':pixel_checks}
(WORK/'R42_PAGE_INTEGRITY.json').write_text(json.dumps(info,indent=2)+'\n')
include_files=[
 'R42_MODAL_RESIDUAL_THERMAL_TIMING_SUPPLEMENT_EN.pdf','R42_MODAL_RESIDUAL_THERMAL_TIMING_SUPPLEMENT_EN.tex',
 'R42_CERTIFICATION_LEDGER.json','R42_SCALAR_29MODE_BENCHMARK.json',
 'R42_VECTOR_DDA_BENCHMARK.json','R42_29_VECTOR_DDA_DISCRETE.json',
 'R42_ACCEPTANCE_MATRIX.csv','R42_ACCEPTANCE_SUMMARY.json',
 'R42_PAGE_INTEGRITY.json','R42_STATUS_KO.md','R42_BUILD_SPEC_EN.md','README_REPRODUCE_R42.md',
 'R42_MODAL_ERROR_BUDGET.png','R42_SCALAR_MODAL_DIAGNOSTIC.png',
 'R42_VECTOR_DDA_CONVERGENCE.png','R42_29_VECTOR_DDA_MODES.png',
 'R42_R41_REPLAY.log','r42_certification_ledger.py','r42_scalar_29mode_benchmark.py',
 'r42_vector_dda_benchmark.py','r42_vector_29mode_dda.py','r42_make_figures.py','r42_vector_figures.py',
 'r42_make_acceptance.py','r42_build_package.py']
prev_members=[]; ledger={}
with zipfile.ZipFile(str(PREV_ZIP)) as old,zipfile.ZipFile(str(OUT_ZIP),'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as zz:
 for n in old.namelist():
  if n.endswith('/'):continue
  tail=n.split('/',1)[1]
  if tail=='QLENS_R41_20261101_SLIM_CUMULATIVE.pdf': continue
  if tail=='SHA256_MANIFEST_R42.txt': raise ValueError('unexpected')
  bs=old.read(n)
  newname=NEWROOT+tail
  assert newname not in ledger
  zz.writestr(newname,bs)
  ledger[newname]=sha(bs)
  prev_members.append((n,newname,sha(bs)))
 assert len(prev_members)==270,(len(prev_members),len(old.namelist()))
 for item in include_files:
  bs=(WORK/item).read_bytes()
  newname=NEWROOT+'R42_EXTENSION/'+item
  assert newname not in ledger
  zz.writestr(newname,bs)
  ledger[newname]=sha(bs)
 pdfname=NEWROOT+OUT_PDF.name
 bs=OUT_PDF.read_bytes();zz.writestr(pdfname,bs);ledger[pdfname]=sha(bs)
 manifest='SHA256  PATH\n'+'\n'.join(f'{h}  {p}' for p,h in sorted(ledger.items()))+'\n'
 zz.writestr(NEWROOT+'SHA256_MANIFEST_R42.txt',manifest.encode())
with zipfile.ZipFile(str(PREV_ZIP)) as old,zipfile.ZipFile(str(OUT_ZIP)) as zz:
 assert zz.testzip() is None
 for n,newname,sh in prev_members:
  assert sha(zz.read(newname))==sh
 for newname,sh in ledger.items():assert sha(zz.read(newname))==sh
 pdfname=NEWROOT+OUT_PDF.name
 assert zz.read(pdfname)==OUT_PDF.read_bytes()
 report={'prior_zip_member_total':len(old.namelist()),'prior_unique_preserved':len(prev_members),
         'prior_duplicate_cumulative_pdf_removed_from_slim_zip':1,
         'new_files_including_pdf_and_manifest':len(include_files)+2,
         'latest_zip_members':len(zz.namelist()),
         'sha256_each_previous_member_preserved':True,'CRC_status':'PASS','manifest_sha256_members':len(ledger),**info}
(WORK/'R42_PACKAGE_INTEGRITY.json').write_text(json.dumps(report,indent=2)+'\n')
sha_file=BASE/'QLENS_R42_20261101_SHA256.txt'
sha_file.write_text(f'{sha(OUT_PDF.read_bytes())}  {OUT_PDF.name}\n{sha(OUT_ZIP.read_bytes())}  {OUT_ZIP.name}\n')
print(json.dumps(report,indent=2));print(OUT_PDF,OUT_PDF.stat().st_size,OUT_ZIP,OUT_ZIP.stat().st_size)

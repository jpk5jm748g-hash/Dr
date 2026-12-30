#!/usr/bin/env python3
"""Build one cumulative R46 PDF/ZIP and assert content-stream integrity of 326 old pages.
The original R45 ZIP is not modified.
"""
import pathlib, fitz, hashlib, json, zipfile, datetime
ROOT=pathlib.Path(__file__).resolve().parent
DATA=pathlib.Path('/mnt/data')
PREV_PDF=DATA/'QLENS_R45_20261101_SLIM_CUMULATIVE.pdf'
PREV_ZIP=DATA/'QLENS_R45_20261101_SLIM_CUMULATIVE.zip'
SUP=ROOT/'R46_BORN_CONSISTENCY_AND_SUPPORT_EN.pdf'
NEW_PDF=DATA/'QLENS_R46_20261101_SLIM_CUMULATIVE.pdf'
NEW_ZIP=DATA/'QLENS_R46_20261101_SLIM_CUMULATIVE.zip'
BASE='QLENS_R46_20261101/'

def sha(x): return hashlib.sha256(x).hexdigest()

with fitz.open(PREV_PDF) as a,fitz.open(SUP) as b:
  assert a.page_count==326,a.page_count
  assert b.page_count==5,b.page_count
  out=fitz.open();out.insert_pdf(a);out.insert_pdf(b)
  out.set_metadata({'title':'Q-LENS R46 cumulative manuscript: R45 preserved + R46 audited supplement',
                     'author':'Han Jae Jun', 'subject':'Finite-cell Maxwell Born handoff and physical support audit'})
  out.save(NEW_PDF,garbage=3,deflate=True)
  out.close()
with fitz.open(PREV_PDF) as src,fitz.open(NEW_PDF) as dst:
  assert dst.page_count==src.page_count+5
  content_ok=0; text_ok=0; rect_ok=0
  for i in range(src.page_count):
    sa=b''.join(src.xref_stream(r) for r in src[i].get_contents())
    da=b''.join(dst.xref_stream(r) for r in dst[i].get_contents())
    assert sa==da,('stream',i)
    assert src[i].get_text('text')==dst[i].get_text('text'),('text',i)
    assert src[i].rect==dst[i].rect,('rect',i)
    content_ok+=1;text_ok+=1;rect_ok+=1
  assert dst[-1].get_text().strip().endswith('2015), DOI: 10.1364/JOSAA.32.002407.') or '2015' in dst[-1].get_text()
files=[
 'R46_BORN_CONSISTENCY_AND_SUPPORT_EN.tex',
 'R46_BORN_CONSISTENCY_AND_SUPPORT_EN.pdf',
 'R46_FIRST_BORN_HANDOFF_CERTIFICATE.json',
 'R46_BORN_CORRECTION_TABLE.csv',
 'R46_CUT_CELL_SUPPORT_DIAGNOSTIC.json',
 'R46_COARSE_PHYSICAL_LIFT_INPUT.npz',
 'R46_CAPTURED_COARSE_FAR.json',
 'R46_FIRST_BORN_BIAS.png',
 'R46_INTERGRID_DIAGNOSTIC.png',
 'r46_born_handoff.py',
 'r46_cut_cell_support.py',
 'r46_plot.py',
 'r46_capture_coarse.py',
 'R46_ACCEPTANCE_MATRIX.csv',
 'R46_STATUS_KO.md',
 'R46_REPRODUCE.md',
 'R46_LATEX_BUILD.log',
 'r46_package_and_verify.py',
]
manifest={}
old_kept=0;old_total=0;old_excluded=[]
with zipfile.ZipFile(PREV_ZIP) as old,zipfile.ZipFile(NEW_ZIP,'w',zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as new:
  for info in old.infolist():
    if info.is_dir():continue
    old_total+=1
    path=info.filename
    if path.endswith('/QLENS_R45_20261101_SLIM_CUMULATIVE.pdf'):
      old_excluded.append(path);continue
    relative=path.split('/',1)[1]
    payload=old.read(info.filename)
    dest=BASE+relative
    new.writestr(dest,payload)
    manifest[dest]=sha(payload)
    old_kept+=1
  for f in files:
    dat=(ROOT/f).read_bytes()
    dest=BASE+'R46_EXTENSION/'+f
    assert dest not in manifest
    new.writestr(dest,dat)
    manifest[dest]=sha(dat)
  dat=NEW_PDF.read_bytes();dest=BASE+NEW_PDF.name
  new.writestr(dest,dat);manifest[dest]=sha(dat)
  status='R46 cumulative authority: 326 preserved pages + 5 new pages = 331.\nOnly previous authority PDF omitted from slim ZIP; all unique R45 source/figures/proof data retained byte identical.\nR46 analytic first-Born correction CLOSED; continuous Maxwell numerical residual NOT CLOSED.\n'
  dest=BASE+'README_R46_CUMULATIVE.txt'
  new.writestr(dest,status.encode());manifest[dest]=sha(status.encode())
  mani='\n'.join(f'{val}  {key}' for key,val in sorted(manifest.items()))+'\n'
  new.writestr(BASE+'SHA256_MANIFEST_R46.txt',mani.encode())
# all old entries preserved content byte-for-byte
with zipfile.ZipFile(PREV_ZIP) as old,zipfile.ZipFile(NEW_ZIP) as new:
  assert new.testzip() is None
  checked=0
  for info in old.infolist():
    if info.is_dir() or info.filename in old_excluded:continue
    path=BASE+info.filename.split('/',1)[1]
    assert sha(old.read(info.filename))==sha(new.read(path)),path
    checked+=1
  assert checked==old_kept
  num=len([x for x in new.namelist() if not x.endswith('/')]); manifest_count=len(manifest)
result={'timestamp_KST':'2026-11-01', 'previous_PDF_pages':326,'R46_added_pages':5,'cumulative_pages':331,
        'previous_page_content_stream_matches':content_ok,'previous_page_text_matches':text_ok,
        'previous_page_geometry_matches':rect_ok,'previous_unique_zip_files_retained':old_kept,
        'previous_authority_PDF_omitted_from_slim_zip':old_excluded,
        'new_zip_files_including_manifest':num,'previous_source_integrity_verified':checked,
        'zip_crc':'PASSED','zip_sha256':sha(NEW_ZIP.read_bytes()),'pdf_sha256':sha(NEW_PDF.read_bytes()),
        'full_continuum_field_certified':False}
(ROOT/'R46_PACKAGE_INTEGRITY.json').write_text(json.dumps(result,indent=2)+'\n')
(DATA/'QLENS_R46_20261101_SHA256.txt').write_text(f"{result['pdf_sha256']}  {NEW_PDF.name}\n{result['zip_sha256']}  {NEW_ZIP.name}\n")
print(json.dumps(result,indent=2))

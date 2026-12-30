#!/usr/bin/env python3
"""Merge R39 unchanged into R40; preserve all unique archival entries and hash-audit."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED
import fitz, json, os
BASE=Path('/mnt/data')
WORK=BASE/'qlens_r40_work'
ORIG_PDF=BASE/'QLENS_R39_20261101_SLIM_CUMULATIVE.pdf'
ORIG_ZIP=BASE/'QLENS_R39_20261101_SLIM_CUMULATIVE.zip'
ADD_PDF=WORK/'R40_WEIGHTED_MODAL_MAXWELL_SUPPLEMENT_EN.pdf'
NEW_PDF=BASE/'QLENS_R40_20261101_SLIM_CUMULATIVE.pdf'
NEW_ZIP=BASE/'QLENS_R40_20261101_SLIM_CUMULATIVE.zip'
ROOT='QLENS_R40_20261101/'
with fitz.open(ORIG_PDF) as p, fitz.open(ADD_PDF) as a:
    assert len(p)==296 and len(a)==4,(len(p),len(a))
    out=fitz.open();out.insert_pdf(p);out.insert_pdf(a)
    out.set_metadata({'title':'Q-LENS R40 Cumulative Authority',
                      'author':'Han Jae Jun','subject':'R39 full authority retained plus certified weighted Maxwell modal proofs'})
    out.save(NEW_PDF,garbage=3,deflate=True)
    out.close()
with fitz.open(ORIG_PDF) as p, fitz.open(NEW_PDF) as n:
    assert len(n)==300
    exact_stream_equal=sum(p[i].read_contents()==n[i].read_contents() for i in range(296))
    exact_text_equal=sum(p[i].get_text()==n[i].get_text() for i in range(296))
    assert exact_stream_equal==296 and exact_text_equal==296,(exact_stream_equal,exact_text_equal)
    assert n[296].get_text().find('Q-LENS R40')>=0
    assert n[299].get_text().find('Exact next Maxwell handoff')>=0
extensions=[
 'R40_WEIGHTED_MODAL_MAXWELL_SUPPLEMENT_EN.tex',
 'R40_WEIGHTED_MODAL_MAXWELL_SUPPLEMENT_EN.pdf',
 'r40_exact_certificate.py','r40_modal_maxwell_check.py','r40_plot.py','r40_package.py',
 'R40_CERTIFICATE.json','R40_MODAL_MAXWELL_CERTIFICATE.json','R40_PROOF_LOG.txt',
 'R40_WEIGHTED_CUTOFF.png','R40_STATUS_KO.md','R40_BUILD_SPEC_EN.md',
 'R40_ACCEPTANCE_MATRIX.csv','README_REPRODUCE_R40.md'
]
files={}
preserved=0
with ZipFile(ORIG_ZIP) as old:
    if old.testzip() is not None:raise AssertionError('R39 ZIP CRC failed')
    namelist=[s for s in old.namelist() if not s.endswith('/')]
    base_prefix='QLENS_R39_20261101/'
    assert all(s.startswith(base_prefix) for s in namelist)
    for s in namelist:
        relative=s.removeprefix(base_prefix)
        if relative=='QLENS_R39_20261101_SLIM_CUMULATIVE.pdf':continue
        content=old.read(s)
        files[ROOT+relative]=content
        preserved+=1
assert preserved==len(namelist)-1, (preserved,len(namelist))
for f in extensions:
    assert (WORK/f).exists(),f
    files[ROOT+'R40_EXTENSION/'+f]=(WORK/f).read_bytes()
files[ROOT+NEW_PDF.name]=NEW_PDF.read_bytes()
# Historical separate SHA summary not previously packaged - retain as non-research context, for traceability.
last=BASE/'QLENS_R39_20261101_SHA256.txt'
if last.exists():files[ROOT+'R39_SHA256_PREVIOUS.txt']=last.read_bytes()
manifest='\n'.join(f'{sha256(data).hexdigest()}  {name.removeprefix(ROOT)}' for name,data in sorted(files.items()))+'\n'
files[ROOT+'SHA256_MANIFEST_R40.txt']=manifest.encode()
with ZipFile(NEW_ZIP,'w',ZIP_DEFLATED,compresslevel=6,allowZip64=True) as z:
    for name,data in files.items():z.writestr(name,data)
with ZipFile(NEW_ZIP) as z:
    assert z.testzip() is None
    assert len(z.namelist())==len(files)
    for name,data in files.items():
        assert sha256(z.read(name)).digest()==sha256(data).digest(),name
integrity={'date_kst':'2026-11-01','original_pdf_pages':296,'new_proof_pages':4,
 'cumulative_pdf_pages':300,'old_pdf_pages_identical_contents':exact_stream_equal,
 'old_pdf_pages_identical_text':exact_text_equal,'old_R39_zip_unique_files_preserved':preserved,
 'old_R39_zip_entries_original':len(namelist),'new_zip_entries':len(files),'new_zip_crc':'PASS',
 'new_zip_member_sha256':'PASS','new_pdf_sha256':sha256(NEW_PDF.read_bytes()).hexdigest(),
 'new_zip_sha256':sha256(NEW_ZIP.read_bytes()).hexdigest()}
(WORK/'R40_INTEGRITY.json').write_text(json.dumps(integrity,indent=2)+'\n')
sha_file=BASE/'QLENS_R40_20261101_SHA256.txt'
sha_file.write_text(f'{integrity["new_pdf_sha256"]}  {NEW_PDF.name}\n{integrity["new_zip_sha256"]}  {NEW_ZIP.name}\n')
print(json.dumps(integrity,indent=2));print('files',NEW_PDF,NEW_ZIP,sha_file)

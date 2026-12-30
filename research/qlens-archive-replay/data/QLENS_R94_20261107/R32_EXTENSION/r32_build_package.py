#!/usr/bin/env python3
"""Append new R32 pages while preserving R31 page contents and cumulative source tree.
No previous ZIP embedded. SHA256 manifest and fixed archive entry paths.
"""
import json,hashlib,zipfile,io,os
from datetime import datetime
from pathlib import Path
import fitz

WORK=Path('/mnt/data/qlens_r32_work')
BASE=Path('/mnt/data/QLENS_R31_20261031_SLIM_CUMULATIVE.pdf')
PRIOR_ZIP=Path('/mnt/data/QLENS_R31_20261031_SLIM_CUMULATIVE.zip')
APP=WORK/'R32_PREEXPERIMENT_PROOFS_EN.pdf'
PDF=Path('/mnt/data/QLENS_R32_20261031_SLIM_CUMULATIVE.pdf')
ZIP=Path('/mnt/data/QLENS_R32_20261031_SLIM_CUMULATIVE.zip')

with fitz.open(BASE) as old,fitz.open(APP) as ext:
    before_text=[hashlib.sha256(p.get_text('text').encode()).hexdigest() for p in old]
    before_stream=[hashlib.sha256(p.read_contents()).hexdigest() for p in old]
    before_imgs=[len(p.get_images()) for p in old]
    old_pages=len(old);new_pages=len(ext)
    merged=fitz.open()
    merged.insert_pdf(old)
    merged.insert_pdf(ext)
    merged.set_metadata({'title':'Q-LENS R32 — cumulative authority R28–R32; Kryon physical clauses pre-experiment verification','author':'Han Jae Jun','subject':'Standard Maxwell/Glauber pre-experiment mathematical closures, conditional designs, exact open physical interfaces','keywords':'Glauber, R32, optical plasma lens, cold atom, astronomy, calibrated magnetometry, gravimetry'})
    merged.save(PDF,garbage=4,deflate=True)
    merged.close()
with fitz.open(PDF) as merged:
    assert len(merged)==old_pages+new_pages
    assert [hashlib.sha256(p.get_text('text').encode()).hexdigest() for p in merged[:old_pages]]==before_text
    assert [len(p.get_images()) for p in merged[:old_pages]]==before_imgs
    after_stream=[hashlib.sha256(p.read_contents()).hexdigest() for p in merged[:old_pages]]
    assert after_stream==before_stream, 'Original page content streams changed'

# Render selected originals and new supplement for pixel confirmation.
pixel_checks=[]
with fitz.open(BASE) as old,fitz.open(PDF) as merged:
    for ix in [0,20,88,150,200,242]:
        a=old[ix].get_pixmap(matrix=fitz.Matrix(.6,.6),alpha=False)
        b=merged[ix].get_pixmap(matrix=fitz.Matrix(.6,.6),alpha=False)
        ok=a.width==b.width and a.height==b.height and a.samples==b.samples
        assert ok
        pixel_checks.append(ix+1)

files={}
# copy all previously archived original source/material except old main PDF (duplicate pages)
with zipfile.ZipFile(PRIOR_ZIP,'r') as prior:
    assert prior.testzip() is None
    for inf in prior.infolist():
        if inf.is_dir():continue
        nm=inf.filename
        assert nm.startswith('QLENS_R31_20261031/')
        rel=nm[len('QLENS_R31_20261031/'):]
        if rel=='QLENS_R31_20261031_SLIM_CUMULATIVE.pdf': continue
        files[rel]=prior.read(inf)

# New authority and R32 verifier source, no intermediate full old PDF copies.
files['QLENS_R32_20261031_SLIM_CUMULATIVE.pdf']=PDF.read_bytes()
r32add={
    'R32_EXTENSION/R32_PREEXPERIMENT_PROOFS_EN.pdf':'R32_PREEXPERIMENT_PROOFS_EN.pdf',
    'R32_EXTENSION/R32_PREEXPERIMENT_PROOFS_EN.tex':'R32_PREEXPERIMENT_PROOFS_EN.tex',
    'R32_EXTENSION/r32_verifier.py':'r32_verifier.py',
    'R32_EXTENSION/r32_build_package.py':'r32_build_package.py',
    'R32_EXTENSION/R32_STATUS_KO.md':'R32_STATUS_KO.md',
    'R32_EXTENSION/R32_BUILD_SPEC_EN.md':'R32_BUILD_SPEC_EN.md',
    'R32_EXTENSION/R32_ACCEPTANCE_MATRIX.csv':'R32_ACCEPTANCE_MATRIX.csv',
    'R32_EXTENSION/data/R32_VERIFICATION.json':'data/R32_VERIFICATION.json',
    'R32_EXTENSION/figures/R32_RF_LOCAL_SLAB.png':'figures/R32_RF_LOCAL_SLAB.png',
    'R32_EXTENSION/figures/R32_RF_FRESNEL.png':'figures/R32_RF_FRESNEL.png',
    'R32_EXTENSION/logs/R32_VERIFY_LOG.txt':'R32_VERIFY_LOG.txt',
    'R32_EXTENSION/logs/R32_LATEX_FINAL.log':'latex_run5.log'
}
for dst,src in r32add.items():files[dst]=(WORK/src).read_bytes()

notes=f'''# Q-LENS R32 slim cumulative package

KST 2026-10-31. Main authority: QLENS_R32_20261031_SLIM_CUMULATIVE.pdf ({old_pages+new_pages} pages).

Preserves all {old_pages} Q-LENS R31 pages **exactly** with source/text content streams and sample raster pixels tested identical. Appends the new {new_pages}-page R32 English pre-experiment proof appendix. R28--R31 unique source, original figures, verification code and provenance are kept in the same archive. The old R31 cumulative PDF was omitted only as a duplicate of the first {old_pages} pages of the new cumulative PDF (slim rule); no existing unique content was removed. The included preexisting SHA256_MANIFEST.txt is a **historical R31 provenance manifest** and may name the omitted duplicate R31 main PDF. Use the root SHA256_MANIFEST_R32.txt for current package entries.

R32 claims model-level proofs and concrete engineering acceptance interfaces, not built-device calibration or proof of new forces/extra dimensions/limits of dark matter. Merkabah, consciousness and DNA excluded by request.

Reproduction: run `python R32_EXTENSION/r32_verifier.py` in an environment with Python, NumPy, SciPy and Matplotlib; compile `R32_EXTENSION/R32_PREEXPERIMENT_PROOFS_EN.tex` using pdflatex twice from the directory containing `figures/`. Numerical output is deterministic and synthetic. Baseline verification scripts for R28--R31 are retained under their own directories.

Original main PDF SHA256: {hashlib.sha256(BASE.read_bytes()).hexdigest()}
Current cumulative PDF SHA256: {hashlib.sha256(PDF.read_bytes()).hexdigest()}
Verified unchanged original pages: 1--{old_pages}; sampled pixel-identical pages: {pixel_checks}.
'''
files['README_R32_CUMULATIVE.md']=notes.encode()

log={'version':'R32','date_kst':'2026-10-31','old_pages':old_pages,'added_pages':new_pages,'total_pages':old_pages+new_pages,'original_text_identical_every_page':True,'original_content_streams_identical_every_page':True,'sampled_pixel_identical_pages':pixel_checks,'old_sha256':hashlib.sha256(BASE.read_bytes()).hexdigest(),'new_sha256':hashlib.sha256(PDF.read_bytes()).hexdigest(),'duplicate_r31_pdf_omitted_from_zip_but_preserved_as_pages_1_to_243':True,'external_measurements_used':False}
files['R32_EXTENSION/data/R32_CUMULATIVE_INTEGRITY.json']=(json.dumps(log,indent=2)+'\n').encode()
manifest='\n'.join(f'{hashlib.sha256(data).hexdigest()}  {name}' for name,data in sorted(files.items()))+'\n'
files['SHA256_MANIFEST_R32.txt']=manifest.encode()
with zipfile.ZipFile(ZIP,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as zf:
    for name,data in sorted(files.items()):
        zf.writestr('QLENS_R32_20261031/'+name,data)
with zipfile.ZipFile(ZIP) as zf:
    assert zf.testzip() is None
    for name,data in files.items():
        assert zf.read('QLENS_R32_20261031/'+name)==data
    root_manifest=zf.read('QLENS_R32_20261031/SHA256_MANIFEST_R32.txt').decode()
    for item in root_manifest.splitlines():
        sha,name=item.split('  ',1)
        assert hashlib.sha256(zf.read('QLENS_R32_20261031/'+name)).hexdigest()==sha
log.update(zip_entries=len(files),zip_sha256=hashlib.sha256(ZIP.read_bytes()).hexdigest(),zip_bytes=ZIP.stat().st_size,pdf_bytes=PDF.stat().st_size)
(WORK/'R32_PACKAGE_INTEGRITY.json').write_text(json.dumps(log,indent=2)+'\n')
print(json.dumps(log,indent=2))

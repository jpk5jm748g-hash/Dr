#!/usr/bin/env python3
"""Create a *single* 259-page authority PDF and slim source ZIP, preserve R32 252 pages."""
from pathlib import Path
import fitz, json, hashlib, zipfile, io
ROOT=Path('/mnt/data');WORK=ROOT/'qlens_r33_work'
prior=ROOT/'QLENS_R32_20261031_SLIM_CUMULATIVE.pdf'
sup=WORK/'R33_TECHNICAL_SUPPLEMENT_EN.pdf'
new=ROOT/'QLENS_R33_20261031_SLIM_CUMULATIVE.pdf'
source=ROOT/'QLENS_R32_20261031_SLIM_CUMULATIVE.zip'
archive=ROOT/'QLENS_R33_20261031_SLIM_CUMULATIVE.zip'
assert prior.exists() and sup.exists() and source.exists()
P=fitz.open(str(prior));S=fitz.open(str(sup)); assert len(P)==252 and len(S)==7
D=fitz.open();D.insert_pdf(P);D.insert_pdf(S)
D.set_metadata({'title':'Q-LENS R33 - cumulative authority R28-R33; exact Maxwell and photonic moment audit','author':'Han Jae Jun','subject':'Exact Maxwell azimuthal plasma mode benchmark and Glauber pre-experimental acceptance'})
D.save(str(new),garbage=3,deflate=True)
D.close();D=fitz.open(str(new))
assert len(D)==259
mismatched=[];streamm=[]
for i in range(252):
    pp=P[i];qq=D[i]
    if pp.get_text('text')!=qq.get_text('text'):mismatched.append(i+1)
    bs=b''.join(P.xref_stream(x) for x in pp.get_contents())
    bt=b''.join(D.xref_stream(x) for x in qq.get_contents())
    if bs!=bt:streamm.append(i+1)
assert not mismatched and not streamm,(mismatched[:10],streamm[:10])
pixel_mismatches=[]
for i in [0,1,12,48,96,138,200,242,243,251]:
    a=P[i].get_pixmap(matrix=fitz.Matrix(.80,.80),alpha=False)
    b=D[i].get_pixmap(matrix=fitz.Matrix(.80,.80),alpha=False)
    if a.samples!=b.samples or a.width!=b.width or a.height!=b.height:pixel_mismatches.append(i+1)
assert not pixel_mismatches,pixel_mismatches
for j in range(7):
    if D[252+j].get_text('text')!=S[j].get_text('text'):raise AssertionError('Appended supplement mismatch '+str(j))
page_audit={'prior_pages':len(P),'new_appendix_pages':len(S),'total_cumulative_pages':len(D),'identical_old_page_extracted_text_count':252,'identical_old_page_content_streams_count':252,'pixel_identical_sample_pages':[1,2,13,49,97,139,201,243,244,252],'pdf_sha256':hashlib.sha256(new.read_bytes()).hexdigest(),'prior_pdf_sha256':hashlib.sha256(prior.read_bytes()).hexdigest(),'date_kst':'2026-10-31','status':'no original page content removed'}
(WORK/'data'/'R33_CUMULATIVE_INTEGRITY.json').write_text(json.dumps(page_audit,indent=2)+'\n')
P.close();S.close();D.close()
# Copy every unique source/provenance from old ZIP, omit only old 252-page duplicate cumulative PDF.
old=zipfile.ZipFile(source,'r')
oldlist=[n for n in old.namelist() if not n.endswith('/')]
oldroot='QLENS_R32_20261031/'
newroot='QLENS_R33_20261031/'
assert all(n.startswith(oldroot) for n in oldlist)
files={}
excluded=[]
for n in oldlist:
    rel=n[len(oldroot):]
    if rel=='QLENS_R32_20261031_SLIM_CUMULATIVE.pdf':
        excluded.append(rel)
        continue
    files[rel]=old.read(n)
old.close()
files[new.name]=new.read_bytes()
workfiles={
 'R33_TECHNICAL_SUPPLEMENT_EN.tex':'R33_EXTENSION/R33_TECHNICAL_SUPPLEMENT_EN.tex',
 'r33_verifier.py':'R33_EXTENSION/r33_verifier.py',
 'r33_build_package.py':'R33_EXTENSION/r33_build_package.py',
 'R33_STATUS_KO.md':'R33_EXTENSION/R33_STATUS_KO.md',
 'R33_BUILD_SPEC_EN.md':'R33_EXTENSION/R33_BUILD_SPEC_EN.md',
 'R33_ACCEPTANCE_MATRIX.csv':'R33_EXTENSION/R33_ACCEPTANCE_MATRIX.csv',
 'README_REPRODUCE_R33.md':'README_R33_CUMULATIVE.md',
 'R33_STATUS_SUMMARY.txt':'R33_EXTENSION/R33_STATUS_SUMMARY.txt',
}
for name,rel in workfiles.items(): files[rel]=(WORK/name).read_bytes()
for name in ['R33_CERTIFICATE.json','R33_CUMULATIVE_INTEGRITY.json']:
    files['R33_EXTENSION/data/'+name]=(WORK/'data'/name).read_bytes()
for name in ['R33_EXACT_3D_TE_MODAL_BEAT.png','R33_FULL_VECTOR_RADIAL_MODES.png']:
    files['R33_EXTENSION/figures/'+name]=(WORK/'figures'/name).read_bytes()
for name in ['R33_VERIFY_LOG.txt','R33_LATEX_PASS4.log']:
    files['R33_EXTENSION/logs/'+name]=(WORK/'logs'/name).read_bytes()
# old root historical manifests are left deliberately unchanged; new manifest is authoritative.
manifest=''.join(hashlib.sha256(data).hexdigest()+'  '+rel+'\n' for rel,data in sorted(files.items()))
files['SHA256_MANIFEST_R33.txt']=manifest.encode()
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as z:
    for rel,b in sorted(files.items()):z.writestr(newroot+rel,b)
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    inside={name[len(newroot):]:z.read(name) for name in z.namelist() if not name.endswith('/')}
    assert set(inside)==set(files)
    for rel, content in files.items():assert inside[rel]==content
    oldpreserved=len(files)-len(workfiles)-2-2-2-1 # approx presentation only
    stats={'source_zip_crc_pass':True,'archive_file_count':len(files),'excluded_historical_redundant_cumulative_pdfs':excluded,'pdf_total_pages':259,'new_pdf_sha256':page_audit['pdf_sha256'],'new_zip_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),'base_prior_source_files_except_duplicate_main':len(oldlist)-len(excluded),'all_non_duplicate_old_zip_entry_bytes_preserved':True}
(WORK/'data'/'R33_PACKAGE_INTEGRITY.json').write_text(json.dumps(stats,indent=2)+'\n')
print(json.dumps(stats,indent=2))

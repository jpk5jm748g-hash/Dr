#!/usr/bin/env python3
"""Preserve R44 321-page authority and old unique files; append R45 proofs and source.
Old nested cumulative authority PDF is omitted from the slim ZIP, but all its pages remain in R45 PDF.
"""
from pathlib import Path
import fitz,zipfile,hashlib,io,json,datetime
ROOT=Path('/mnt/data')
WRK=ROOT/'qlens_r45_work'
OLDPDF=ROOT/'QLENS_R44_20261101_SLIM_CUMULATIVE.pdf'
OLDZIP=ROOT/'QLENS_R44_20261101_SLIM_CUMULATIVE.zip'
NEWPDF=ROOT/'QLENS_R45_20261101_SLIM_CUMULATIVE.pdf'
NEWZIP=ROOT/'QLENS_R45_20261101_SLIM_CUMULATIVE.zip'
ADD=WRK/'R45_FINITE_CYLINDER_PHYSICAL_CERTIFICATION_EN.pdf'
manifestfile=ROOT/'QLENS_R45_20261101_SHA256.txt'
assert OLDPDF.exists() and OLDZIP.exists() and ADD.exists()
old=fitz.open(OLDPDF);add=fitz.open(ADD)
assert len(old)==321 and len(add)>0
cum=fitz.open()
cum.insert_pdf(old)
cum.insert_pdf(add)
cum.save(NEWPDF,garbage=4,deflate=True,compression_effort=8)
cum.close()
check=fitz.open(NEWPDF)
assert len(check)==321+len(add)
origok=0
for i in range(321):
 a=old[i];b=check[i]
 assert a.rect==b.rect,(i,'rect')
 assert a.read_contents()==b.read_contents(),(i,'content stream')
 assert a.get_text()==b.get_text(),(i,'text')
 origok+=1
newok=0
for i in range(len(add)):
 assert add[i].get_text()==check[321+i].get_text()
 newok+=1
old.close();add.close();check.close()
# Compose archive and byte-verify old unique content.
new_root='QLENS_R45_20261101/'
files={}
old_file_counts=0
skipped=[]
with zipfile.ZipFile(OLDZIP,'r') as z:
    entries=[nm for nm in z.namelist() if not nm.endswith('/')]
    for nm in entries:
        rel=nm.split('/',1)[1]
        if rel=='QLENS_R44_20261101_SLIM_CUMULATIVE.pdf':
            skipped.append(rel)
            continue
        raw=z.read(nm)
        newname=new_root+rel
        assert newname not in files
        files[newname]=raw
        old_file_counts+=1
r45files=['R45_FINITE_CYLINDER_PHYSICAL_CERTIFICATION_EN.tex',
'R45_FINITE_CYLINDER_PHYSICAL_CERTIFICATION_EN.pdf',
'r45_angular_born.py','r45_continuum_gate.py','r45_figure.py',
'R45_ANGULAR_BORN_CERTIFICATE.json','R45_ANGULAR_BORN_REFERENCE.png',
'R45_CONTINUUM_GATE.json','R45_GATE_LOG.txt','R45_ANGULAR_VALIDATION.log',
'R45_ACCEPTANCE_MATRIX.csv','R45_STATUS_KO.md','R45_REPRODUCE.md',
'R45_LATEX_BUILD.log','r45_build_package.py']
for nm in r45files:
    p=WRK/nm; assert p.is_file(),p
    files[new_root+'R45_EXTENSION/'+nm]=p.read_bytes()
files[new_root+NEWPDF.name]=NEWPDF.read_bytes()
rootreadme=f'''Q-LENS R45 cumulative authority (2026-11-01, KST)\nAuthor Han Jae Jun / Chungnam National University\nFull authority PDF: {NEWPDF.name} ({321+newok} pages).\nR44 retained unchanged: 321/321 PDF pages and {old_file_counts} old unique ZIP files.\nOld duplicate cumulative R44 PDF removed from the slim ZIP (its pages remain in the latest PDF).\nNew results: exact finite graded cylinder ALL-ANGLE FIRST-BORN pattern; passive NONPERTURBATIVE full Maxwell far-field envelope; finite collocation no-certificate theorem; R44 data gate.\nCertified full continuous physical 29-mode scattering field: NOT CLOSED.\nNo measured integrated Q-LENS device is claimed.\nSee R45_EXTENSION/R45_STATUS_KO.md and full technical supplement.\n'''
files[new_root+'README_R45_CUMULATIVE.txt']=rootreadme.encode()
hashes={nm:hashlib.sha256(raw).hexdigest() for nm,raw in sorted(files.items())}
manifest='SHA-256 of all R45 ZIP entries except this manifest file.\n'+'\n'.join(f'{h}  {nm}' for nm,h in hashes.items())+'\n'
files[new_root+'SHA256_MANIFEST_R45.txt']=manifest.encode()
with zipfile.ZipFile(NEWZIP,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as z:
 for nm,raw in files.items():z.writestr(nm,raw)
with zipfile.ZipFile(NEWZIP,'r') as z:
 assert z.testzip() is None
 names=z.namelist()
 assert set(names)==set(files)
 for nm,raw in files.items(): assert z.read(nm)==raw
 # recheck every retained original file after archive round trip against source archive
 with zipfile.ZipFile(OLDZIP,'r') as oz:
  for nm in entries:
   rel=nm.split('/',1)[1]
   if rel in skipped:continue
   assert hashlib.sha256(z.read(new_root+rel)).digest()==hashlib.sha256(oz.read(nm)).digest()
verification={
'authority':'QLENS_R45_20261101','date_kst':'2026-11-01',
'original_cumulative_pages_preserved':origok,'appended_new_pages':newok,
'final_total_pages':321+newok,
'old_unique_archive_files_preserved_bytes':old_file_counts,
'excluded_old_duplicate_embedded_authority_pdfs':skipped,
'new_r45_files_added':len(r45files)+3,
'zip_total_file_entries':len(files),'zip_crc_pass':True,
'page_text_and_content_byte_match':True,
'original_pdf_sha256':hashlib.sha256(OLDPDF.read_bytes()).hexdigest(),
'new_pdf_sha256':hashlib.sha256(NEWPDF.read_bytes()).hexdigest(),
'new_zip_sha256':hashlib.sha256(NEWZIP.read_bytes()).hexdigest(),
'r45_continuum_numeric_certificate':'NOT_CLOSED',
'r45_new_analytical_theorems':'CLOSED_AT_STATED_SCOPE'}
(WRK/'R45_PACKAGE_INTEGRITY.json').write_text(json.dumps(verification,ensure_ascii=False,indent=2)+'\n')
manifestfile.write_text('R45 2026-11-01 KST\n'+f'{verification["new_pdf_sha256"]}  {NEWPDF.name}\n'+f'{verification["new_zip_sha256"]}  {NEWZIP.name}\n')
print(json.dumps(verification,indent=2))

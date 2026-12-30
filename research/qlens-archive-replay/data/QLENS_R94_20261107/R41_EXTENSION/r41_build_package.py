#!/usr/bin/env python3
"""Append R41 English supplement to the verbatim R40 300-page authority.
Verify page text + content stream + page metadata; carry over the prior unique
ZIP members byte-identically, replacing the single superseded cumulative PDF.
"""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from hashlib import sha256
from datetime import datetime,timezone
import json,fitz,os

D=Path('/mnt/data');W=D/'qlens_r41_work'
prior_pdf=D/'QLENS_R40_20261101_SLIM_CUMULATIVE.pdf'
prior_zip=D/'QLENS_R40_20261101_SLIM_CUMULATIVE.zip'
ext=W/'R41_PREEXPERIMENT_FULL_AUDIT_EN.pdf'
new_pdf=D/'QLENS_R41_20261101_SLIM_CUMULATIVE.pdf'
new_zip=D/'QLENS_R41_20261101_SLIM_CUMULATIVE.zip'
old=fitz.open(prior_pdf);extra=fitz.open(ext)
assert len(old)==300 and len(extra)>=5
out=fitz.open();out.insert_pdf(old);out.insert_pdf(extra)
out.set_metadata(dict(title='Q-LENS R41 Cumulative Authority',author='Han Jae Jun',subject='R40 full authority retained + rigorous R41 pre-experimental physics audit'))
out.save(new_pdf,garbage=4,deflate=True)
out.close()
new=fitz.open(new_pdf)
assert len(new)==len(old)+len(extra)
content_ok=0;text_ok=0;geometric_ok=0
for i in range(len(old)):
    a=old[i];b=new[i]
    if a.get_text() != b.get_text():raise ValueError(f'text mismatch on page {i+1}')
    text_ok+=1
    if a.read_contents()!=b.read_contents():raise ValueError(f'content stream mismatch on page {i+1}')
    content_ok+=1
    if (a.rect,b.rect,a.rotation,b.rotation)!=(a.rect,a.rect,a.rotation,a.rotation):
        raise ValueError(f'page geometry mismatch on page {i+1}')
    geometric_ok+=1
for j in range(len(extra)):
    assert new[len(old)+j].get_text() == extra[j].get_text()
report={'source':'QLENS_R40_20261101_SLIM_CUMULATIVE.pdf','target':new_pdf.name,
        'source_300_pages_intact':True,'page_content_stream_matches':content_ok,
        'page_text_matches':text_ok,'page_geometry_matches':geometric_ok,
        'R41_supplement_pages':len(extra),'total_pages':len(new),
        'inherited_page_data_verified_not_asbuilt':True}
(W/'R41_INTEGRITY.json').write_text(json.dumps(report,indent=2)+'\n')
old.close();new.close();extra.close()

root_old='QLENS_R40_20261101/'
root_new='QLENS_R41_20261101/'
new_assets=[
    'R41_PREEXPERIMENT_FULL_AUDIT_EN.tex','R41_PREEXPERIMENT_FULL_AUDIT_EN.pdf',
    'R41_STATUS_KO.md','R41_BUILD_SPEC_EN.md','README_REPRODUCE_R41.md',
    'R41_ACCEPTANCE_MATRIX.csv','R41_ACCEPTANCE_SUMMARY.json',
    'R41_CERTIFICATE.json','R41_MODAL_MAXWELL_CERTIFICATE.json',
    'R41_PROOF_LOG.txt','R41_MODAL_CHECK_LOG.txt','R41_R28_REPLAY.log','R41_R40_REPLAY.log',
    'R41_INTEGRITY.json','R41_ROBUST_MODE_BOUND.pdf','R41_ROBUST_MODE_BOUND.png',
    'R41_TIME_WINDOW.pdf','R41_TIME_WINDOW.png',
    'r41_robust_interval_certificate.py','r41_modal_maxwell_check.py',
    'r41_make_acceptance.py','r41_make_figures.py','r41_build_package.py'
]
for rel in new_assets:
    assert (W/rel).exists(),f'missing {rel}'
content={}
with ZipFile(prior_zip,'r') as z:
    assert z.testzip() is None
    existing_names=[n for n in z.namelist() if not n.endswith('/')]
    for name in existing_names:
        assert name.startswith(root_old)
        if name.endswith('/QLENS_R40_20261101_SLIM_CUMULATIVE.pdf'):continue
        rel=name[len(root_old):]
        content[root_new+rel]=z.read(name)
    old_member_count=len(existing_names)-1
for rel in new_assets:
    dest=root_new+'R41_EXTENSION/'+rel
    assert dest not in content
    content[dest]=(W/rel).read_bytes()
content[root_new+new_pdf.name]=new_pdf.read_bytes()
# SHA manifest is generated after all other members to avoid self hash recursion.
sha_manifest=''.join(f'{sha256(data).hexdigest()}  {name[len(root_new):]}\n' for name,data in sorted(content.items()))
content[root_new+'SHA256_MANIFEST_R41.txt']=sha_manifest.encode('utf-8')
with ZipFile(new_zip,'w',compression=ZIP_DEFLATED,compresslevel=6,allowZip64=True) as out:
    for name,data in sorted(content.items()):
        out.writestr(name,data)
with ZipFile(new_zip) as z:
    assert z.testzip() is None
    # Ensure all prior unique contents unchanged by SHA256; old root renamed only.
    with ZipFile(prior_zip) as zprev:
        for name in existing_names:
            if name.endswith('/QLENS_R40_20261101_SLIM_CUMULATIVE.pdf'):continue
            n2=root_new+name[len(root_old):]
            assert sha256(zprev.read(name)).digest()==sha256(z.read(n2)).digest(),n2
    manifest=z.read(root_new+'SHA256_MANIFEST_R41.txt').decode().splitlines()
    assert len(manifest)==len(z.namelist())-1
    for line in manifest:
        h,rel=line.split('  ',1)
        assert sha256(z.read(root_new+rel)).hexdigest()==h
    count=len(z.namelist())
assert old_member_count==246,(old_member_count,len(existing_names))
report.update({'old_unique_members_retained_byte_identical':old_member_count,
              'new_members_count':count,'ZIP_crc':'PASS','ZIP_all_members_SHA256':'PASS',
              'source_pdf_sha256':sha256(prior_pdf.read_bytes()).hexdigest(),
              'result_pdf_sha256':sha256(new_pdf.read_bytes()).hexdigest(),
              'result_zip_sha256':sha256(new_zip.read_bytes()).hexdigest(),
              'pdf_size_bytes':new_pdf.stat().st_size,'zip_size_bytes':new_zip.stat().st_size})
(W/'R41_PACKAGE_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
(D/'QLENS_R41_20261101_SHA256.txt').write_text(
    f'{sha256(new_pdf.read_bytes()).hexdigest()}  {new_pdf.name}\n'
    f'{sha256(new_zip.read_bytes()).hexdigest()}  {new_zip.name}\n')
print(json.dumps(report,indent=2))

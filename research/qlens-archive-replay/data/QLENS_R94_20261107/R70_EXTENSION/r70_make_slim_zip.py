#!/usr/bin/env python3
"""Preserve each R69 source byte; replace only sole cumulative PDF with R70.
Construct SHA256 manifest for every file other than the new manifest itself.
"""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import hashlib, json
D=Path(__file__).resolve().parent
BASE=Path('/mnt/data')
root='QLENS_R70_20261105/'
old='QLENS_R69_20261105/'
source=BASE/'QLENS_R69_20261105_SLIM_CUMULATIVE.zip'
target=BASE/'QLENS_R70_20261105_SLIM_CUMULATIVE.zip'
files=[]
new_map={
    'QLENS_R70_20261105_CUMULATIVE.pdf':BASE/'QLENS_R70_20261105_CUMULATIVE.pdf',
    'QLENS_R70_20261105_STATUS_KO.txt':D/'R70_STATUS_KO.txt',
    'README_R70_CUMULATIVE.md':D/'README_R70_CUMULATIVE.md',
    'R70_EXTENSION/QLENS_R70_GAUSSIAN_STATIC_TAIL_PROOFS_EN.tex':D/'QLENS_R70_GAUSSIAN_STATIC_TAIL_PROOFS_EN.tex',
    'R70_EXTENSION/r70_global_gaussian_certificate.py':D/'r70_global_gaussian_certificate.py',
    'R70_EXTENSION/r70_independent_diagnostics.py':D/'r70_independent_diagnostics.py',
    'R70_EXTENSION/r70_build_appendix.py':D/'r70_build_appendix.py',
    'R70_EXTENSION/r70_build_cumulative.py':D/'r70_build_cumulative.py',
    'R70_EXTENSION/r70_make_slim_zip.py':D/'r70_make_slim_zip.py',
    'R70_EXTENSION/R70_FROZEN_R67_ALL_MODES.npz':D/'R70_FROZEN_R67_ALL_MODES.npz',
    'R70_EXTENSION/R70_FROZEN_R69_CARDINAL_SPLINES.npz':D/'R70_FROZEN_R69_CARDINAL_SPLINES.npz',
    'R70_EXTENSION/R70_STATIC_GAUSSIAN_TAIL_CERTIFICATE.json':D/'R70_STATIC_GAUSSIAN_TAIL_CERTIFICATE.json',
    'R70_EXTENSION/R70_INDEPENDENT_DIAGNOSTIC.json':D/'R70_INDEPENDENT_DIAGNOSTIC.json',
    'R70_EXTENSION/R70_PAGE_INTEGRITY.json':D/'R70_PAGE_INTEGRITY.json',
}
renames={
 'SHA256_MANIFEST.txt': 'R69_EXTENSION/R69_SHA256_MANIFEST_LEGACY.txt',
 'QLENS_R69_20261105_STATUS_KO.txt':'R69_EXTENSION/R69_STATUS_KO_LEGACY.txt',
}
with ZipFile(source,'r') as zi,ZipFile(target,'w',compression=ZIP_DEFLATED,compresslevel=6,allowZip64=True) as zo:
    for info in zi.infolist():
        if info.is_dir(): continue
        suffix=info.filename[len(old):]
        assert info.filename.startswith(old)
        if suffix=='QLENS_R69_20261105_CUMULATIVE.pdf':continue
        suffix=renames.get(suffix,suffix)
        name=root+suffix
        data=zi.read(info.filename)
        zo.writestr(name,data,compress_type=ZIP_DEFLATED,compresslevel=6)
        files.append((name,hashlib.sha256(data).hexdigest()))
    for suffix,local in new_map.items():
        name=root+suffix
        dat=local.read_bytes()
        zo.writestr(name,dat,compress_type=ZIP_DEFLATED,compresslevel=6)
        files.append((name,hashlib.sha256(dat).hexdigest()))
    files.sort()
    manifest='\n'.join(f'{digest}  {name}' for name,digest in files)+'\n'
    zo.writestr(root+'SHA256_MANIFEST_R70.txt',manifest.encode(),compress_type=ZIP_DEFLATED,compresslevel=6)
print('built ZIP',target,'files incl manifest',len(files)+1,'size MB',round(target.stat().st_size/1e6,2),flush=True)
with ZipFile(target) as z:
    assert z.testzip() is None
    all_files=z.namelist()
    assert len(all_files)==len(files)+1
    for name,digest in files:
        assert hashlib.sha256(z.read(name)).hexdigest()==digest,name
    got=z.read(root+'SHA256_MANIFEST_R70.txt').decode()
    assert got==manifest
    assert len([f for f in all_files if f.endswith('.pdf')])==1
    assert len(set(all_files))==len(all_files)
status={'date_KST':'2026-11-05','R70_cumulative_pdf_sha256':hashlib.sha256((BASE/'QLENS_R70_20261105_CUMULATIVE.pdf').read_bytes()).hexdigest(),
        'R70_zip_sha256':hashlib.sha256(target.read_bytes()).hexdigest(),
        'files_hashed':len(files),'zip_file_entries':len(files)+1,'zip_crc':'PASS','sha256_for_all_manifest_entries':'PASS',
        'single_pdf_in_zip':True,'old_pdf_pages_preserved':418,'appendix_pages':3,'total_pdf_pages':421,
        'proof_status':'CLOSED for static Gaussian tail truncation; NOT CLOSED for original q6 quadrature and full 27-mode residual'}
(BASE/'QLENS_R70_20261105_INTEGRITY.json').write_text(json.dumps(status,ensure_ascii=False,indent=2)+'\n')
print('integrity pass:',json.dumps(status,indent=2))

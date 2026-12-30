#!/usr/bin/env python3
"""Create SLIM cumulative Q-LENS R35 archive, preserve all unique R34 content."""
import os,hashlib,zipfile,json
from pathlib import Path
here=Path(__file__).resolve().parent
prior=Path('/mnt/data/QLENS_R34_20261031_SLIM_CUMULATIVE.zip')
pdf=Path('/mnt/data/QLENS_R35_20261031_SLIM_CUMULATIVE.pdf')
out=Path('/mnt/data/QLENS_R35_20261031_SLIM_CUMULATIVE.zip')
root='QLENS_R35_20261031/'
entries={}
with zipfile.ZipFile(prior) as zin:
    for item in zin.infolist():
        if item.is_dir():continue
        name=item.filename
        assert name.startswith('QLENS_R34_20261031/')
        rel=name.split('/',1)[1]
        # The previous complete PDF is represented in the first 265 pages of current PDF.
        if rel=='QLENS_R34_20261031_SLIM_CUMULATIVE.pdf':continue
        assert rel not in entries,rel
        entries[rel]=zin.read(name)
preserved_n=len(entries)
newfiles=['R35_TECHNICAL_SUPPLEMENT_EN.tex','R35_TECHNICAL_SUPPLEMENT_EN.pdf','r35_fdfd.py','r35_interfaces.py','r35_verify.py','r35_package.py','R35_STATUS_KO.md','R35_BUILD_SPEC_EN.md','R35_ACCEPTANCE_MATRIX.csv','README_REPRODUCE_R35.md']
for path in newfiles:
    entries[f'R35_EXTENSION/{path}']=(here/path).read_bytes()
for dirname in ('figures','data'):
    for path in sorted((here/dirname).iterdir()):
        if path.is_file() and path.name != 'R35_PACKAGE_VERIFY.json':entries[f'R35_EXTENSION/{dirname}/{path.name}']=path.read_bytes()
for name in ('R35_LATEX_PASS2.log','R35_INDEPENDENT_VERIFY.log','R35_MAIN_FDFD_RUN.log'):
    entries[f'R35_EXTENSION/logs/{name}']=(here/'logs'/name).read_bytes()
entries['QLENS_R35_20261031_SLIM_CUMULATIVE.pdf']=pdf.read_bytes()
manifest='# Q-LENS R35 current cumulative archive; excludes manifest itself\n# Older manifests retained verbatim for provenance only\n'
for k,v in sorted(entries.items()):
    manifest+=f'{hashlib.sha256(v).hexdigest()}  {len(v):>12}  {k}\n'
entries['SHA256_MANIFEST_R35.txt']=manifest.encode('utf-8')
with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7,allowZip64=True) as z:
    for name,value in sorted(entries.items()):
        z.writestr(root+name,value)
with zipfile.ZipFile(out) as z:
    assert z.testzip() is None
    prefix=root
    for name,raw in entries.items():
        assert z.read(prefix+name)==raw
    assert len(z.namelist())==len(entries)
stat={'created_at':'2026-10-31 KST','R34_unique_files_preserved':preserved_n,'current_total_files':len(entries),'archive_size_bytes':out.stat().st_size,'sha256_zip':hashlib.sha256(out.read_bytes()).hexdigest(),'sha256_pdf':hashlib.sha256(pdf.read_bytes()).hexdigest(),'zip_crc':'PASS','manifest_entries':len(entries)-1}
(here/'data'/'R35_PACKAGE_VERIFY.json').write_text(json.dumps(stat,indent=2))
print(json.dumps(stat,indent=2))

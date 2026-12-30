#!/usr/bin/env python3
"""Build one Q-LENS R37 cumulative PDF and slim ZIP. Archive state is preserved,
with a single latest cumulative PDF replacing the redundant prior authority PDF.
The prior 279 PDF page content streams are exhaustively checked.
"""
from pathlib import Path
import hashlib,json,zipfile,shutil,datetime
from pypdf import PdfReader,PdfWriter
from collections import Counter
ROOT=Path('/mnt/data/qlens_r37_work')
OUT=Path('/mnt/data')
OLD=OUT/'QLENS_R36_20261101_SLIM_CUMULATIVE.pdf'
NEW=OUT/'QLENS_R37_20261101_SLIM_CUMULATIVE.pdf'
SUP=ROOT/'R37_PASSIVE_SCATTERING_AND_IMAGE_CERTIFICATION_EN.pdf'
old_r=PdfReader(str(OLD));sup_r=PdfReader(str(SUP))
assert len(old_r.pages)==279, len(old_r.pages)
assert len(sup_r.pages)==6,len(sup_r.pages)
w=PdfWriter(); w.append(old_r);w.append(sup_r)
w.add_metadata({'/Title':'Q-LENS R37 Cumulative Authority (R36 preserved + R37)',
                '/Author':'Han Jae Jun','/Subject':'Passive 30-GHz finite-cylinder Maxwell scattering truncation certificate; synthetic-only'})
with NEW.open('wb') as f:w.write(f)
new_r=PdfReader(str(NEW))
assert len(new_r.pages)==285
hash0=lambda b: hashlib.sha256(b).hexdigest()
stream_matches=[]
for i in range(len(old_r.pages)):
    a=old_r.pages[i].get_contents()
    b=new_r.pages[i].get_contents()
    raw_a=(a.get_data() if a else b'')
    raw_b=(b.get_data() if b else b'')
    assert raw_a==raw_b, f'Page stream mismatch at {i+1}'
    assert old_r.pages[i].mediabox==new_r.pages[i].mediabox,f'MediaBox mismatch {i+1}'
    stream_matches.append(True)
for i in range(len(sup_r.pages)):
    a=sup_r.pages[i].get_contents(); b=new_r.pages[279+i].get_contents()
    assert (a.get_data() if a else b'') == (b.get_data() if b else b'')

pdf_sha=hash0(NEW.read_bytes())
old_sha=hash0(OLD.read_bytes())
package=ROOT/'QLENS_R36_20261101'
assert package.is_dir()
dest=ROOT/'QLENS_R37_20261101'
if not dest.exists(): package.rename(dest)
prev_pdf=dest/'QLENS_R36_20261101_SLIM_CUMULATIVE.pdf'
if prev_pdf.exists():prev_pdf.unlink()
shutil.copy2(NEW,dest/NEW.name)
ext=dest/'R37_EXTENSION'
ext.mkdir(exist_ok=True)
assets=['R37_PASSIVE_SCATTERING_AND_IMAGE_CERTIFICATION_EN.pdf',
        'R37_PASSIVE_SCATTERING_AND_IMAGE_CERTIFICATION_EN.tex',
        'r37_passive_tail_certificate.py','r37_make_figures.py',
        'R37_PASSIVE_SCATTERING_CERTIFICATE.json',
        'R37_SCATTERING_TAIL_BOUNDS.pdf','R37_SCATTERING_TAIL_BOUNDS.png',
        'R37_NEARFIELD_ERROR.pdf','R37_NEARFIELD_ERROR.png',
        'R37_STATUS_KO.md','R37_ACCEPTANCE_MATRIX.csv','R37_BUILD_SPEC_EN.md',
        'README_REPRODUCE_R37.md','R37_VERIFY_LOG.txt','R37_LATEX3.log',
        'r37_build_cumulative.py']
for name in assets:shutil.copy2(ROOT/name,ext/name)
assert (dest/'R36_EXTENSION/R36_NUMERICAL_CERTIFICATE.json').exists()
audit={'date_KST':'2026-11-01','previous_authority_pdf':OLD.name,
       'previous_page_count':len(old_r.pages),
       'R37_supplement_page_count':len(sup_r.pages),'cumulative_page_count':len(new_r.pages),
       'prior_content_streams_identical':sum(stream_matches),
       'prior_mediabox_identical':len(old_r.pages),
       'new_supplement_content_streams_identical':len(sup_r.pages),
       'previous_pdf_sha256':old_sha, 'new_cumulative_pdf_sha256':pdf_sha,
       'notes':['No old cumulative PDF or ZIP duplicated inside slim archive',
        'All unique prior R28-R36 source data, figures, code, logs and reference ledgers retained',
        'Mathematical certificate only; no measured hardware or nonstandard physics']}
(ext/'R37_CUMULATIVE_AUDIT.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False)+'\n')

# New checksum manifest lists every payload file except itself, avoiding recursion.
manifest=dest/'SHA256_MANIFEST_R37.txt'
if manifest.exists():manifest.unlink()
files=sorted(p for p in dest.rglob('*') if p.is_file())
manifest.write_text('# Q-LENS R37 cumulative slim archive SHA-256 manifest (excluding this manifest)\n'+
    '\n'.join(f'{hash0(p.read_bytes())}  {p.relative_to(dest).as_posix()}' for p in files)+'\n')
archive=OUT/'QLENS_R37_20261101_SLIM_CUMULATIVE.zip'
with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as z:
    for p in sorted(dest.rglob('*')):
        if p.is_file():z.write(p,arcname=(dest.name+'/'+p.relative_to(dest).as_posix()))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert len(z.namelist())==len(files)+1
    assert sum(Path(i).name==NEW.name for i in z.namelist())==1
    assert not any(i.endswith(('.zip','.ZIP')) for i in z.namelist())
print(json.dumps({'new_pdf':str(NEW),'pages':len(new_r.pages),
       'new_zip':str(archive),'zip_files':len(files)+1,
       'original_pages_stream_identical':len(stream_matches),
       'new_pdf_sha256':pdf_sha,'zip_sha256':hash0(archive.read_bytes()),
       'zip_crc':'PASS','zip_size_bytes':archive.stat().st_size},indent=2))

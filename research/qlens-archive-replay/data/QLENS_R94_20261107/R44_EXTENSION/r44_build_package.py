#!/usr/bin/env python3
"""Build slim cumulative package, retaining every unique earlier archive member, except superseded cumulative PDF clone."""
from pathlib import Path
import zipfile,hashlib,json,datetime
ROOT=Path('/mnt/data');W=ROOT/'qlens_r44_work'
SRC=ROOT/'QLENS_R43_20261101_SLIM_CUMULATIVE.zip'
MAIN=ROOT/'QLENS_R44_20261101_SLIM_CUMULATIVE.pdf'
DEST=ROOT/'QLENS_R44_20261101_SLIM_CUMULATIVE.zip'
OLD_PREFIX='QLENS_R43_20261101/'
PREFIX='QLENS_R44_20261101/'
R44_EXT=['R44_FINITE_CELL_HANDOFF_EN.tex','R44_FINITE_CELL_HANDOFF_EN.pdf',
         'r44_voxel_geometry.py','r44_offdiagonal_kernel.py','r44_corrected_dda.py',
         'r44_validate_and_plot.py','r44_merge_and_verify.py','r44_build_package.py',
         'R44_EXACT_VOXEL_MOMENTS.json','R44_INTERCELL_DYADIC_QUADRATURE.json',
         'R44_CORRECTED_VECTOR_DDA.json','R44_R43_BASELINE_NUMERIC.json',
         'R44_VERIFICATION.json','R44_PAGE_INTEGRITY.json','R44_ACCEPTANCE_MATRIX.csv',
         'R44_BUILD_SPEC_EN.md','R44_STATUS_KO.md','R44_REPRODUCE.md','R44_TEST_LOG.txt',
         'R44_VOXEL_MOMENT_ERROR.png','R44_CORRECTED_DISCRETE_FAR.png']
sha=lambda b:hashlib.sha256(b).hexdigest()
all_hashes={};old_count=0
with zipfile.ZipFile(SRC,'r') as inz,zipfile.ZipFile(DEST,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as out:
    for old in inz.namelist():
        if old.endswith('/'):continue
        assert old.startswith(OLD_PREFIX),old
        rest=old[len(OLD_PREFIX):]
        if rest=='QLENS_R43_20261101_SLIM_CUMULATIVE.pdf':continue
        new=PREFIX+rest
        contents=inz.read(old)
        out.writestr(new,contents,compress_type=zipfile.ZIP_DEFLATED)
        all_hashes[new]=sha(contents)
        old_count+=1
    for name in R44_EXT:
        p=W/name;assert p.is_file(),name
        arc=PREFIX+'R44_EXTENSION/'+name
        data=p.read_bytes()
        out.writestr(arc,data,compress_type=zipfile.ZIP_DEFLATED)
        all_hashes[arc]=sha(data)
    arc=PREFIX+MAIN.name
    data=MAIN.read_bytes();out.writestr(arc,data,compress_type=zipfile.ZIP_DEFLATED);all_hashes[arc]=sha(data)
    rootreadme='''Q-LENS R44 CUMULATIVE RESEARCH PACKAGE (2026-11-01 KST)\n
Main cumulative authority: QLENS_R44_20261101_SLIM_CUMULATIVE.pdf (321 pages).\nPrevious 316 pages preserved as verified byte-identical page content streams and extracted text.\nR44_EXTENSION holds the 5-page research supplement, LaTeX source, four-grid corrected DDA, 29-mode reruns, exact finite-cell formulas, tests, status, and source data.\nEarlier R43 and preceding unique supporting files remain, with only the superseded R43 cumulative PDF copy excluded.\nNo continuous Maxwell residual bound or actual hardware measurement is claimed.\n'''
    arc=PREFIX+'README_R44_CUMULATIVE.txt';data=rootreadme.encode();out.writestr(arc,data);all_hashes[arc]=sha(data)
    manifests=''.join(f'{digest}  {name[len(PREFIX):]}\n' for name,digest in sorted(all_hashes.items())).encode()
    out.writestr(PREFIX+'SHA256_MANIFEST_R44.txt',manifests)
with zipfile.ZipFile(DEST) as z:
    bad=z.testzip();assert bad is None,bad
    newset=set(z.namelist())
    for n,d in all_hashes.items():
        if sha(z.read(n))!=d:raise AssertionError(n)
    r44total=len(newset)
report={'old_archive_unique_files_kept':old_count,'new_unique_R44_extension_files':len(R44_EXT),
        'r44_package_total_member_files':r44total,'archive_testzip':'PASS',
        'sha256_all_logged_contents':'PASS','superseded_R43_cumulative_duplicate_excluded':True,
        'zip_bytes':DEST.stat().st_size,
        'new_pdf_pages':321,
        'sha256_pdf':sha(MAIN.read_bytes()),'sha256_zip':sha(DEST.read_bytes())}
(W/'R44_PACKAGE_INTEGRITY.json').write_text(json.dumps(report,indent=2)+'\n')
(ROOT/'QLENS_R44_20261101_SHA256.txt').write_text(
  f'{report["sha256_pdf"]}  {MAIN.name}\n{report["sha256_zip"]}  {DEST.name}\n')
print(json.dumps(report,indent=2))

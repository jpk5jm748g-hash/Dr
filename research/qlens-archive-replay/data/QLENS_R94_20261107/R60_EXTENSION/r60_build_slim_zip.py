#!/usr/bin/env python3
"""Repackage original R59 ZIP and current R60 sources without old redundant PDFs.

Usage: python r60_build_slim_zip.py OLD_R59.zip R60_CUMULATIVE.pdf R60.zip
Run this script from the R60_EXTENSION directory of the unpacked original
archive, or modify the source path below to a matching extracted directory.
"""
from pathlib import Path
import sys,zipfile,hashlib,json

def main():
    if len(sys.argv)!=4:
        raise SystemExit('usage: r60_build_slim_zip.py OLD_R59.zip MERGED_R60.pdf OUTPUT_R60.zip')
    oldzip,newpdf,outzip=map(Path,sys.argv[1:])
    HERE=Path(__file__).resolve().parent
    R60ROOT=HERE.parent
    target='QLENS_R60_20261102'
    manifest=[]
    n_old_nonpdf=0;n_redundant_pdf=0
    old_sha=hashlib.sha256(oldzip.read_bytes()).hexdigest()
    with zipfile.ZipFile(oldzip,'r') as zin,zipfile.ZipFile(outzip,'w',allowZip64=True) as zout:
        for item in zin.infolist():
            if item.is_dir():continue
            rel=Path(*Path(item.filename).parts[1:]);suf=rel.suffix.lower()
            if suf=='.pdf':
                n_redundant_pdf+=1;continue
            content=zin.read(item)
            dest=f'{target}/{rel.as_posix()}'
            typ=zipfile.ZIP_STORED if suf in ('.npz','.png','.jpg','.jpeg','.mp4','.zip') else zipfile.ZIP_DEFLATED
            zout.writestr(dest,content,compress_type=typ,compresslevel=6)
            manifest.append((hashlib.sha256(content).hexdigest(),dest))
            n_old_nonpdf+=1
        # All current sources other than duplicate stand-alone PDF and TeX aux.
        skip_extensions={'.pdf','.aux','.out','.synctex.gz'}
        n_new=0
        for src in sorted(HERE.iterdir()):
            if not src.is_file() or src.suffix.lower() in skip_extensions or src.name.endswith('.synctex.gz'):
                continue
            if src.name.startswith('.') or src.name=='R60_LATEX_BUILD.log' and src.stat().st_size>200000:
                continue
            rel=Path('R60_EXTENSION')/src.name
            data=src.read_bytes();dest=f'{target}/{rel.as_posix()}'
            typ=zipfile.ZIP_STORED if src.suffix.lower() in ('.png','.npz','.jpg') else zipfile.ZIP_DEFLATED
            zout.writestr(dest,data,compress_type=typ,compresslevel=6)
            manifest.append((hashlib.sha256(data).hexdigest(),dest));n_new+=1
        # The sole PDF in this slim archive is the cumulative authority.
        dest=f'{target}/QLENS_R60_20261102_CUMULATIVE.pdf'
        data=newpdf.read_bytes()
        zout.writestr(dest,data,compress_type=zipfile.ZIP_STORED)
        manifest.append((hashlib.sha256(data).hexdigest(),dest))
        n_new+=1
        # README and authoritative package manifest.
        readme=(
            '# Q-LENS R60 slim cumulative authority (2026-11-02 KST)\n\n'
            '* One 386-page cumulative PDF = 382 text-and-render-verified original pages plus the R60 4-page proof.\n'
            '* Retains EVERY original non-PDF source file, numerical array, figure, manifest, code, reference and log from the uploaded R59 package without changing its bytes.\n'
            '* Historical chapter PDFs and the previous full cumulative PDF are excluded from this ZIP solely to avoid redundant embedded PDFs; those pages are present in the single integrated PDF. The original uploaded R59 ZIP remains untouched.\n'
            '* Old SHA256 manifests are historical records and may refer to PDFs omitted from this slim ZIP. Use SHA256_MANIFEST_R60.txt for this edition.\n'
            '* R54 interval radiation calculation is an archived prerequisite, not independently rerun here. No executed physical-cylinder continuum solution or experimental data are claimed.\n'
            f'* Original R59 input ZIP SHA-256: {old_sha}\n'
            f'* Original non-PDF source entries included: {n_old_nonpdf}\n'
            f'* Redundant historical PDF entries omitted: {n_redundant_pdf}\n'
            f'* New R60 additions including merged PDF: {n_new}\n'
        ).encode()
        dest=f'{target}/README_R60_CUMULATIVE.md'
        zout.writestr(dest,readme,compress_type=zipfile.ZIP_DEFLATED)
        manifest.append((hashlib.sha256(readme).hexdigest(),dest))
        manifesttext=('SHA256 manifest for R60 files, relative paths rooted at ZIP archive.\n'
                  +'\n'.join(f'{sha}  {name}' for sha,name in sorted(manifest))+'\n').encode()
        zout.writestr(f'{target}/SHA256_MANIFEST_R60.txt',manifesttext,compress_type=zipfile.ZIP_DEFLATED)
    # External real ZIP integrity and sole PDF check
    with zipfile.ZipFile(outzip) as zz:
        assert zz.testzip() is None
        pdf_names=[x for x in zz.namelist() if x.lower().endswith('.pdf')]
        assert len(pdf_names)==1,pdf_names
        assert len(zz.namelist())==len(manifest)+1
    print(json.dumps({'zip':str(outzip),'source_zip_sha256':old_sha,
      'source_nonpdf_files_preserved':n_old_nonpdf,'historical_redundant_pdf_files_omitted':n_redundant_pdf,
      'current_files_including_pdf':n_new,'included_pdf_count':len(pdf_names),
      'archive_entries':len(manifest)+1,'zip_sha256':hashlib.sha256(outzip.read_bytes()).hexdigest()},indent=2))
if __name__=='__main__':main()

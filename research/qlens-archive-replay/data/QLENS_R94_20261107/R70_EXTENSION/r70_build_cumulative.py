#!/usr/bin/env python3
"""Build cumulative PDF from actual R69 source, plus R70 exact results.
No old PDF page is recreated or re-typeset.
"""
from pathlib import Path
import fitz,hashlib,json
D=Path(__file__).resolve().parent
BASE=Path('/mnt/data')
old=BASE/'QLENS_R69_20261105_CUMULATIVE.pdf'
add=D/'QLENS_R70_GAUSSIAN_STATIC_TAIL_PROOFS_EN.pdf'
new=BASE/'QLENS_R70_20261105_CUMULATIVE.pdf'
a=fitz.open(old); b=fitz.open(add)
assert len(a)==418, len(a)
assert len(b)==3, len(b)
old_pages_hash=[hashlib.sha256(p.get_text().encode('utf-8')).hexdigest() for p in a]
out=fitz.open();out.insert_pdf(a);out.insert_pdf(b)
out.set_metadata({'title':'Q-LENS R70 Cumulative Maxwell Proofs and 27-Mode Gaussian Static Green-Tail Certificates','author':'Han Jae Jun', 'subject':'R69 418 pages retained; R70 3-page exact dyadic proof appended'})
out.save(new,garbage=3,deflate=True)
out.close()
c=fitz.open(new)
assert len(c)==421
assert all(hashlib.sha256(c[i].get_text().encode('utf-8')).hexdigest()==old_pages_hash[i] for i in range(418))
assert all(c[418+i].get_text()==b[i].get_text() for i in range(3))
print('PDF_CREATED',new,'pages',len(c),'MB',round(new.stat().st_size/1e6,2))
jsonout={'old_pages':418,'new_appendix_pages':3,'total_pages':421,'old_text_pages_exact_sha256_match':418,'appendix_text_pages_exact_match':3,'pdf_file_sha256':hashlib.sha256(new.read_bytes()).hexdigest()}
(D/'R70_PAGE_INTEGRITY.json').write_text(json.dumps(jsonout,indent=2)+'\n')

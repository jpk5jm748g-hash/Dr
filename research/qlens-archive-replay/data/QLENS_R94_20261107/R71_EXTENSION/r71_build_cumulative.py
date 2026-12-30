#!/usr/bin/env python3
"""Append 3-page R71 proof to R70 421-page unmodified PDF and verify text per page."""
from pathlib import Path
import fitz,json,hashlib
BASE=Path('/mnt/data');W=Path(__file__).resolve().parent
old=BASE/'QLENS_R70_20261105_CUMULATIVE.pdf'
append=W/'QLENS_R71_EXECUTED_FINITE_T_STATIC_INTEGRALS_EN.pdf'
new=BASE/'QLENS_R71_20261105_CUMULATIVE.pdf'
with fitz.open(old) as a, fitz.open(append) as b:
 assert len(a)==421 and len(b)==3,(len(a),len(b))
 orig=[hashlib.sha256(p.get_text().encode()).hexdigest() for p in a]
 aextra=[hashlib.sha256(p.get_text().encode()).hexdigest() for p in b]
 out=fitz.open();out.insert_pdf(a);out.insert_pdf(b)
 out.set_metadata({'title':'Q-LENS R71 Cumulative Certified Finite-T Static Green Integrals for 27 Maxwell Modes','author':'Han Jae Jun','subject':'R70 previous 421 pages preserved; R71 external static interval proof 3 pages appended'})
 out.save(new,garbage=3,deflate=True);out.close()
 with fitz.open(new) as chk:
  assert len(chk)==424
  assert all(hashlib.sha256(chk[j].get_text().encode()).hexdigest()==orig[j] for j in range(421))
  assert all(hashlib.sha256(chk[421+j].get_text().encode()).hexdigest()==aextra[j] for j in range(3))
 report={'old_pages':421,'appendix_pages':3,'new_pages':424,'original_pages_text_sha256_equal':421,'new_pages_text_sha256_equal':3,'R71_cumulative_pdf_sha256':hashlib.sha256(new.read_bytes()).hexdigest(),'size_bytes':new.stat().st_size}
 (W/'R71_PAGE_INTEGRITY.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PDF ready:',report)

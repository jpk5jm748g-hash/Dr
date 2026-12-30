#!/usr/bin/env python3
from pathlib import Path
import fitz,hashlib,json
P=Path('/mnt/data')
R=P/'qlens_r44_work'
orig=P/'QLENS_R43_20261101_SLIM_CUMULATIVE.pdf'
new=R/'R44_FINITE_CELL_HANDOFF_EN.pdf'
out=P/'QLENS_R44_20261101_SLIM_CUMULATIVE.pdf'
assert orig.exists() and new.exists()
a=fitz.open(orig);b=fitz.open(new)
assert len(a)==316,(len(a),'expected R43 316')
assert len(b)==5,(len(b),'R44 supplement should be 5')
w=fitz.open();w.insert_pdf(a);w.insert_pdf(b)
w.set_metadata({'title':'Q-LENS R44 - Exact finite-cell Maxwell handoff: cumulative 321 pages',
                'author':'Han Jae Jun','subject':'Q-LENS cumulative R28-R44; appended R44 new proof and verification'})
w.save(out,garbage=4,deflate=True)
w.close();c=fitz.open(out)
assert len(c)==321

def sha(x):return hashlib.sha256(x).hexdigest()
def pg_bytes(doc,i):
    p=doc[i]
    return b''.join(doc.xref_stream(cid) or b'' for cid in p.get_contents())
stream_equal=[];text_equal=[];rect_equal=[]
for i in range(len(a)):
    stream_equal.append(sha(pg_bytes(a,i))==sha(pg_bytes(c,i)))
    text_equal.append(sha(a[i].get_text().encode('utf8'))==sha(c[i].get_text().encode('utf8')))
    rect_equal.append(a[i].rect==c[i].rect)
assert all(stream_equal) and all(text_equal) and all(rect_equal)
for i in range(len(b)):
    assert sha(pg_bytes(b,i))==sha(pg_bytes(c,316+i))
    assert sha(b[i].get_text().encode('utf8'))==sha(c[316+i].get_text().encode('utf8'))
metrics={'r43_pages':len(a),'new_appendix_pages':len(b),'r44_cumulative_pages':len(c),
  'old_page_stream_equal':sum(stream_equal),'old_page_text_equal':sum(text_equal),
  'old_page_rect_equal':sum(rect_equal),'new_appendix_stream_equal':len(b),
  'sha256_old_pdf':sha(orig.read_bytes()),'sha256_new_pdf':sha(out.read_bytes()),
  'NOTE':'Page-level extracted text and uncompressed content-stream equality certified; embedding preserves previous 316 pages without rewriting text.'}
(R/'R44_PAGE_INTEGRITY.json').write_text(json.dumps(metrics,indent=2)+'\n')
for page in (0,315,316,318,320):
    pix=c[page].get_pixmap(matrix=fitz.Matrix(1.35,1.35),alpha=False)
    pix.save(R/f'R44_CUMULATIVE_PAGE_{page+1}.png')
print(json.dumps(metrics,indent=2))
a.close();b.close();c.close()

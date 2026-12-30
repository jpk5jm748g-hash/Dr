#!/usr/bin/env python3
from pathlib import Path
import argparse,fitz
p=argparse.ArgumentParser();p.add_argument('--output',default='QLENS_R108_CUMULATIVE.pdf');a=p.parse_args();base=Path(__file__).resolve().parents[2]
with fitz.open(base/'R107_EXTENSION/manuscript/QLENS_R107_20261128_CUMULATIVE.pdf') as old,fitz.open(base/'R108_EXTENSION/manuscript/QLENS_R108_PROOF_SOURCE.pdf') as new:
 out=fitz.open();out.insert_pdf(old);out.insert_pdf(new);out.save(a.output,garbage=0,deflate=True);out.close()
with fitz.open(a.output) as out,fitz.open(base/'R107_EXTENSION/manuscript/QLENS_R107_20261128_CUMULATIVE.pdf') as old,fitz.open(base/'R108_EXTENSION/manuscript/QLENS_R108_PROOF_SOURCE.pdf') as new:
 assert len(out)==len(old)+len(new)
 for i in range(len(old)):assert out[i].get_text()==old[i].get_text(),i
 for i in range(len(new)):assert out[len(old)+i].get_text()==new[i].get_text(),i
 # Pixel equality of boundary and sampled pages.
 for i in [0,100,250,400,len(old)-1]:assert out[i].get_pixmap(matrix=fitz.Matrix(.5,.5)).samples==old[i].get_pixmap(matrix=fitz.Matrix(.5,.5)).samples,i
 for i in range(len(new)):assert out[len(old)+i].get_pixmap(matrix=fitz.Matrix(.7,.7)).samples==new[i].get_pixmap(matrix=fitz.Matrix(.7,.7)).samples,i
 print('PASS',len(old),'base pages +',len(new),'new pages =',len(out),'cumulative pages; all page text and sampled base/all appendix renders identical')

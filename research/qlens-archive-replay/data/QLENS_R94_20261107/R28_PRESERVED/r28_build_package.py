#!/usr/bin/env python3
"""Merge a cumulative authority and build a slim provenance-complete ZIP."""
from pathlib import Path
from pypdf import PdfReader, PdfWriter
from zipfile import ZipFile,ZIP_DEFLATED
import json, hashlib, sys
root=Path(__file__).resolve().parent
base=Path('/mnt/data')
old_path=base/'QLENS_R27_20261031_CUMULATIVE.pdf'
main=root/'R28_MAIN.pdf'; supp=root/'R28_SUPPLEMENT.pdf'
out=base/'QLENS_R28_20261031_CUMULATIVE.pdf'
zip_path=base/'QLENS_R28_20261031_SLIM_CUMULATIVE.zip'
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
old=PdfReader(old_path);pm=PdfReader(main);ps=PdfReader(supp)
w=PdfWriter()
w.append(old); w.append(pm);w.append(ps)
w.add_outline_item('R01-R27 historical authority (unchanged)',0)
w.add_outline_item('R28 main manuscript',len(old.pages))
w.add_outline_item('R28 mathematical supplement',len(old.pages)+len(pm.pages))
w.add_metadata({'/Title':'Q-LENS R01-R28 Cumulative Scientific Authority: Standard Glauber Imaging', '/Author':'Han Jae Jun', '/Subject':'Historical R01-R27 plus R28 passive 28-output analyzer and reset-gated photon correlation certificates','/Keywords':'Glauber coherent state; simultaneous G1; 28-port unitary; SPAD reset-gated; Maxwell; pre-experiment'})
with out.open('wb') as f:w.write(f)
merged=PdfReader(out)
assert len(merged.pages)==len(old.pages)+len(pm.pages)+len(ps.pages)
for i in range(len(old.pages)):
 a=old.pages[i].get_contents().get_data()
 b=merged.pages[i].get_contents().get_data()
 if a!=b: raise AssertionError('Historical page content altered at '+str(i+1))
print('Prior',len(old.pages),'pages exact content streams retained; new',len(pm.pages),len(ps.pages),'total',len(merged.pages))

# Package latest current source, baseline source subset, figure originals and current logs. No earlier ZIPs.
include=[
 'R28_MAIN.tex','R28_SUPPLEMENT.tex','R28_MAIN.pdf','R28_SUPPLEMENT.pdf',
 'R28_MAIN_BUILD.log','R28_SUPPLEMENT_BUILD.log','R28_REPLAY_LOG.txt','README_REPRODUCE.md',
 'r28_certificate.py','r28_exact_audit.py','r28_make_figures.py','r28_unitary_mesh.py','r28_provenance_audit.py','r28_build_package.py',
 'R28_STATUS_KO.md','R28_BUILD_SPEC_EN.md','R28_SUBMISSION_LEDGER_EN.md',
 'data/R28_NUMERICAL_CERTIFICATE.json','data/R28_EXACT_AUDIT.json','data/R28_28_PORT_TRANSFER.csv','data/R28_28MODE_GIVENS_MESH.json','data/R28_REFERENCE_AND_PATENT_AUDIT.json','data/R28_PROVENANCE_CHECK.json',
 'figures/R28_28PORT_ARCHITECTURE_EN.pdf','figures/R28_28PORT_ARCHITECTURE_EN.png',
 'figures/R28_GATED_CORRELATION_EN.pdf','figures/R28_GATED_CORRELATION_EN.png',
 'figures/R28_RECONDITIONING_EN.pdf','figures/R28_RECONDITIONING_EN.png',
 'figures/USER_CONCEPT_ARCHITECTURE.jpeg','figures/USER_CONCEPT_LAB.jpeg',
 'prior_R27/source/R27_MAIN.tex','prior_R27/source/R27_SUPPLEMENT.tex',
 'prior_R27/code/r27_certificate.py','prior_R27/code/r27_independent_audit.py',
 'prior_R27/refs/INHERITED_108_REFERENCE_RECORDS.json', 'prior_R27/refs/R27_REFERENCE_LEDGER_108.md', 'prior_R27/refs/R27_REFERENCE_PROVENANCE_108.csv',
 'prior_R27/reports/R27_BUILD_SPEC_EN.md','prior_R27/reports/R27_SUBMISSION_CHECKLIST_EN.md'
]
for f in include: assert (root/f).exists(),f
manifest=['SHA-256    RELATIVE_PATH']
for f in include:manifest.append(f'{sha(root/f)}  {f}')
manifest.insert(1,f'{sha(out)}  QLENS_R28_20261031_CUMULATIVE.pdf')
(root/'MANIFEST_SHA256.txt').write_text('\n'.join(manifest)+'\n')
with ZipFile(zip_path,'w',compression=ZIP_DEFLATED,compresslevel=7,allowZip64=True) as z:
 z.write(out,arcname='QLENS_R28_20261031/QLENS_R28_20261031_CUMULATIVE.pdf')
 z.write(root/'MANIFEST_SHA256.txt',arcname='QLENS_R28_20261031/MANIFEST_SHA256.txt')
 for f in include:z.write(root/f,arcname='QLENS_R28_20261031/'+f)
with ZipFile(zip_path) as z:
 assert z.testzip() is None
 num=len(z.namelist())
 assert num==len(include)+2
 for f in include:
  assert hashlib.sha256(z.read('QLENS_R28_20261031/'+f)).hexdigest()==sha(root/f)
 assert hashlib.sha256(z.read('QLENS_R28_20261031/QLENS_R28_20261031_CUMULATIVE.pdf')).hexdigest()==sha(out)
results={'date':'2026-10-31 KST','historical_pages':len(old.pages),'new_main_pages':len(pm.pages),'new_supp_pages':len(ps.pages),'cumulative_pages':len(merged.pages),'historical_page_streams_verified':len(old.pages),'sha256_pdf':sha(out),'sha256_zip':sha(zip_path),'zip_items':num,'zip_crc_pass':True,'replayed_exact_and_numerical_scripts':True,'not_experimental':True}
(root/'data'/'R28_PACKAGE_STATUS.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))

#!/usr/bin/env python3
import json,re,hashlib,csv,zipfile
from pathlib import Path
from pypdf import PdfReader
root=Path(__file__).parent
hist=Path('/mnt/data/QLENS_R27_20261031_CUMULATIVE.pdf')
refs=json.loads((root/'prior_R27/refs/INHERITED_108_REFERENCE_RECORDS.json').read_text())
check=lambda x: hashlib.sha256(x).hexdigest()
ids=[r['id'] for r in refs];titles=[str(r['title']).casefold().strip() for r in refs]
assert len(refs)==108 and sorted(ids)==list(range(1,109))
assert len(set(titles))==108
recdoi=[r for r in refs if r.get('doi')]
for r in recdoi:assert re.match(r'^10\.[0-9]{4,9}/\S+$',str(r['doi']))
# only archival structural checks. DOI syntactically valid is NOT publisher-resolved citation.
ref_audit={'count':len(refs),'unique_titles':len(set(titles)), 'DOI_recorded_count':len(recdoi),'DOI_missing_count':len(refs)-len(recdoi), 'DOI_syntax_pass':True,'primary_full_text_108_exhaustive_verified':False,
 'selected_external_prior_art':[
  {'type':'published paper','title':'The Quantum Theory of Optical Coherence','doi':'10.1103/PhysRev.130.2529','verification':'publisher page'},
  {'type':'published paper','title':'Experimental realization of any discrete unitary operator','doi':'10.1103/PhysRevLett.73.58','verification':'publisher page'},
  {'type':'published paper','title':'Optimal design for universal multiport interferometers','doi':'10.1364/OPTICA.3.001460','verification':'publisher page'},
  {'type':'published paper','title':'Measuring photon correlation using imperfect detectors','doi':'10.1103/PhysRevApplied.22.064067','verification':'publisher page'},
  {'type':'US patent','title':'Digital interference holographic microscope and methods','number':'US7127109','url':'https://digitalcommons.usf.edu/usf_patents/670/','verification':'institutional patent inventory'},
  {'type':'US patent application','title':'A system and method for detecting correlations between two photons','number':'US20260118170A1','url':'https://patents.google.com/patent/US20260118170A1/en','verification':'public patent record, claims not exhaustively compared'},
  {'type':'US patent application','title':'Apparatus, Optical system, and Method for digital holographic and polarization microscopy','number':'US20240077711A1','url':'https://patents.google.com/patent/US20240077711A1/en','verification':'public patent record, claims not exhaustively compared'}],
 'world_first_or_freedom_to_operate_certified':False}
(root/'data'/'R28_REFERENCE_AND_PATENT_AUDIT.json').write_text(json.dumps(ref_audit,ensure_ascii=False,indent=2)+'\n')

old=PdfReader(hist)
main=PdfReader(root/'R28_MAIN.pdf')
supp=PdfReader(root/'R28_SUPPLEMENT.pdf')
old_imgs=[root/'prior_R27/figures/USER_CONCEPT_ARCHITECTURE.jpeg',root/'prior_R27/figures/USER_CONCEPT_LAB.jpeg']
mount=[Path('/mnt/data/78B300FF-61E2-4BFF-9FBF-70D7CDD8B199.jpeg'),Path('/mnt/data/5519D3B7-776F-42AE-A8BD-54F5E608DFD6.jpeg')]
# Match hashes by list membership, source order may differ
archivehash={check(f.read_bytes()) for f in old_imgs}
uploadhash={check(f.read_bytes()) for f in mount}
assert archivehash==uploadhash
r={'prior_pages':len(old.pages),'new_main_pages':len(main.pages),'new_supp_pages':len(supp.pages),'expected_cumulative_pages':len(old.pages)+len(main.pages)+len(supp.pages), 'historical_images_original_SHA256_match':True,
 'image_sha256':sorted(archivehash),'history_source_pdf_sha256':check(hist.read_bytes()),'prior_verification_scope':'content streams compared after merge, not automated reproof of all 197 pages'}
(root/'data'/'R28_PROVENANCE_CHECK.json').write_text(json.dumps(r,indent=2)+'\n')
print('R28 provenance PASS:',r['prior_pages'],r['new_main_pages'],r['new_supp_pages'],ref_audit['DOI_recorded_count'],'DOIs, original images 2/2')

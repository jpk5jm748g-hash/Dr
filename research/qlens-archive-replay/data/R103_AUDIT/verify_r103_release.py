#!/usr/bin/env python3
"""Q-LENS R103 strict local release checker; never asserts lost-original byte recovery."""
from pathlib import Path
from collections import Counter
import hashlib,json,csv,sys,fitz,numpy as np
ROOT=Path(__file__).resolve().parent.parent
R103=ROOT/'R103_AUDIT'
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
ref=json.loads((ROOT/'R94_UPLOADED_SOURCE_SHA256_REFERENCE.json').read_text())
assert len(ref['files'])==1018
for rel,h in ref['files'].items():
 p=ROOT/rel
 assert p.is_file() and sha(p)==h,('R94',rel)
old=[fitz.open(ROOT/'MANUSCRIPT'/n) for n in ('QLENS_R100_20261115_CUMULATIVE.pdf','QLENS_R101_20261123_CUMULATIVE.pdf','QLENS_R102_20261124_CUMULATIVE.pdf')]
new=fitz.open(R103/'QLENS_R103_20261124_CUMULATIVE.pdf')
assert [len(d) for d in old]==[509,512,515]
assert len(new)==518
assert all(old[2][i].get_text()==new[i].get_text() for i in range(515))
assert all(old[0][i].get_text()==new[i].get_text() for i in range(509))
assert all(abs(pg.rect.width-595.276)<1 and abs(pg.rect.height-841.89)<1 for pg in new)
proof=fitz.open(R103/'QLENS_R103_EXHAUSTIVE_RECOVERY_AND_FIVE_MODE_CERTIFICATE_EN.pdf')
assert len(proof)==3
assert all(proof[j].get_text()==new[515+j].get_text() for j in range(3))
# PDFs must be the exact surviving original supplements, and LaTeX facsimiles must resolve local PDFs.
fac=R103/'VERBATIM_PDF_FACSIMILES'
fr=json.loads((fac/'R103_PDF_PAGE_CORRESPONDENCE.json').read_text())
assert len(fr['appendix_records'])==6
assert sum(x['pages'] for x in fr['appendix_records'])==19
assert all(all(x['cumulative_text_identical_per_page']) for x in fr['appendix_records'])
assert all(x['compile_pass'] for x in fr['facsimile_compilation_results'])
for r in range(95,101):
 stem=f'R{r}_ORIGINAL_PROOF_FACSIMILE.pdf'
 assert (fac/stem).is_file() and (fac/f'R{r}_REBUILD_FACSIMILE.tex').is_file()
 assert stem in (fac/f'R{r}_REBUILD_FACSIMILE.tex').read_text()
# Named original-source recovery table: exactly 17 checked, exactly 2 true original CSV bytes.
with (R103/'R103_17_CORE_ORIGINAL_RECOVERY_LEDGER.csv').open() as f:
 rr=list(csv.DictReader(f))
assert len(rr)==17
assert sum(x['original_bytes_recovered']=='True' for x in rr)==2
assert all(x['substitute_present']=='True' for x in rr)
# Verify R102 9-source exact 5-mode extension without mixing two tests within one Fourier mode.
cert=json.loads((R103/'R103_NINE_SOURCE_FIVE_MODE_EXACT_CERTIFICATE.json').read_text())['outputs'][0]
f=ROOT/'R102_REPRODUCTION/results'/cert['new_file']
assert sha(f)==cert['sha256'] and not cert['original_R100_arrays']
per=cert['per_mode_tests'];assert len(per)==10
modes={m:max(t['rigorous_lower_microV_per_m'] for t in per if t['m_positive']==m) for m in range(2,7)}
assert modes=={2:410,3:218,4:393,5:339,6:180}
assert all(len([t for t in per if t['m_positive']==m])==2 for m in modes)
assert sum(x*x for x in modes.values())==517394>719**2
# Verify R95 originally published numerical quadrature and 5 modal thresholds on a NEW field.
mg=R103/'R95_METHOD_MATCH'
mc=json.loads((mg/'R103_R95_METHOD_MATCH_EXACT_WEAK_FIVE_MODE.json').read_text())['outputs'][0]
newarray=mg/mc['new_file'];assert sha(newarray)==mc['sha256']
modebase={p['m_positive']:p['rigorous_lower_microV_per_m'] for p in mc['per_mode_tests'] if p['witness']=='base_P'}
assert modebase=={2:412,3:289,4:711,5:648,6:401}
assert 2*sum(x*x for x in modebase.values())==2678982>1635**2
for shape in ((12,8),(20,16)):
 nr,nz=shape
 file=mg/f'R103_R95_5500_Q4_PHI96_26MODE_{nr}x{nz}_RECREATED.npz'
 assert file.exists()
 with np.load(file,allow_pickle=False) as dat:
  assert np.array_equal(dat['m_orders'],np.arange(-12,14))
  assert int(dat['polynomial_degree'])==5500 and int(dat['quadrature_q'])==4 and int(dat['angular_points'])==96
  assert all(dat[k].shape==(26,nr,nz) and np.isfinite(dat[k]).all() for k in ('E_r','E_phi','E_z'))
  assert not bool(dat['is_original_R95']) and not bool(dat['certified_continuum_residual_upper'])
  assert all(np.array_equal(dat[k][12-m],sign*dat[k][12+m])
      for m in range(1,13) for k,sign in (('E_r',-1),('E_phi',1),('E_z',-1)))
 aud=json.loads((mg/f'R103_R95_5500_Q4_PHI96_{nr}x{nz}_AUDIT.json').read_text())
 assert aud['output_sha256']==sha(file)
assert not json.loads((R103/'R103_EXHAUSTIVE_SCOPE_AUDIT.json').read_text())['whole_volume_maxwell_upper_under_target_certified']
# Verify new release hash table if generated.
manifest=R103/'R103_SHA256_MANIFEST.tsv'
if manifest.exists():
 with manifest.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
 for rr in rows:
  p=ROOT/rr['relative_path']
  assert p.exists() and int(rr['bytes'])==p.stat().st_size and sha(p)==rr['sha256'],rr['relative_path']
 print('R103 SHA256 MANIFEST PASS',len(rows),'files')
print('R103 PASS: R94 1018 original bytes; 509/512/515/518 PDF pages; six compiled original-PDF facsimiles;')
print('           17 core names (2 original CSV), all new NPZ provenance, original R95 5 witness thresholds;')
print('           9-source 5-mode 719e-6 strict lower. Original R100 binaries and upper target remain NOT RESTORED.')

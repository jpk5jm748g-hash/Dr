#!/usr/bin/env python3
"""Independent, evidence-based gate for the R44 claim of a *certified* continuous Maxwell residual.
A refusal is not a claim that the field cannot be computed: the archive just lacks a certificate.
"""
import pathlib, json, math, re
ROOT=pathlib.Path(__file__).resolve().parent
import argparse,zipfile
ap=argparse.ArgumentParser()
ap.add_argument('--r44-json',type=pathlib.Path)
ap.add_argument('--r44-zip',type=pathlib.Path)
args=ap.parse_args()
choices=[args.r44_json,ROOT.parent/'R44_EXTENSION'/'R44_CORRECTED_VECTOR_DDA.json',pathlib.Path('/mnt/data/qlens_r44_work/R44_CORRECTED_VECTOR_DDA.json')]
R44=next((p for p in choices if p is not None and p.exists()),None)
if R44 is not None: data=json.loads(R44.read_text())
else:
    zfile=args.r44_zip or pathlib.Path('/mnt/data/QLENS_R44_20261101_SLIM_CUMULATIVE.zip')
    with zipfile.ZipFile(zfile) as z:
        nm=next(n for n in z.namelist() if n.endswith('/R44_EXTENSION/R44_CORRECTED_VECTOR_DDA.json'))
        data=json.loads(z.read(nm))
checks=[]
def add(name,accepted,evidence): checks.append({'criterion':name,'pass':bool(accepted),'evidence':str(evidence)})
add('all 29 modal discrete solutions for each grid',all(len(r.get('29_modal_results',[]))==29 for r in data),
    'R44 outputs: '+str([(r['h_mm'],len(r.get('29_modal_results',[]))) for r in data]))
add('complex 3-vector polarization field serialized on physical cut-cell domain',any('polarization_field' in r or 'q_vector' in r or 'polarization_npz' in r for r in data),
    'R44 JSON retains complex far-field summaries and relative algebraic residuals; it does not preserve the per-cell complex vector unknowns')
add('all-pairs physically cut-cell dyadic Green evaluation',all(r.get('other_kernel','')=='validated_exact_cut_cell' for r in data),
    'R44 source explicit other_kernel=center point dyadic approximate')
add('continuous VIE residual enclosure with units V/m',all('continuum_residual_interval_V_per_m' in r for r in data),
    'R44 JSON has no continuum_residual_interval_V_per_m')
add('verified weighted norm <=1e-5 V/m', all(r.get('continuum_weighted_residual_rigorous_upper_V_per_m',math.inf)<=1e-5 for r in data),
    'R44 does not provide any weighted continuous residual enclosure')
result={'base':'QLENS_R44_20261101_SLIM_CUMULATIVE.zip','gate':'R45_CONTINUUM_CERTIFICATION_GATE',
       'pass_all':all(x['pass'] for x in checks),'status':'NOT_CLOSED' if not all(x['pass'] for x in checks) else 'CLOSED',
       'checks':checks,
       'interpretation':'The R44 discretization is a numerical surrogate; absence of certified candidate field and interval VIE residual blocks a formal continuum error certificate.'}
(ROOT/'R45_CONTINUUM_GATE.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
for c in checks: print(('PASS' if c['pass'] else 'FAIL'),c['criterion'],':',c['evidence'])
print('GATE',result['status'])

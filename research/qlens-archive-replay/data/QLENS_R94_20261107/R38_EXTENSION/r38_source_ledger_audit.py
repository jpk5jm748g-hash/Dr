#!/usr/bin/env python3
"""Verify what R36's actual retained-mode numerical solver did/did not compute."""
from pathlib import Path
import ast, json
P=Path(__file__).resolve().parent
candidates=[P.parent/'R36_EXTENSION'/'r36_vector_verifier.py',P.parent/'QLENS_R37_20261101'/'R36_EXTENSION'/'r36_vector_verifier.py']
p=next((q for q in candidates if q.is_file()),None)
assert p is not None
s=p.read_text(); tree=ast.parse(s)
methods={n.name:n for n in tree.body if isinstance(n,ast.FunctionDef)}
assert 'assemble_and_solve' in methods and 'angular_certificate' in methods
solver=methods['assemble_and_solve']
argnames=[x.arg for x in solver.args.args]
assert 'm' not in argnames and 'kind' in argnames
assert "for kind in ['TE','TM']" in s
assert 'm=0' in s[:600]
assert 'for M in [30,40,45,50,55,60]' in s
assert 'M_bounds' in s
assert '91' not in s
j={'source_file':'R36_EXTENSION/r36_vector_verifier.py',
 'numerically_solves':'m=0, TE and TM finite-box reference models at specified meshes',
 'does_not_numerically_solve':'91 channels m=-45,..,45; exact open-domain radiating Maxwell scattering',
 'angular_certificate':'analytical Bessel tail bounds at M=30,40,45,50,55,60 only',
 'verified_by_AST_and_source_search':True}
(P/'R38_SOURCE_LEDGER_AUDIT.json').write_text(json.dumps(j,indent=2)+'\n')
print('PASS R36 solver scope: m=0 TE/TM only; M=45 is analytic angular tail cutoff')

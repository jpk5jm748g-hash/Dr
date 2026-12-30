#!/usr/bin/env python3
"""Add two outward-certified decimal interval enclosures; no new numerical integration."""
import json,hashlib
from decimal import Decimal,localcontext
from pathlib import Path
P=Path(__file__).resolve().parent
old=json.loads((P/'source/R76_EXACT_FULL_POLYNOMIAL_LOG_PANEL.json').read_text())
new=json.loads((P/'R78_CERTIFIED_STATIC_SELF_PANEL.json').read_text())
assert old['field_npz_sha256']==new['polynomial_source_sha256']
A=old['rigorous_interval_complex_V_m']; B=new['rigorous_interval_V_m']
with localcontext() as ctx:
 ctx.prec=120
 res={k:[str(Decimal(A[k][0])+Decimal(B[k][0])),str(Decimal(A[k][1])+Decimal(B[k][1]))] for k in ('Re','Im')}
 assert all(Decimal(res[k][0])<Decimal(res[k][1]) for k in res)
print('CERTIFIED FULL STATIC SELF PANEL',res)
(P/'R78_CERTIFIED_FULL_STATIC_SELF_PANEL.json').write_text(json.dumps({'source_sha256':old['field_npz_sha256'],'claim':'complete full static TE0 contribution of one single R75 source self-panel at one original interior observation point','certified_interval_V_m':res,'parts':'rigorously enclosed R76 full P logarithmic moment + R78 exact-rational complementary elliptic regular remainder','not_included':'other 139 panels, cosine and sine dynamic kernels, other 26 Maxwell modal components, full residual'},indent=2)+'\n')

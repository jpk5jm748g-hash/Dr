#!/usr/bin/env python3
"""V26 independent FLINT verification of 35 finite rational inequalities.
The Gram floor and interval caps are separately audited input data;
this script does not certify their transcendental approximations.
"""
import flint
from flint import fmpq
EPS=[0,45648567,81693413,70069825,76550416,697186,71870323,88114859,
82264801,92292858,39696333,11379407,48984802,74238572,95120839,
29331889,92755005,66259140,91675727,17781379,67752865,33838498,
40814047,66172980,8351310,97706179,77656528,44876624,67196216,
71597464,61630904,14822406,13103105,94135976,40886936,4034819]
H=[1420738,1013590,791619,650469,552772,482958,431867,390875,
358475,331419,308806,289664,272834,258155,245380,233908,223602,
214185,206080,199996,194627,189623,185264,181113,177248,174052,
171347,169666,168258,167011,165919,165076,164572,164326,164135]
assert len(EPS)==36 and len(H)==35
G_FLOOR=11542249407842
Q=10**8
ORDERED=sorted(EPS,reverse=True)
for s in range(2,37):
    E=fmpq(sum(ORDERED[:s]),Q)
    h=H[s-2]
    def energy(x): return fmpq(s*x*x,1)+(x*E+4)**2
    assert energy(h)<G_FLOOR,(s,h,'not certified')
    assert energy(h+1)>G_FLOOR,(s,h,'could enlarge')
print('FLINT',flint.__version__)
print('PASS 35 V26 sparse support threshold inequalities with exact fmpq')
print('s=2 H:',H[0],'; s=36 H:',H[-1])
print('SCOPE: inequality-only check; source integer lattice and interval rounding are locally certified.')

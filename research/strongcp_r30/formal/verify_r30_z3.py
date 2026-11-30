#!/usr/bin/env python3
"""R30: exact QF_NRA cross-check of periodic two-site covariance filtering.
Synthetic algebraic certificate only; not an interacting SU(3) computation.
"""
from z3 import Reals, RealVal, SolverFor, unsat, sat, get_version_string
a, b, t = Reals("a b t")
base = [a >= b, b >= 0, t >= 0, t <= 1]
d = t*t + (1-t)*(1-t)
e = 2*t*(1-t)
c0 = a*d - b*e
c1 = -b*d + a*e
def prove(name, bad, assumptions=()):
    s = SolverFor("QF_NRA")
    s.set(timeout=120000)
    s.add(*(base+list(assumptions)))
    s.add(bad)
    result = s.check()
    if result != unsat: raise RuntimeError(f"{name}: expected UNSAT, got {result}; model={s.model() if result == sat else '-'}")
    print(f"UNSAT_CERT {name}")
prove("charge_susceptibility_exact", c0+c1 != a-b)
prove("covariance_psd_zero_mode", c0+c1 < 0)
prove("covariance_psd_pi_mode", c0-c1 < 0)
prove("contact_sign_flip_at_half_filter", c1 <= 0, [a > b, t == RealVal('1/2')])
prove("pi_mode_exact_identity", c0-c1 != (a+b)*(2*t-1)*(2*t-1))
s = SolverFor("QF_NRA")
s.add(a==2,b==1,t==RealVal('1/2'), -b<0,c1>0,c0+c1==1)
if s.check()!=sat: raise RuntimeError("counterexample not SAT")
print("SAT_COUNTEREXAMPLE a=2 b=1 t=1/2; C(1)=-1; filtered_C(1)=1/2")
print("Z3_VERSION",get_version_string())
print("R30_Z3_PASS 6 cases")

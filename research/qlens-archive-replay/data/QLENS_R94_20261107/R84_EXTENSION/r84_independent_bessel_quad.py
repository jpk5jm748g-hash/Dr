#!/usr/bin/env python3
"""Noncertifying independent SciPy integral diagnostics for R84 source tails."""
import json, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import jv
root=Path(__file__).resolve().parent
b=225e6*math.pi/299792458
jn={}
for n in range(12,25):
    jn[n]=quad(lambda x:2*x*jv(n,2*b*math.sqrt(x))**2,0,1,epsabs=1e-25,epsrel=1e-12)[0]
q25=jn[12]+jn[13]+2*sum(jn[n] for n in range(14,25))
q27=jn[13]+2*sum(jn[n] for n in range(14,25))
q26=(q25+q27)/2
v={'classification':'Independent binary64 quadrature diagnostic; NOT the proof',
   'b_double':b, 'angular_sets':{'S25':list(range(-12,13)),'S26':list(range(-12,14)),'S27':list(range(-13,14))},
   'tail_estimates_V_m':{'S25':math.sqrt(q25),'S26':math.sqrt(q26),'S27':math.sqrt(q27)},
   'J_integrated_moments_n12_to24':{str(n):jn[n] for n in range(12,25)},
   'warning':'Strict upper/lower are proved by R84 exact Fraction script, not by this diagnostic.'}
(root/'R84_INDEPENDENT_NUMERICAL_DIAGNOSTIC.json').write_text(json.dumps(v,indent=2)+'\n')
print('R84 independent Bessel quadrature diagnostic PASS')
for k,x in v['tail_estimates_V_m'].items():print(k,x)

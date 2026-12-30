"""Independent numerical checks of an exact elliptic-integral identity.
The identity itself is proved algebraically in the R75 appendix; these are only diagnostics.
"""
import json
from pathlib import Path
from math import cos,sqrt,pi
from scipy.special import ellipk,ellipe
from scipy.integrate import quad
cases=[(.011,.008,.002),(.001,.01,0),(.01,.01,.001),(.020,.004,.003)]
records=[]
for r,s,h in cases:
 d=sqrt((r+s)**2+h*h);m=4*r*s/(d*d)
 exact=2/(r*s)*(((r*r+s*s+h*h)/d)*ellipk(m)-d*ellipe(m))
 numeric=quad(lambda phi:cos(phi)/sqrt(r*r+s*s-2*r*s*cos(phi)+h*h),0,2*pi,epsabs=1e-10,epsrel=1e-11,limit=1000)[0]
 records.append({'r':r,'s':s,'h':h,'elliptic_formula':exact,'direct_quad':numeric,'absolute_difference':abs(exact-numeric)})
assert max(r['absolute_difference'] for r in records)<1e-8
(Path(__file__).resolve().parent/'R75_ELLIPTIC_IDENTITY_DIAGNOSTICS.json').write_text(json.dumps({'identity_algebraic_exact':True,'numerical_checks':records,'no_continuum_residual_certification':True},indent=2)+'\n')
print(json.dumps(records,indent=2))

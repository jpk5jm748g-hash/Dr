# float proposal only (not part of the proof): C* for the temperature in $T441, and a bracket [Clo, Chi] around it
import os, json
fl = {}
exec(open('e441g.py').read().split("for C in")[0], fl)
from scipy.optimize import brentq
Cs = brentq(fl['h'], 1e8, 4e8, rtol=1e-13)
step = 5e4
Clo = int(Cs // step) * step - step; Chi = Clo + 3*step
print('T=%s float C*=%.6e bracket proposal [%d, %d]' % (os.environ.get('T441', '150'), Cs, Clo, Chi))
json.dump(dict(T=os.environ.get('T441', '150'), Cfloat=Cs, Clo=str(int(Clo)), Chi=str(int(Chi))), open('findC.json', 'w'))

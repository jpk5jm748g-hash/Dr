"""R50: Exact-rational reassembly of all 256 transformed 16x16 process-box entries.
Inputs are the *archived* binary64 FEM/RC scalars, interpreted as exact dyadics.
The output floats are rounded UP using nextafter when needed. Neither this
calculation nor the original dataset certifies continuum FEM or physical PDK.
"""
from fractions import Fraction as F
from math import nextafter,inf
import numpy as np

fr=lambda x: F(float(x))
def up(x):
    y=float(x)
    if F(y)<x: y=nextafter(y,inf)
    return y

def get_corrected_box(n, I, G, S, omega, old_box, inflation=F(100000001,100000000)):
    sc=list(map(fr,S)); omg=fr(omega); lo=F(99,100);hi=F(101,100)
    qmax=max(abs(lo**3-1),abs(hi**3-1));bmax=max(abs(lo**2-1),abs(hi**2-1));invmax=max(abs(1/lo-1),abs(1/hi-1))
    bound=[[F(0) for j in range(16)] for i in range(16)]
    for a in range(2):
        for b in range(2):
            bound[2+a][b]=qmax*sum(fr(n.V[j])**2*abs(fr(n.J[j,a,b])) for j in range(12))/2
    for a in range(2):
        for j in range(12):bound[2+a][4+j]=bmax*abs(fr(n.B[a,j]))
    for j in range(12):
        for a in range(2):bound[4+j][2+a]=abs(fr(n.B[a,j]))/fr(n.C[j])/100
        bound[4+j][4+j]=invmax*fr(G[j])/fr(n.C[j])
    qdev=max(abs(F(1,800)-F(1,900)),abs(F(1,1000)-F(1,900)))
    for a in range(2):
        for b in range(2):
            bbase=sum(fr(n.arr[j,a])*fr(n.wcur[j])*fr(n.arr[j,b]) for j in range(2))
            bound[2+a][2+b]=qdev*abs(bbase)
    for r in range(16):
        for c in range(16):bound[r][c]*=sc[c]/(omg*sc[r])
    before=[[fr(old_box[r,c])*inflation+F(1,10**24) for c in range(16)] for r in range(16)]
    corrected=[[max(before[r][c],bound[r][c]) for c in range(16)] for r in range(16)]
    differences=[(r,c,float(bound[r][c]-before[r][c])) for r in range(16) for c in range(16) if bound[r][c]>before[r][c]]
    return np.asarray([[up(t) for t in row] for row in corrected]), { 'number_underbounded_in_inflated_old':len(differences), 'mismatches':differences, 'max_absolute_entry_increase':max([v for _,_,v in differences],default=0.0), 'bound_inf_row_sum':max(float(sum(row)) for row in corrected), 'binary64_upward_converted':True }

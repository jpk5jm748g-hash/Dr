"""Compare ngspice wrdata port voltages with the independent MNA solution (tolerance 1e-6 relative to |V(n2689)|)."""
import json,numpy as np
m=json.load(open('mna_ports.json'))
d=np.loadtxt('r25_private_results/out.dat').ravel()
# wrdata with 'set wr_singlescale' (rebuild.py): ONE frequency column, then real, imag of each vector -> 1 + 2*4 = 9 numbers
assert d.size==9, ('unexpected wrdata layout', d.size)
sp=[complex(d[1+2*i],d[2+2*i]) for i in range(4)]
ref=[complex(*m[p]) for p in('n2689','n2690','n2691','n2692')]
err=max(abs(a-b) for a,b in zip(sp,ref))/abs(ref[0])
print('ngspice',sp);print('mna',ref);print('max rel diff',err)
assert err<1e-6,'MISMATCH';print('PASS')

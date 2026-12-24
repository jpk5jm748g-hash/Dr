"""Compare ngspice wrdata port voltages with the independent MNA solution (tolerance 1e-6 relative to |V(n2689)|)."""
import json,numpy as np
m=json.load(open('mna_ports.json'))
d=np.loadtxt('r25_private_results/out.dat').ravel()
# wrdata: for each vector -> frequency, real, imag
sp=[complex(d[3*i+1],d[3*i+2]) for i in range(4)]
ref=[complex(*m[p]) for p in('n2689','n2690','n2691','n2692')]
err=max(abs(a-b) for a,b in zip(sp,ref))/abs(ref[0])
print('ngspice',sp);print('mna',ref);print('max rel diff',err)
assert err<1e-6,'MISMATCH';print('PASS')

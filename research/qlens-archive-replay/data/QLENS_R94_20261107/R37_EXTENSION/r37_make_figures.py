#!/usr/bin/env python3
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import mpmath as mp
ROOT=Path(__file__).resolve().parent
D=json.loads((ROOT/'R37_PASSIVE_SCATTERING_CERTIFICATE.json').read_text())
mp.mp.dps=60
k=mp.mpf(D['computed']['k0_per_m']); a=mp.mpf('0.025');C=mp.mpf(D['computed']['C_m3'])
def delta(M,x):
    b=lambda n:(x/2)**n/mp.factorial(n)*mp.exp(x*x/(4*(n+1)))
    return 4*(b(M)/(1-x/(2*(M+1)))+b(M+2)/(1-x/(2*(M+3))))
M=np.arange(20,56)
for tag,x,sty in [('angle-independent',k*a,'-'),('specified kperp=0.30 k0',mp.mpf('.3')*k*a,'--')]:
    v=np.array([float(k*k*C/(4*mp.pi)*delta(int(m),x)) for m in M]);
    plt.semilogy(M, v,sty,label=tag,linewidth=1.9)
plt.axvline(45,linestyle=':',color='0.35',linewidth=1)
plt.xlabel('Retained Fourier cutoff M (|m| <= M)')
plt.ylabel('Upper bound on far-field amplitude / |E0| (m)')
plt.title('Passive 30 GHz finite cylinder: certified omitted scattering field')
plt.legend(fontsize=8)
plt.grid(True,which='major',linestyle=':',alpha=.4)
plt.tight_layout()
plt.savefig(ROOT/'R37_SCATTERING_TAIL_BOUNDS.pdf')
plt.savefig(ROOT/'R37_SCATTERING_TAIL_BOUNDS.png',dpi=170)
plt.close()

d=np.logspace(-3,0.7,120)
DD=mp.mpf(D['computed']['delta_M']); DDdes=mp.mpf(D['computed']['delta_M_design'])
for label,q,style in [('conservative all-angle bound',DD,'-'),('R36 specified angle',DDdes,'--')]:
    EE=[float(C*q/(4*mp.pi*mp.mpf(str(x)))*(k*k+2*k/mp.mpf(str(x))+2/mp.mpf(str(x))**2)) for x in d]
    plt.loglog(d,EE,style,linewidth=1.7,label=label)
plt.xlabel('Minimum detector-to-cylinder separation d (m)')
plt.ylabel('Scattered E-field error bound / |E0|')
plt.title('Finite-distance electromagnetic field error certificate')
plt.grid(True,which='major',linestyle=':',alpha=.4)
plt.legend(fontsize=8)
plt.tight_layout()
plt.savefig(ROOT/'R37_NEARFIELD_ERROR.pdf')
plt.savefig(ROOT/'R37_NEARFIELD_ERROR.png',dpi=170)
plt.close()
print('PASS figures generated')

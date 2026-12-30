from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent
t=np.linspace(0.025,24,2800)
z=np.exp(1j*t)
nt=np.abs(z*(t*t+1j*t-1)+1)/t**2
nr=np.abs(2*(z*(1-1j*t)-1))/t**2
fig,ax=plt.subplots(figsize=(9,4.7))
ax.plot(t,nt,label='Tangential dyadic eigenvalue / t^2',lw=1.9)
ax.plot(t,nr,label='Radial dyadic eigenvalue / t^2',lw=1.6,ls='--')
ax.axhline(51/50,linestyle='-',lw=1.5,label='R62 exact global upper bound: 51/50')
ax.axhline(13/12,linestyle=':',lw=1.2,label='R61 exact upper bound: 13/12')
ax.set_xlim(0,24)
ax.set_ylim(0.25,1.15)
ax.set_xlabel(r'Dimensionless separation $t=k|x-y|$')
ax.set_ylabel(r'$|N(t)|/t^2$')
ax.set_title('Q-LENS R62: outgoing Maxwell dyadic bound (analytic eigenvalue samples)')
ax.legend(frameon=False,fontsize=9)
ax.grid(alpha=.2)
ax.text(.99,.02,'Curves are floating-point diagnostics; 51/50 is certified\nby exact rational interval arithmetic + analytic tails',
        transform=ax.transAxes,ha='right',va='bottom',fontsize=8)
fig.tight_layout()
fig.savefig(here/'R62_KERNEL_DIAGNOSTIC.png',dpi=170)

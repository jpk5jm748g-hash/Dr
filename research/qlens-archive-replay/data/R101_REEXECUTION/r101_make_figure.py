"""Figure of the newly executed nonoriginal R101 3D field."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
fn=HERE/'R101_3D_E_H_D_B_POLARIZATION_POYNTING_NONORIGINAL.npz'
d=np.load(fn)
E=d['E_cyl_V_per_m']
mag=np.linalg.norm(E[:,0,:,:],axis=-1)
fig,ax=plt.subplots(figsize=(6.4,3.3))
image=ax.imshow(mag,extent=[-5,5,0,25],origin='lower',aspect='auto')
ax.set_xlabel('Axial coordinate z (mm)')
ax.set_ylabel('Radial coordinate r (mm)')
ax.set_title('Re-executed R101 phasor |E|, first azimuth sample')
fig.colorbar(image,ax=ax,label='Electric field amplitude (V/m)')
fig.tight_layout()
fig.savefig(HERE/'R101_ELECTRIC_FIELD_SECTION.png',dpi=220)
print('FIGURE SAVED')

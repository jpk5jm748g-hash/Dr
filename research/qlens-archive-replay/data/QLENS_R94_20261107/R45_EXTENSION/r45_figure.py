#!/usr/bin/env python3
from r45_angular_born import born_pattern,inc_angle
import numpy as np,matplotlib.pyplot as plt
from pathlib import Path
out=Path(__file__).resolve().parent
angles=np.linspace(0,180,721)
y=np.array([born_pattern(np.radians(t)) for t in angles])
plt.figure(figsize=(7.4,3.5))
plt.plot(angles,y.real,label='Re first Born');plt.plot(angles,y.imag,label='Im first Born');
plt.axvline(np.degrees(inc_angle),ls='--',lw=1,label='incident / forward angle')
plt.xlabel('Observation polar angle (degrees)');plt.ylabel(r'Far-field coefficient $E_{\infty,y}^{(1)}$ (V), $E_0=1$ V/m')
plt.title('R45 exact first-Born angular reference for the finite plasma cylinder')
plt.grid(alpha=.25);plt.legend(fontsize=8,loc='lower right');plt.tight_layout()
plt.savefig(out/'R45_ANGULAR_BORN_REFERENCE.png',dpi=170);plt.close()

#!/usr/bin/env python3
from pathlib import Path
import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
z=json.loads((D/'R53_CERTIFICATE.json').read_text())
old=z['born']['intergrid_original_difference_V'];new=z['born']['intergrid_corrected_difference_V']
fig,ax=plt.subplots(figsize=(7.2,3.3));bars=ax.bar(['R52 full discrete','R53 1st-Born corrected'],[old,new],width=.53)
ax.set_ylabel('2.50 mm / 1.25 mm far-field difference (V)');ax.set_title('Same cylinder, exact continuum Born term replacement')
ax.set_ylim(0,.012)
for b,x in zip(bars,[old,new]):ax.text(b.get_x()+b.get_width()/2,x+.00015,f'{x:.9f}',ha='center',fontsize=9)
ax.grid(axis='y',alpha=.24);fig.tight_layout();fig.savefig(D/'R53_BORN_GRID_COMPARE.png',dpi=180);plt.close(fig)
from scipy.interpolate import interp1d
# Compare constant cell tangential trace jump with smooth Gaussian reconstruction across selected z-interface
base=D.parent/'R52_EXTENSION'
if not base.exists():base=Path('/mnt/data/qlens_r52_work')
s=np.load(base/'R52_OPEN_COLLOCATION_Q20.npz');P=s['polarization'];chi=s['chi'];points=s['points'];F=P/chi[:,None]
mid=(points[1109]+points[1110])/2;sig=.0025
zs=np.linspace(-.0015,.0015,91)
f_smooth=[];f_pw=[]
for zz in zs:
 x=mid.copy();x[2]=zz
 delta=points-x;w=np.exp(-np.sum(delta*delta,axis=1)/(2*sig*sig));f_smooth.append((w@F/w.sum())[1])
 f_pw.append(F[1109 if zz<0 else 1110,1])
fig,ax=plt.subplots(figsize=(7.2,3.4));ax.plot(zs*1e3,np.real(f_pw),label='Re(E_y) piecewise constant',linewidth=1.8);ax.plot(zs*1e3,np.real(f_smooth),label='Re(E_y) Gaussian C-infinity',linewidth=1.8)
ax.axvline(0,color='k',ls=':',alpha=.4);ax.set_xlabel('z around artificial cell face (mm)');ax.set_ylabel('Re(E_y) (V/m)');ax.set_title('Artificial jump removed by analytic Gaussian reconstruction');ax.grid(alpha=.24);ax.legend(fontsize=9);fig.tight_layout();fig.savefig(D/'R53_GAUSSIAN_INTERFACE.png',dpi=180);plt.close(fig)

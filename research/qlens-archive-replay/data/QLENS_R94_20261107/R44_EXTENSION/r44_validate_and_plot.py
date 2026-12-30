#!/usr/bin/env python3
"""R44 numerical ledger checks, comparisons and figure generation (no continuum enclosure claim)."""
from pathlib import Path
import json,math,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
v=json.load(open(ROOT/'R44_EXACT_VOXEL_MOMENTS.json'))
t=json.load(open(ROOT/'R44_INTERCELL_DYADIC_QUADRATURE.json'))
r=json.load(open(ROOT/'R44_CORRECTED_VECTOR_DDA.json'))
r43=json.load(open(ROOT/'R44_R43_BASELINE_NUMERIC.json'))
assert len(v)==len(r)==len(r43)==4
assert max(abs(x['relative_exact_cell_sum_error']) for x in v)<3e-14
assert max(x['direct_vs_surface_relative'] for x in t)<2e-13
assert max(x['direct_quadrature_32_vs_48_relative'] for x in t)<2e-13
assert max(x['surface_quadrature_32_vs_48_relative'] for x in t)<2e-13
assert all(x['relative_algebraic_residual']<1e-6 and x['gmres_info']==0 for x in r)
assert all(x['29_modal_sum_minus_plane_wave_far_norm_V']<1e-8 for x in r[:2])
changes=[]
for old,new in zip(r43,r):
    p=complex(*old['multi_scattered_far_forward_xyz_V'][1]);q=complex(*new['full_plane_wave_cube_far_y_real_imag'])
    changes.append({'h_mm':new['h_mm'],'R43_original_y_real_imag_V':[p.real,p.imag],
                    'R44_corrected_y_real_imag_V':[q.real,q.imag],
                    'abs_difference_discrete_V':abs(p-q),
                    'NOTE':'Aggregate difference of three changes, NOT continuous error certificate.'})
J={'geometry_exact_sum_within_roundoff':True,'independent_volume_surface_quadrature_agreement':True,
   '29_modal_linear_reconstruction_coarse_medium_passed':True,
   'R43_to_R44_discrete_changes':changes,
   'continuum_Maxwell_certificate':False,
   'transmission_780nm_finite_plasma_certificate':False,
   'hardware_measurements':False}
(ROOT/'R44_VERIFICATION.json').write_text(json.dumps(J,indent=2)+'\n')
print(json.dumps(J,indent=2))
# Chart 1: relative error in exact integrated susceptibility (midpoint approx)
fig,ax=plt.subplots(figsize=(7.4,3.9))
h=[z['h_mm'] for z in v]
y=[100*z['relative_center_rule_error'] for z in v]
ax.axhline(0,linewidth=.75,color='gray')
ax.plot(h,y,marker='o',label='Midpoint/center-presence rule')
ax.plot(h,[0]*len(h),marker='s',label='Exact cell-moment identity')
ax.set_xlabel('Cell width h (mm)');ax.set_ylabel('Integrated contrast moment bias (%)')
ax.set_title('R44 - analytic cylinder geometry correction')
ax.grid(alpha=.2);ax.legend(frameon=False,fontsize=8)
fig.tight_layout();fig.savefig(ROOT/'R44_VOXEL_MOMENT_ERROR.png',dpi=190);plt.close(fig)
# Chart 2 corrected DDA output across grids
fig,ax=plt.subplots(figsize=(7.4,3.9))
ax.plot(h,[z['full_plane_wave_cube_far_y_real_imag'][0] for z in r],marker='o',label='Real part')
ax.plot(h,[z['full_plane_wave_cube_far_y_real_imag'][1] for z in r],marker='s',label='Imaginary part')
ax.set_xlabel('Cell width h (mm)');ax.set_ylabel('Far-field amplitude coefficient (V)')
ax.set_title('R44 - corrected discrete scattering; not continuum certified')
ax.grid(alpha=.2);ax.legend(frameon=False,fontsize=8)
fig.tight_layout();fig.savefig(ROOT/'R44_CORRECTED_DISCRETE_FAR.png',dpi=190);plt.close(fig)

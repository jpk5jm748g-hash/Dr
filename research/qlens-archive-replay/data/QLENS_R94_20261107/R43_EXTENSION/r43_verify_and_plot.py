#!/usr/bin/env python3
"""Independent exact-formula checks, Taylor remainder, and numerical ledger R43.
All numerical enclosures explicitly labeled formal (analytic) vs quadrature estimates.
"""
from pathlib import Path
import json,math
import numpy as np
from scipy.special import roots_legendre
import matplotlib.pyplot as plt
from cubical_self import J_surf, j_zero, S_cube, S_approx, lower_real_correction, k
ROOT=Path(__file__).resolve().parent
old=json.loads((ROOT/'source/R42_VECTOR_DDA_BENCHMARK.json').read_text())
new=json.loads((ROOT/'R43_CUBE_SELF_DDA_NUMERIC.json').read_text())
modal=json.loads((ROOT/'R43_CUBE_SELF_29MODE_NUMERIC.json').read_text())

def independent_series_self(h,N=25,ngauss=80):
    a=0.5; x=k*h
    z,w=roots_legendre(ngauss)
    y=(z+1)*a/2; wy=w*a/2
    Y,Z=np.meshgrid(y,y,indexing='ij'); W=wy[:,None]*wy[None,:]
    rr=np.sqrt(a*a+Y*Y+Z*Z)
    total=0j
    for n in range(N+1):
        if n==0: M=j_zero(1.0)
        else: M=24*a/(n+2)*np.sum(W*rr**(n-1))
        total+=(1j*x)**n/math.factorial(n)*M
    sc=-1/3+(x*x)/(6*math.pi)*total
    rmax=math.sqrt(3)/2
    # Taylor integral bound: e^{x*rmax} (x*rmax)^{N+1} / (N+1)! * J0
    Jerr=math.exp(x*rmax)*(x*rmax)**(N+1)/math.factorial(N+1)*j_zero(1.0)
    Serr=(x*x)/(6*math.pi)*Jerr
    return sc,Serr

rows=[]
for a in new:
 h=a['h_m'];o=min(old,key=lambda z:abs(z['h_m']-h))
 s=S_cube(h);sa=S_approx(h);is2,taybound=independent_series_self(h)
 s32=S_cube(h,32);s96=S_cube(h,96)
 ov=complex(*o['multi_scattered_far_forward_xyz_V'][1]);nv=complex(*a['multi_scattered_far_forward_xyz_V'][1])
 rows.append({'h_mm':h*1e3,'included_material_cells':a['included_material_cells'],
 'k_h':k*h,'S_cube_re':float(s.real),'S_cube_im':float(s.imag),
 'S_approx_re':float(sa.real),'S_approx_im':float(sa.imag),
 'missing_self_re':float((s-sa).real),'missing_self_im':float((s-sa).imag),
 'strict_analytical_lower_bound_missing_real':lower_real_correction(h),
 'independent_taylor_absolute_difference':float(abs(is2-s)),
 'analytical_taylor_truncation_upper_bound':taybound,
 'gauss_32_vs_96_difference':float(abs(s32-s96)),
 'R42_original_forward_y_real_V':float(ov.real),'R42_original_forward_y_imag_V':float(ov.imag),
 'R43_corrected_forward_y_real_V':float(nv.real),'R43_corrected_forward_y_imag_V':float(nv.imag),
 'original_vs_corrected_forward_y_complex_difference_V':float(abs(nv-ov)),
 'R42_original_relative_GMRES_residual':o['approx_relative_linear_residual'],
 'R43_corrected_relative_GMRES_residual':a['approx_relative_linear_residual']})
for x in modal:
 row=min(rows,key=lambda a:abs(a['h_mm']-1000*x['h_m']))
 m=x['29_discrete_vector_modal_handoffs']
 row['R43_29mode_superposition_difference_V']=m['angular_truncation_plus_solver_discrete_far_difference_V']
 row['R43_29mode_max_relative_GMRES_residual']=m['maximum_modal_relative_algebraic_residual']

outfile=ROOT/'R43_VERIFICATION.json'
out={'model':'30GHz R42 finite graded plasma cylinder; E0=1V/m','Nseries':25,
 'mathematical_status':'cube self integral and face-reduction identity EXACT; numeric surface quadrature stable but not interval-certified; DDA remains discrete surrogate',
 'formula':'S_cube=-1/3+(k^2/(6*pi))*integral_cube(exp(i*k*r)/r) dV',
 'strict_positive_real_missing_self_bound':'k^2*J0/(6*pi)*(1-3*(k*h)^2/8), if positive; J0=h^2*(6*log((1+sqrt(3))/sqrt(2))-pi/2)',
 'rows':rows}
outfile.write_text(json.dumps(out,indent=2)+'\n')
for r in rows:
 print('h_mm',r['h_mm'],'DDA |delta far|',r['original_vs_corrected_forward_y_complex_difference_V'],'self real lower',r['strict_analytical_lower_bound_missing_real'],'taylor check',r['independent_taylor_absolute_difference'],'tail trunc bound',r['analytical_taylor_truncation_upper_bound'])

x=np.array([v['h_mm'] for v in rows]);y=np.array([v['original_vs_corrected_forward_y_complex_difference_V'] for v in rows]);
plt.figure(figsize=(7.4,4.1))
plt.plot(x,y,marker='o')
plt.xlabel('Cubic cell size h (mm)')
plt.ylabel('Change in forward scattered amplitude (V)')
plt.title('R43: finite-cube self-term correction vs R42 approximation')
plt.grid(alpha=.25)
plt.tight_layout()
plt.savefig(ROOT/'R43_SELF_CORRECTION_CONVERGENCE.png',dpi=180)
plt.close()

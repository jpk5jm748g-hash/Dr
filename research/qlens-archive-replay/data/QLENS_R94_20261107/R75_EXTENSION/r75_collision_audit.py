#!/usr/bin/env python3
"""R75: exact structural quadrature collision audit for R74 TE0 holdout.
No continuum error claim. Independent direct reproduction of same-point angular self term.
"""
import sys,json,math,hashlib
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p/'R74_EXTENSION'))
from r74_m0_refinement import (AxisRegularSpectralBasis,A,L,K,chi)
source=p/'R74_EXTENSION'/'R74_TE0_14x10_SOLUTION.npz'
f=np.load(source)
assert f['E_phi'].shape==(14,10)
b=AxisRegularSpectralBasis(14,10)
coeff=f['E_phi'].ravel()
q3,w3=leggauss(3)
q5,w5=leggauss(5)
# q3 and q5 share local center, exactly, for any cell (leggauss nodes center =0)
assert q3[1]==q5[2]==0
assert abs(w5[2]-128/225)<1e-14
# Formula based on source sampling: w = r * Delta r * Delta z * (w5mid/2)^2.
# Gaussian weight on mapped [0,1] = 0.28444444 = 64/225
w_mid=w5[2]/2
assert abs(w_mid-64/225)<1e-14
ra=A/14; za=L/10
r_center=np.tile((np.arange(14)+.5)*ra,(10,1)).T.ravel()
z_center=np.tile((np.arange(10)+.5)*za-L/2,(14,1)).ravel()
E=b.evaluate(r_center,z_center)@coeff
P=chi(r_center)*E
source_weight=r_center*ra*za*w_mid**2
# V_N = k^2/2 * (srcweight * chi*E) * [1/N sum cos*exp(ikR)/R],
# and V_N = slope * log(N) + O(1), slope = k^2 srcweight P / (2*pi*r)
slope=(K*K/(2*math.pi)) * ra*za*w_mid**2*P
idx=6*10+4
r=float(r_center[idx]);z=float(z_center[idx]); v=E[idx]
print('chosen cell i=6,j=4','r=',r,'z=',z,'Ephi=',v,'chi=',chi(r),'P=',P[idx])
print('slope',slope[idx],'abs',abs(slope[idx]))
rows=[]
for N in [96,192,384,768,1536,3072,6144,12288]:
 theta=2*math.pi*(np.arange(N)+.5)/N
 R=2*r*np.abs(np.sin(theta/2))
 aN=(np.cos(theta)*np.exp(1j*K*R)/R).mean()
 val=(K*K/2)*source_weight[idx]*P[idx]*aN
 rows.append({'Nphi':N,'self_term_re_V_m':float(val.real),'self_term_im_V_m':float(val.imag),
              'self_term_abs_V_m':float(abs(val)),'self_term_over_logN_re':float((val/math.log(N)).real),
              'self_term_over_logN_im':float((val/math.log(N)).imag)})
 print('N',N,'self term',val,'/logN',val/math.log(N))
print('all 140 midpoint P nonzero:',bool(np.all(np.abs(P)>1e-12)))
out={'finding':'qobs=3 and qsrc=5 tensor Gauss share all 140 cell centers; angular m0 Green self quadrature diverges logarithmically for fixed qsrc as Nphi grows','quadrature_center_equal':True,'source_weight_center_unit_interval':str(64/225),'num_shared_target_source_radial_axial_pairs':140,'example_cell_0indexed':[6,4],'example_r_m':r,'example_z_m':z,'example_Ephi_complex':[float(v.real),float(v.imag)],'example_polarization_complex':[float(P[idx].real),float(P[idx].imag)],'predicted_logarithmic_slope_complex_V_m':[float(slope[idx].real),float(slope[idx].imag)],'predicted_logarithmic_slope_abs_V_m':float(abs(slope[idx])),'all_140_nonzero_P':bool(np.all(np.abs(P)>1e-12)),'self_azimuthal_results':rows,'saved_npz_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'interpretation':'R74 q3-target/q5-source holdout sequence is not consistent as Nphi->infty with qsrc fixed. This does not bound true continuum residual or guarantee success with new quadrature.'}
(p/'R75_COLLISION_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')

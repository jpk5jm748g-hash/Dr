#!/usr/bin/env python3
"""Independent audit of R50 vs R51 fields on the *auxiliary periodic* FFT grid.
Uses scipy.fft for curl and numpy.fft for independent cross-check; never certifies open-boundary continuum Maxwell.
"""
from pathlib import Path
import json, hashlib
import numpy as np
import scipy.fft as sf
BASE=Path(__file__).resolve().parent
R50=BASE.parent/'R50_EXTENSION'/'R50_GAUSS_PROJECTED_T3_FIELD.npz'
if not R50.exists():R50=Path('/mnt/data/qlens_r50_analysis/R50_GAUSS_PROJECTED_T3_FIELD.npz')
R51=BASE/'R51_T3_FULLCURL_SOLUTION.npz'
a=np.load(R50);b=np.load(R51)
h=.0025;sh=a['chi'].shape;c=299792458.;omega=2*np.pi*30e9;k0=omega/c
kx,ky,kz=np.meshgrid(*[2*np.pi*np.fft.fftfreq(n,d=h) for n in sh],indexing='ij')
k=[kx,ky,kz];k2=kx*kx+ky*ky+kz*kz

def curlcurl_np(W):
 F=np.fft.fftn(W,axes=(0,1,2))
 dot=kx*F[...,0]+ky*F[...,1]+kz*F[...,2]
 U=np.stack([k2*F[...,j]-k[j]*dot for j in range(3)],axis=-1)
 return np.fft.ifftn(U,axes=(0,1,2))
def curlcurl_scipy(W):
 F=sf.fftn(W,axes=(0,1,2),workers=1)
 kv=np.stack(np.broadcast_arrays(kx,ky,kz),axis=-1)
 # k cross (k cross W) with negative sign gives curlcurl
 U=-np.cross(kv,np.cross(kv,F))
 return sf.ifftn(U,axes=(0,1,2),workers=1)
def P(v):
 F=np.fft.fftn(v,axes=(0,1,2));dot=kx*F[...,0]+ky*F[...,1]+kz*F[...,2]
 m=np.zeros_like(dot);np.divide(dot,k2,out=m,where=k2>0)
 return np.fft.ifftn(np.stack([k[j]*m for j in range(3)],axis=-1),axes=(0,1,2))
def metrics(name,W):
 Einc=a['E_inc'];chi=a['chi'];mask=abs(chi)>0
 R=curlcurl_np(W)-k0*k0*(W+chi[...,None]*(Einc+W))
 U=np.linalg.norm(R[mask],axis=-1)
 # Physical Maxwell PDE residual has units V/m³; normalized by k0² gives V/m
 return {'model':name,'nodes_inside':int(mask.sum()),'curl_rms_V_per_m3':float(np.sqrt(np.mean(U**2))),
 'curl_max_V_per_m3':float(U.max()),'normalized_curl_rms_V_per_m':float(np.sqrt(np.mean(U**2))/k0**2),
 'normalized_curl_max_V_per_m':float(U.max()/k0**2),
 'spectral_operator_disagreement_max_V_per_m3':float(np.max(np.linalg.norm(curlcurl_np(W)-curlcurl_scipy(W),axis=-1))),
 'P_gauss_rms_au':float(np.sqrt(np.mean(np.linalg.norm(P(W+chi[...,None]*(Einc+W)),axis=-1)**2))),
 'scattered_on_z_positive_face_max_V_per_m':float(np.max(np.linalg.norm(W[:,:,-1],axis=-1))),
 'scattered_on_z_negative_face_max_V_per_m':float(np.max(np.linalg.norm(W[:,:,0],axis=-1)))}
# R50 Gaussian correction: compare with true original gauss proj
chi=a['chi'];Einc=a['E_inc'];W0=a['W_gaussian'];xi=a['correction_grad'];
bb=W0+chi[...,None]*(Einc+W0)
relative=np.linalg.norm(P(bb-(1+chi[...,None])*xi))/np.linalg.norm(P(bb))
R50_before=metrics('R50 uncorrected Gaussian interpolation',W0)
R50_after=metrics('R50 after 28 Gauss-only corrections',W0-xi)
R51_full=metrics('R51 GMRES periodic full-vector curl Maxwell',b['W_periodic_scattered'])
# Exterior periodicity: non-zero periodic scattered radiation necessarily fails 1/r decay.
# Both saved W and xi are finite arrays defining periodic trigonometric polynomials.
run=json.loads((BASE/'R51_T3_FULLCURL_CERT.json').read_text())
assert run['gmres_info']==0
assert relative<3e-12
assert R51_full['curl_rms_V_per_m3'] <1e-5
assert run['integral_residual_max_V_per_m']<1e-8
results={'R50_relative_Gauss_projected_defect_reproduced':float(relative),
         'R50_after_28_Gauss_defect_nonzero_but_tiny':True,
         'R50_before':R50_before,'R50_after':R50_after,'R51_full_periodic':R51_full,
         'R51_integral_residual_max_V_per_m':run['integral_residual_max_V_per_m'],
         'R51_integral_residual_relative':run['integral_residual_relative_norm'],
         'R51_gmres_iterations':run['iterations'],
         'auxiliary_periodic_fullcurl_collocation_criterion':'PASS',
         'physical_outgoing_radiation_criterion':'FAIL: periodic nonzero scattered field cannot decay at infinity',
         'R41_free_space_volume_integral_residual_certified':False,
         'target_R41_volume_integral_residual_V_per_m':1e-5,
         'note':'R51 periodic integral residual uses a different Green operator from free-space R41. Compare only within same operator.',
         'input_sha256':{str(p.name):hashlib.sha256(p.read_bytes()).hexdigest() for p in [R50,R51]}}
(BASE/'R51_NUMERICAL_AUDIT.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
for row in [R50_before,R50_after,R51_full]:
 print(row['model'],'\n  curl RMS',row['curl_rms_V_per_m3'],'V/m3','normalized',row['normalized_curl_rms_V_per_m'],'V/m','\n  independent FFT difference',row['spectral_operator_disagreement_max_V_per_m3'],'\n  z faces max',row['scattered_on_z_positive_face_max_V_per_m'],row['scattered_on_z_negative_face_max_V_per_m'])
print('Gauss residual ratio (R50)=',relative)
print('R51 gmres',run['iterations'],'rel',run['integral_residual_relative_norm'],'absolute max',run['integral_residual_max_V_per_m'])

#!/usr/bin/env python3
"""R46: exact local weak-contrast / Born handoff audit of R44 finite-voxel DDA.
No claim of full continuum Maxwell error certification.
The finite-cell Born bias is an exact algebraic identity for the R44 code as alpha->0.
"""
import json, math, hashlib, pathlib
from scipy.optimize import brentq
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent
SOURCE=ROOT.parent/'R44_EXTENSION'/'R44_CORRECTED_VECTOR_DDA.json'
if not SOURCE.exists(): SOURCE=pathlib.Path('/mnt/data/qlens_r44_work/R44_CORRECTED_VECTOR_DDA.json')
rows=json.loads(SOURCE.read_text())
c=299792458.0; f=30e9; k=2*math.pi*f/c;a=.025; L=.01; beta=.5;delta=.03
s=np.array([.3,0.,math.sqrt(.91)])
born=-k*k*beta*a*a*L/(8*(1+1j*delta))
B=abs(born)

def sinc(x): return (math.sin(x)/x) if abs(x)>1e-12 else 1-x*x/6+x**4/120

def form(h): return float(np.prod([sinc(float(k*si*h/2)) for si in s]))

def sufficient(eps): return math.sqrt(24*eps/(B*k*k))

out=[]
for r in rows:
    h=r['h_mm']/1000
    F=form(h)
    sourceF=r['cube_far_factor']
    sourceBorn=complex(*r['continuum_exact_first_born_y_real_imag'])
    sourceFar=complex(*r['full_plane_wave_cube_far_y_real_imag'])
    assert abs(F-sourceF)<2e-15,(h,F,sourceF)
    assert abs(sourceBorn-born)<1e-12,(sourceBorn,born)
    Bdisc=born*F
    correct=born*(1-F)
    corrected=sourceFar+correct
    upper=B*k*k*h*h/24
    assert abs(correct)<=upper*(1+1e-10)
    out.append(dict(
      h_mm=r['h_mm'],stored_voxel_far_factor=sourceF,
      exact_forward_first_born_relative_bias=1-F,
      exact_forward_first_born_bias_abs_V=abs(correct),
      exact_voxel_first_born_real_imag_V=[Bdisc.real,Bdisc.imag],
      exact_continuum_first_born_real_imag_V=[born.real,born.imag],
      first_born_bias_correction_real_imag_V=[correct.real,correct.imag],
      original_discrete_multiple_scattering_far_real_imag_V=[sourceFar.real,sourceFar.imag],
      born_consistency_corrected_far_real_imag_V=[corrected.real,corrected.imag],
      rigorous_sufficient_bias_upper_V=upper,
      full_continuum_error_certified=False
    ))
for i,r in enumerate(out[:-1]):
    t=out[i+1]
    old=abs(complex(*r['original_discrete_multiple_scattering_far_real_imag_V'])-complex(*t['original_discrete_multiple_scattering_far_real_imag_V']))
    new=abs(complex(*r['born_consistency_corrected_far_real_imag_V'])-complex(*t['born_consistency_corrected_far_real_imag_V']))
    r['intergrid_original_difference_V']=old
    r['intergrid_born_corrected_difference_V']=new

thresholds=[]
for epsilon in [1e-2,1e-3,1e-4,1e-5]:
    root=brentq(lambda h: B*(1-form(h))-epsilon,1e-12,0.004,xtol=1e-14)
    hsuff=sufficient(epsilon)
    assert hsuff<=root
    thresholds.append(dict(target_Born_bias_V=epsilon,
                           exact_positive_root_mm=root*1000,
                           rigorous_sufficient_h_mm=hsuff*1000))

j={
 'status':'EXACT_LOCAL_FIRST_BORN_HANDOFF_FAILURE_CORRECTED_TO_ORDER_ALPHA; FULL_MAXWELL_CONTINUUM_NOT_CLOSED',
 'base':'R44 saved corrected-vector DDA results (preserved within R45 cumulative)',
 'proof_scope':'chi_alpha=alpha*chi0, alpha->0; optical forward direction t=(0.3,0,sqrt(.91)); R44 uniform voxel P and exact cube output form factor; source voxel contrast exact average',
 'theorem':'(d/dalpha) E_inf,h(0,t) = F_h(t) * (d/dalpha) E_inf,continuum(0,t); F_h=product sinc(k*t_j*h/2)',
 'Born_consistency_correction':'E_inf,h^BC(alpha,s)=E_inf,h(alpha,s)+alpha*(B_cont(s)-B_disc,h(s)); derivative at alpha=0 equals B_cont(s)',
 'status_of_final_corrected_snapshots':'algebraically corrected existing DDA results only, not a new solution of Maxwell continuum',
 'frequency_Hz':f,'k_rad_per_m':k,'cylinder_a_m':a,'cylinder_L_m':L,
 'contrast_beta':beta,'collision_delta':delta,
 'forward_Born_continuum_real_imag_V':[born.real,born.imag],
 'grid':out,'thresholds':thresholds,
 'independent_code_interface':'R44 voxel moment integration + R45 analytic Born',
 'original_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
 'missing_certificates':['physically cut-cell polarization vector field','all-pairs dyadic Green integral enclosure','29-mode weighted continuum residual enclosure <=1e-5 V/m','780nm complete finite optical plasma','hardware sensor calibration/throughput']
}
(ROOT/'R46_FIRST_BORN_HANDOFF_CERTIFICATE.json').write_text(json.dumps(j,indent=2)+'\n')
with (ROOT/'R46_BORN_CORRECTION_TABLE.csv').open('w') as io:
    import csv
    keys=['h_mm','exact_forward_first_born_relative_bias','exact_forward_first_born_bias_abs_V','rigorous_sufficient_bias_upper_V','intergrid_original_difference_V','intergrid_born_corrected_difference_V']
    wr=csv.DictWriter(io,fieldnames=keys);wr.writeheader();wr.writerows({key:r.get(key,'') for key in keys} for r in out)
print('FIRST_BORN_BIAS_CERTIFICATE_PASS',len(out),'grids')
for r in out:
    print(r['h_mm'],'mm F=',1-r['exact_forward_first_born_relative_bias'],'bias=',r['exact_forward_first_born_bias_abs_V'],'V')
print('grid threshold suff h=',thresholds[1]['rigorous_sufficient_h_mm'],'mm')

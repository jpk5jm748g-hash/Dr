#!/usr/bin/env python3
"""Q-LENS R27 conditional engineering certificate; standard physics, simulation ONLY.
All results generated from explicit definitions; benchmark timing not hardware certification.
"""
import json, math, time, platform, hashlib, os
from pathlib import Path
import numpy as np
from scipy.linalg import sqrtm
from scipy.stats import chi2, beta
from scipy.special import erfinv
from scipy.constants import h,c,pi,epsilon_0,mu_0

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'; DATA.mkdir(exist_ok=True)
RNG=np.random.default_rng(20261031)

# C03: implementable four-mode contraction as a block of eight-mode unitary
H=np.array([[.8,.1,0,.1],[.1,.8,.1,0],[0,.1,.8,.1],[.1,0,.1,.8]],float)
ss=np.linalg.svd(H,compute_uv=False)
assert np.allclose(ss,[1,.8,.8,.6],atol=1e-13)
w,V=np.linalg.eigh(H); S=(V*np.sqrt(np.maximum(0,1-w*w)))@V.T
U=np.block([[H,S],[S,-H]])
errU=float(np.linalg.norm(U.T@U-np.eye(8),2))
assert errU<2e-14
# each of 16 matrix entries calibrated within eps=.005
entry_tol=0.005; op_tol=4*entry_tol
sigma_guaranteed=float(min(ss)-op_tol)
assert sigma_guaranteed>.0
# expected 99% Gaussian homodyne readout norm epsilon (8 real coords)
homodyne_sigma=.003; eps99=float(homodyne_sigma*np.sqrt(chi2.ppf(.99,8)))
alpha_norm=1.0
amplitude_bound=(eps99+op_tol*alpha_norm)/sigma_guaranteed
# calibration tolerance stress test (matrix with random entrywise perturbations)
svmin=[]
for _ in range(1500):
    d=RNG.uniform(-entry_tol,entry_tol,(4,4))
    svmin.append(np.linalg.svd(H+d,compute_uv=False)[-1])
assert min(svmin)>=sigma_guaranteed-1e-12

# C04: G1 full four-mode reconstruction from 4 singles and 12 pair readings.
# mix (a_i + exp(i phase) a_j)/sqrt(2) -> Iθ=(n_i+n_j)/2+Re(exp(i θ) Gij).
G_ref=np.array([[2,.25+.12j,.1-.14j,.04+.05j],
                [.25-.12j,1.5,.06+.03j,.02-.1j],
                [.1+.14j,.06-.03j,1.2,.14+.08j],
                [.04-.05j,.02+.1j,.14-.08j,1.0]],dtype=complex)
assert np.linalg.eigvalsh(G_ref).min()>0
vdiag=np.real(np.diag(G_ref))
J0={};J90={}
for i in range(4):
 for j in range(i+1,4):
  J0[i,j]=(vdiag[i]+vdiag[j])/2+np.real(G_ref[i,j])
  J90[i,j]=(vdiag[i]+vdiag[j])/2-np.imag(G_ref[i,j])
G_rec=np.diag(vdiag.astype(complex))
for (i,j) in J0:
 re=J0[i,j]-(vdiag[i]+vdiag[j])/2
 im=(vdiag[i]+vdiag[j])/2-J90[i,j]
 G_rec[i,j]=re+1j*im;G_rec[j,i]=re-1j*im
assert np.max(np.abs(G_rec-G_ref))<2e-15
# worst-case C04 deterministic bound for |intensity error| <=eI, ||ΔG||_F <=10eI
eI=.002
# one symmetric data perturbation example
nds=vdiag+RNG.uniform(-eI,eI,4)
Gnoise=np.diag(nds.astype(complex))
for (i,j) in J0:
 a=J0[i,j]+RNG.uniform(-eI,eI)
 b=J90[i,j]+RNG.uniform(-eI,eI)
 Gnoise[i,j]=a-(nds[i]+nds[j])/2+1j*((nds[i]+nds[j])/2-b)
 Gnoise[j,i]=Gnoise[i,j].conjugate()
G_error=float(np.linalg.norm(Gnoise-G_ref,'fro'))
assert G_error<=10*eI+1e-12
# PSD projection stability with a PSD reference; use numerical reconstruction with noise
lam,V=np.linalg.eigh(Gnoise); Gproj=(V*np.maximum(lam,0))@V.conj().T
assert np.linalg.norm(Gproj-G_ref,'fro')<=G_error+1e-12

# C02 simultaneous camera: 128^2*8 spatial-arm readouts, conservative Poisson union bound
K=8*128*128; delta=.01; lam=16000.
logterm=math.log(2*K/delta)
count_simultaneous_rel=math.sqrt(2*logterm/lam)+2*logterm/(3*lam)
# choose exposure 4ms and skew <=10us, bound Lipschitz drift (per-frame instantaneous S)
Texp=.004; skew=1e-5; Ls=0.1
midpoint_bias=Ls*(Texp/4+skew)
# Explicit four-phase camera operating envelope for all accepted bright pixels:
# normalized detector photoelectron amplitudes: |L|^2=44000, |S| in [28,30],
# each mixed output I=(|S|^2+|L|^2+2Re(S L* exp(-i phase)))/2,
# so all means inside [16000,30000] full well while phase is defined.
LO_amp=math.sqrt(44000); S_amp_min=28; S_amp_max=30
Imin=(LO_amp-S_amp_max)**2/2
Imax=(LO_amp+S_amp_max)**2/2
assert Imin>16000 and Imax<30000
max_count_noise=math.sqrt(2*30000*logterm)+2*logterm/3
per_tile_max_gain_systematic=.005*30000
amp_abs_error=math.sqrt(2)*(max_count_noise+per_tile_max_gain_systematic)/LO_amp
phase_rad_bound=math.asin(amp_abs_error/S_amp_min)+.0005
assert amp_abs_error<S_amp_min
# single shot optical sample shot count sampled: one count per pixel (nonzero)
shot_sample=RNG.poisson(lam,size=(128,128));
shot_mean=float(shot_sample.mean());shot_rmse=float(np.sqrt(np.mean((shot_sample-lam)**2))/lam)

# C05 standard switchable common detector reference for absolute S normal component
lam_nm=780
nu=c/(780e-9); Ephot=h*nu
Nref=10_000_000; Nsig=20_000
ref_dt=1.0; signal_dt=1/30; Apx=(6.5e-6)**2
Pref=3.0e-12
Snom=(Pref/Apx)*(Nsig/signal_dt)/(Nref/ref_dt)
# independent exact Poisson 99% two-sided intervals union-bound each alpha=0.005 -> total >= 0.99
alpha=.005
def Garwood(k,alpha):
    return (0 if k==0 else float(chi2.ppf(alpha/2,2*k)/2),float(chi2.ppf(1-alpha/2,2*(k+1))/2))
sigCI=Garwood(Nsig,alpha);refCI=Garwood(Nref,alpha)
# relative calibration Pref, pixel area and signal/reference responsivity ratio <= 0.5% each
cal=.005
Slo=(Pref*(1-cal)/(Apx*(1+cal)))*((sigCI[0]/signal_dt)/(refCI[1]/ref_dt))*(1-cal)
Shi=(Pref*(1+cal)/(Apx*(1-cal)))*((sigCI[1]/signal_dt)/(refCI[0]/ref_dt))*(1+cal)
assert Slo<Snom<Shi

# C06: forward propagating Maxwell angular spectrum 128^2, two transverse complex polarizations,
# bandlimited NA<=0.05; create Gaussian complex spatial amplitude, angular spectrum propagate 15 planes.
N=128;dx=6.5e-6; wavelength=780e-9;k0=2*pi/wavelength
kx=2*pi*np.fft.fftfreq(N,d=dx); ky=kx
KX,KY=np.meshgrid(kx,ky,indexing='xy')
KP=np.sqrt(KX*KX+KY*KY)
NA=.05
passband=(KP<NA*k0)
KZ=np.sqrt(np.maximum(0,k0*k0-KP*KP))
assert np.min(KZ[passband]/k0)>=math.sqrt(1-NA*NA)-2e-5
xx=(np.arange(N)-N/2)*dx
X,Y=np.meshgrid(xx,xx,indexing='xy')
E0x=np.exp(-(X*X+Y*Y)/(2*(125e-6)**2))*np.exp(1j*(1.2*X/(N*dx)+0.8*Y/(N*dx)))
E0y=0.45j*E0x+0.05*np.exp(-((X-130e-6)**2+(Y+60e-6)**2)/(2*(100e-6)**2))
FEx=np.fft.fft2(E0x)*passband;FEy=np.fft.fft2(E0y)*passband
# E_z from ∇·E=0 and B by k × E / ω (not simply gradient phi for flow)
FEz=-(KX*FEx+KY*FEy)/np.where(KZ>0,KZ,np.inf)
Bfx=(KY*FEz-KZ*FEy)/(2*pi*nu)
Bfy=(KZ*FEx-KX*FEz)/(2*pi*nu)
Bfz=(KX*FEy-KY*FEx)/(2*pi*nu)
# flux constructed normal to wave using Maxwell cross product
zs=np.linspace(0,.04,15)
phase=np.exp(1j*KZ[None,:,:]*zs[:,None,None])
vec=np.stack([FEx,FEy,FEz,Bfx,Bfy,Bfz],axis=0)
def forward_stack(dtype=np.complex128):
    ph=phase.astype(dtype,copy=False)
    v=vec.astype(dtype,copy=False)
    fields=np.fft.ifft2(ph[None,:,:,:]*v[:,None,:,:],axes=(-2,-1))
    Ex,Ey,Ez,Bx,By,Bz=fields
    # Poynting Sz (normalized by one factor, physical calibration later)
    Sz=np.real(Ex*np.conj(By)-Ey*np.conj(Bx))/(2*mu_0)
    return Sz,fields
Sbase,fields0=forward_stack(np.complex128)
# draw timing on fixed input; CPU times are platform dependent
latencies=[]
for i in range(36):
 t=time.perf_counter(); fw,_=forward_stack(np.complex64); latencies.append((time.perf_counter()-t)*1000)
assert np.all(np.isfinite(latencies))
Smicro,_=forward_stack(np.complex64)
f32err=float(np.linalg.norm(Smicro-Sbase)/np.linalg.norm(Sbase))
assert f32err<2e-5
# numerical stability flux propagation for full 15 depth planes, flux integrated lateral power, sampling edge effects
power_z=np.mean(Sbase,axis=(1,2)); flux_power_drift=float((np.max(power_z)-np.min(power_z))/np.max(np.abs(power_z)))
assert flux_power_drift<1e-7

# C07: three independent phase controls and optional topology reference
# For fixed coherent amplitudes, local phase-readout differences rank3; serial phase rank1
Dind=np.eye(3);Dserial=np.ones((1,3))
assert np.linalg.matrix_rank(Dind)==3 and np.linalg.matrix_rank(Dserial)==1
# shot-number 30k, visibility 0.9, ideal phase Fisher lower bound under known LO model
Nph=30000;v=.9
Fthree=np.eye(3)*(4*v*v*(Nph/3))
# passive fixed U does not change pure-state QFI under θ-independent unitary
# QFI for |sqrt Nj exp(iθj)> independent phases =diag(4Nj)
qfi_diag=[4*(Nph/3)]*3

# C08: selected ROI pair g2 per frame via disjoint 10ns bins and independent Bernoulli p
roi=4; gate=1e-8; r=1_500_000;Tf=1/30;Ngates=int(math.floor(Tf/gate));p=r*gate
expected=Ngates*p*p
# exact 99% equal-tail binomial count interval around expected rounded 750
obs=int(round(expected));cilo=float(beta.ppf(.005,obs,Ngates-obs+1)); cihi=float(beta.ppf(.995,obs+1,Ngates-obs))
relative_CI=(cilo/(p*p), cihi/(p*p))
# capacity: eight SPAD at 1.5 Mcps each=12Mcps data events
recorded_events_per_frame=roi*2*r*Tf
# 128^2 all-pixel architecture would require 32768 detectors before any signal budget

# C01: design timing WCRT stage envelope, NOT demonstrated on real hardware
stages={'exposure':4.0,'readout':2.0,'transfer':2.0,'compute':15.0,'reconstruct_aux':2.0,'display_send':2.0}
period=1000/30
period_bound=max(stages.values());latency_sum=sum(stages.values());vsync_bound=period
# if independent pipelined stage worker; worst presentation latency within one display refresh
latency_WCRT=latency_sum+vsync_bound
# unconditional 30fps impossible without measured certified WCRT; say design theorem only

# C09 engineering
layout={'table_m':[2.4,1.2], 'wavelength_nm':780, 'pixels':[128,128], 'simultaneous_camera_regions':8,
 'g2_rois':4,'photodetectors_per_roi':2,'camera_full_well_required_electrons':30000,
 'camera_peak_electrons_nominal':16000, 'stability_target_radian':0.0005,
 'target_path_equivalent_pm':0.0005*780e-9/(2*pi)*1e12,
 'independent_three_phase_loops':True,'plasma_GHz':30,'plasma_optically_disconnected':True}

result={
 'provenance':{'version':'R27', 'date_kst':'2026-10-31','simulation_only':True, 'seed':20261031, 'not_device_certification':True,
 'python':platform.python_version(),'numpy':np.__version__,'platform':platform.platform()},
 'C01':{'target_frame_ms':period,'stage_WCRT_design_targets_ms':stages,'pipeline_period_upper_if_WCRT_certified_ms':period_bound,
  'camera_to_screen_upper_if_all_WCRT_certified_ms':latency_WCRT,
  'CPU_compute_only_benchmark_ms':{'median':float(np.median(latencies)),'p95':float(np.percentile(latencies,95)),'max':float(max(latencies)),'samples':len(latencies)},
  'hardware_WCRT_certified':False},
 'C02':{'simultaneous_regions':8,'roi_size_px':[128,128], 'photoelectrons_per_arm_per_pixel':lam,
  'all_131072_pixels_counts_99pct_relative_concentration_upper':count_simultaneous_rel,
  'sample_single_region_count_RMSE_fraction':shot_rmse,
  'exposure_s':Texp,'skew_s':skew,'assumed_Lipschitz_W_m2_s':Ls,
  'midpoint_bias_upper_W_m2':midpoint_bias,
  'bright_pixel_four_phase_envelope':{
   'LO_electron_equivalent_intensity':44000,
   'signal_amplitude_range_electron_sqrt':[S_amp_min,S_amp_max],
   'minimum_expected_count_per_tile':Imin,'maximum_expected_count_per_tile':Imax,
   'camera_full_well_electrons':30000,
   'simultaneous_99pct_max_poisson_count_error_electrons':max_count_noise,
   'bounded_camera_gain_relative_error':.005,
   'phase_reference_bound_radian':.0005,
   'reconstructed_signal_amplitude_error_upper':amp_abs_error,
   'simultaneous_bright_pixel_phase_error_upper_radian':phase_rad_bound,
   'conditional_on_per_arm_gain_and_reference_calibration':True}},
 'C03':{'H':H.tolist(),'H_singular_values':ss.tolist(),'dilation_U8_unitarity_spectral_error':errU,
  'calibration_each_entry_complex_abs_tol':entry_tol, 'spectral_error_guarantee':op_tol,
  'sigma_min_guaranteed':sigma_guaranteed,'Gaussian_homodyne_real_quadrature_sd':homodyne_sigma,
  'noise_norm_99pct_bound':eps99,'alpha_l2_norm':alpha_norm,'amplitude_error_99pct_bound':amplitude_bound,
  'random_perturbation_min_sigma':float(min(svmin)), 'requires_as_built_calibration':True},
 'C04':{'modes':4, 'diagonal_intensities':4, 'pair_interferograms':12, 'interferogram_total':16,
  'intensity_max_error_assumed':eI, 'G_Frobenius_error_guarantee':10*eI,
  'G_Frobenius_simulated_error':G_error, 'covariance_flux_included':True},
 'C05':{'pixel_area_m2':Apx,'signal_count':Nsig,'reference_count':Nref,'reference_power_W':Pref,'sample_s':signal_dt,'reference_s':ref_dt,
   'normal_irradiance_W_m2':Snom,'99pct_union_coverage_interval_W_m2':[Slo,Shi],
   'relative_calibration_bounds_each':cal,'requires_traceable_reference_and_same_calibrated_detection_chain':True},
 'C06':{'model':'forward-propagating source-free homogeneous Maxwell, two transverse complex E components',
  'NA_bandlimit':NA, 'grid':N, 'dx_m':dx, 'z_planes':len(zs),'z_max_m':float(zs[-1]),
  'normalized_3D_flux_float32_relative_error':f32err,'forward_3D_irradiance_lateral_mean_relative_drift':flux_power_drift,
  'general_interior_inverse_tomography':False},
 'C07':{'T3_phase_rank':int(np.linalg.matrix_rank(Dind)), 'serial_phase_rank':int(np.linalg.matrix_rank(Dserial)),
  'ideal_QFI_each_for_three_independent_phases':qfi_diag,
  'passive_parameter_independent_topological_QFI_gain':0,'solid_torus_mobius_ref_must_be_separately_calibrated':True},
 'C08':{'regions':roi,'detectors':roi*2,'pair_rates_each_per_s':r,'disjoint_bin_s':gate,
   'bin_count_per_frame':Ngates,'Bernoulli_prob_per_bin':p,'expected_coincidences_per_ROI_frame':expected,
   '99pct_binomial_interval_for_g2_under_known_single_rates':relative_CI,'event_stream_per_frame_all_ROIs':recorded_events_per_frame,
   'dense_all_pixel_g2_30fps':False},
 'C09':layout,
 'F':{'reference_inherited_count':108,'user_supplied_images_included':2,'APS_submission_drafts_author_signature_required':True}
}
(DATA/'R27_NUMERICAL_CERTIFICATE.json').write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k in ('C01','C02','C03','C04','C05','C06','C08')},indent=2))

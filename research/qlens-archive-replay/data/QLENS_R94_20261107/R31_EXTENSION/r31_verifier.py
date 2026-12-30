#!/usr/bin/env python3
"""Q-LENS R31: exact-model and deterministic synthetic numerical verifier.
No instrument measurements are read or inferred. All outputs are model-only.
"""
from __future__ import annotations
from pathlib import Path
import json, math, itertools, hashlib
import numpy as np
from scipy import constants as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.linalg import svdvals
from numpy.linalg import norm

BASE=Path(__file__).resolve().parent
(BASE/'data').mkdir(exist_ok=True)
(BASE/'figures').mkdir(exist_ok=True)
SEED=20261031
rng=np.random.default_rng(SEED)
R={'version':'R31','date_kst':'2026-10-31','status':'MODEL CHECKS PASS; NO HARDWARE DATA','seed':SEED,'checks':{}}

# R28 optical isometry and orthonormal real Hermitian parameter basis.
C=[]
for i in range(4):
 c=np.zeros(4,complex);c[i]=1/math.sqrt(7);C.append(c)
for i,j in itertools.combinations(range(4),2):
 for k in range(4):
  c=np.zeros(4,complex);c[i]=1/math.sqrt(14);c[j]=1j**k/math.sqrt(14);C.append(c)
C=np.array(C)
basis=[]
for i in range(4):
 b=np.zeros((4,4),complex);b[i,i]=1;basis.append(b)
for i,j in itertools.combinations(range(4),2):
 b=np.zeros((4,4),complex);b[i,j]=b[j,i]=1/math.sqrt(2);basis.append(b)
for i,j in itertools.combinations(range(4),2):
 b=np.zeros((4,4),complex);b[i,j]=1j/math.sqrt(2);b[j,i]=-1j/math.sqrt(2);basis.append(b)
A=np.array([[np.vdot(c,b@c).real for b in basis] for c in C])
assert C.shape==(28,4) and A.shape==(28,16)
assert norm(C.conj().T@C-np.eye(4),2)<2e-15
assert abs(svdvals(A)[-1]-1/7)<1e-12
assert np.linalg.matrix_rank(A)==16

a=np.array([0.6,0.5j,0.4,-1j*math.sqrt(.23)])
G=np.outer(a.conj(),a)
g=np.array([np.trace(b@G).real for b in basis])
q=A@g
q_ref=np.real(np.einsum('ki,ij,kj->k',C.conj(),G,C))
assert norm(q-q_ref)<1e-13
assert np.min(q)>=-1e-13

# Screen computed from four exact propagating transverse plane waves. 448 COMPUTED locations,
# unrelated to R28's 448 physical port-fanout sensor pixels.
lam=780e-9; k0=2*math.pi/lam; Z0=sc.mu_0*sc.c
ang=np.deg2rad(np.array([-7.,-2.,3.,9.]))
kx=k0*np.sin(ang);kz=k0*np.cos(ang)
costheta=np.cos(ang)
Eamp=1e-3 # V/m intentionally synthetic calibrated field amplitude per unit a
flux_unit=Eamp**2/(2*Z0)
xx=np.linspace(-8e-6,8e-6,28)
zz=np.linspace(0,20e-6,16)
X,Z=np.meshgrid(xx,zz,indexing='xy')
B=[];Marr=[];S_direct=[]
for x,z in zip(X.flatten(),Z.flatten()):
 f=np.exp(1j*(kx*x+kz*z))
 K=(costheta[:,None]+costheta[None,:])/2
 M=flux_unit*K*(f[:,None]*f.conj()[None,:])
 assert norm(M-M.conj().T)<1e-19
 # independent Maxwell E_y and H_x, H_z (H field is E/Z0*k-hat cross y-hat)
 E=Eamp*np.dot(a,f)
 Hx=-Eamp/Z0*np.dot(a,costheta*f)
 S=(0.5*np.real(-E*np.conj(Hx)))
 Smat=np.trace(G@M).real
 assert abs(S-Smat)<1e-21, (S,Smat)
 m=np.array([np.trace(b@M).real for b in basis])
 assert abs(m@g-S)<1e-21
 B.append(m);Marr.append(M);S_direct.append(S)
B=np.array(B);S_direct=np.array(S_direct)
assert B.shape==(448,16)
rank_screen=int(np.linalg.matrix_rank(B))
assert rank_screen<=16
res=norm(B@g-S_direct)
assert res<1e-19

N0=1_200_000
count=rng.poisson(N0*q)
y=count/N0
ghat=np.linalg.lstsq(A,y,rcond=None)[0]
Shat=B@ghat
# Direct minimum-norm linear pixel estimator, algebraically equivalent to reconstruct G first:
W=B@np.linalg.pinv(A)
assert norm(Shat-W@y)<1e-20
assert norm(W@A-B)<1e-18
eta=y-q
Gerr=norm(ghat-g)
Serr=norm(Shat-S_direct,np.inf)
max_MF=max(norm(M,'fro') for M in Marr)
cert=max_MF * norm(eta)/(1/7)
assert Serr<=cert+1e-19
out={'C_isometry_op_error':float(norm(C.conj().T@C-np.eye(4),2)),
 'A_rank':int(np.linalg.matrix_rank(A)),'A_min_singular':float(svdvals(A)[-1]),
 'computed_screen_pixels':448, 'port_fanout_detector_pixels_from_R28':448,
 'do_not_conflate_these_two_counts':True,'screen_rank':rank_screen,
 'screen_forward_map_max_error':float(res),'synthetic_camera_photons':N0,
 'synthetic_estimated_G_parameter_error':float(Gerr),
 'synthetic_max_pixel_flux_error_W_m2':float(Serr),
 'rigorous_max_pixel_flux_noise_bound_W_m2':float(cert),
 'linear_pixel_formula':'S_hat=B A^+ y; 448 displayed numbers depend on at most 16 independent real modal parameters'}
R['checks']['screen']=out

plt.figure(figsize=(8.2,4.2))
plt.imshow(S_direct.reshape(X.shape),origin='lower',extent=[xx[0]*1e6,xx[-1]*1e6,zz[0]*1e6,zz[-1]*1e6],aspect='auto')
plt.xlabel('x (micrometre)');plt.ylabel('z (micrometre)')
plt.title('R31 4-mode Maxwell energy-flux screen (synthetic)')
plt.colorbar(label='S_z (W/m2)')
plt.tight_layout();plt.savefig(BASE/'figures'/'R31_SYNTHETIC_4MODE_SCREEN.png',dpi=180);plt.close()

# First-order coherence is demonstrably not enough to fix second-order coherence.
# Same G=diag(1,0,0,0) for |1> and coherent amplitude=1; g2=0 vs 1.
R['checks']['first_vs_second_order']={'G_identical':'diag(1,0,0,0)',
 'one_photon_fock_g2':0,'mean_one_coherent_g2':1,
 'proof':'mean n=1 both; factorial moment 0 vs 1; every 28-port first-order expectation is identical'}

# R28-specific temporal alias: 30-fps frame starts; each physical exposure is 4 ms,
# NOT 33.333 ms. Any full-period 250-Hz perturbation integrates to zero in every 4-ms window.
fps=30.; T=1/fps; exposure=.004; modulation=.15; freq=1/exposure
frames=100
means_const=np.ones(frames)
starts=np.arange(frames)*T
means_mod=1+modulation*(np.sin(2*np.pi*freq*(starts+exposure))-np.sin(2*np.pi*freq*starts))/(2*np.pi*freq*exposure)
assert np.max(np.abs(means_const-means_mod))<2e-13
R['checks']['temporal']={'fps':fps,'frame_period_s':T,'r28_exposure_s':exposure,
 'nyquist_for_frame_sampled_changes_Hz':fps/2,
 'identical_frame_mean_example':['S1(t)=1','S2(t)=1+0.15 cos(2 pi t/0.004)'],
 'alias_frequency_Hz':freq,'difference_at_time_zero':modulation,
 'max_numerical_frame_mean_difference':float(np.max(np.abs(means_const-means_mod))),
 'proof':'integral over any full 4ms cosine period is 0 regardless of 30fps start time',
 'physical_scope':'exposure-averaged optical energy flow, not instantaneous optical carrier oscillations'}

# Plasma: what is achievable in coherent-state benchmark, with tradeoff of independent spatial pixels.
f_rf=30e9
w_rf=2*math.pi*f_rf
w_opt=2*math.pi*sc.c/lam
ncr=sc.epsilon_0*sc.m_e*w_rf*w_rf/sc.e**2
nco=sc.epsilon_0*sc.m_e*w_opt*w_opt/sc.e**2
ne=.9*ncr
L=.01
phi=abs((w_opt/sc.c)*L*(math.sqrt(1-ne/nco)-1))
m=100;t=.99
s=sigm_shot=1/math.sqrt(N0*t**m)
snr_single=m*phi/sigm_shot
N_independent=448
snr_per_pixel=snr_single/math.sqrt(N_independent)
N_for_each5=25*N_independent/(m*phi)**2/(t**m)
phase_jitter_max=math.sqrt(max(0,(m*phi/5)**2-sigm_shot**2))
assert snr_single>5 and snr_per_pixel<5
assert (N_for_each5>N0)
R['checks']['plasma']={'ncrit_30GHz_m3':float(ncr),'ne_0p9_ncrit_m3':float(ne),
 'phase_780nm_single_pass_rad':float(phi),'100_pass_99pct_optical_power_t':t,
 'coherent_input_photons':N0,'single_phase_parameter_ideal_snr':float(snr_single),
 'rms_phase_shot_noise_rad':float(sigm_shot),
 'max_independent_phase_reference_rms_for_5sigma_rad':float(phase_jitter_max),
 'hypothetical_independent_spatial_bins':N_independent,
 'equal_split_SNR_per_independent_bin':float(snr_per_pixel),
 'photons_needed_for_5sigma_each_independent_bin':float(N_for_each5),
 'not_applicable_to':'R28 physical 448 pixel port fanout does NOT constitute 448 independent spatial phase bins',
 'linear_time_invariant_plasma':'No 30GHz to 780nm frequency conversion in time-invariant linear Drude permittivity; both respond separately to shared ne'}
ps=np.array([1,4,16,64,448,1024])
plt.figure(figsize=(7.6,4.1))
plt.loglog(ps,snr_single/np.sqrt(ps),'o-',label='Ideal equal-split phase SNR per independent bin')
plt.axhline(5,color='grey',ls='--',label='5-sigma benchmark')
plt.xlabel('Number of independent spatial phase bins')
plt.ylabel('Single-bin SNR')
plt.title('Photon allocation bound: 100 passes, t=0.99 (synthetic)')
plt.legend();plt.grid(alpha=.2,which='both');plt.tight_layout()
plt.savefig(BASE/'figures'/'R31_SPATIAL_PHOTON_SNR.png',dpi=180);plt.close()

# Photon tail moment envelope: quantitative g2 interval without exact hard truncation.
mu_obs=0.42;q_obs=0.28
u=0.035;v=0.07
lower=q_obs/(mu_obs+u)**2
upper=(q_obs+v)/mu_obs**2
assert lower<q_obs/mu_obs**2<upper
R['checks']['photon_tails']={'moment_partial_mu':mu_obs,'moment_partial_q':q_obs,
 'certified_missing_first_moment_upper_hypothetical':u,
 'certified_missing_second_factorial_moment_upper_hypothetical':v,
 'g2_interval_given_independent_tail_certificates':[lower,upper],
 'no_hard_cutoff_required':True,
 'not_measured':True}

# For continuous sky with absolutely summable Fourier coefficients,
# the neglected coefficient l1 tail is an exact uniform image-error bound.
anggrid=np.linspace(0,2*np.pi,4096,endpoint=False)
p_plus=(1+.5*np.cos(4*anggrid))/(2*math.pi)
p_minus=(1-.5*np.cos(4*anggrid))/(2*math.pi)
for k in range(-3,4):
 sample_plus=np.mean(p_plus*np.exp(-1j*k*anggrid))*2*math.pi
 sample_minus=np.mean(p_minus*np.exp(-1j*k*anggrid))*2*math.pi
 assert abs(sample_plus-sample_minus)<1e-14
R['checks']['astronomy']={'four_aperture_max_lag':3,
 'indistinguishable_positive_skies':'p+(theta)=(1+.5*cos(4theta))/(2pi); p-(theta)=(1-.5*cos(4theta))/(2pi)',
 'strict_smoothness_tail_certificate':'if I=sum c_k exp(ik theta) and sum_{|k|>3}|c_k|<=epsilon, then sup|I-I_{<=3}|<=epsilon',
 'arbitrary_sky_unidentified':True}

# Gravity fringe branch: delta g = 2*pi/(k_eff*T_atom^2).
T_atom=.010
k_eff=4*math.pi/lam
amb=2*math.pi/(k_eff*T_atom**2)
assert abs(amb-lam/(2*T_atom*T_atom))<1e-15
R['checks']['gravimeter']={'counterpropagating_raman_k_eff_rad_m':float(k_eff),
 'interrogation_T_s':T_atom,'single_phase_branch_period_g_m_s2':float(amb),
 'fringe_period_formula':'2pi/(k_eff*T^2)=lambda/(2*T^2)',
 'inertial_gauge':'g and platform acceleration enter as g-a_platform, requiring independent reference',
 'two_position_gradient':'delta phase cancels common platform acceleration only when geometries and timing matched',
 'actual_hardware_present':False}

# Required throughput, missing new sensor payload.
Rold=354.8906666666667e6 +8*128*128*2*fps
Vframe=Rold/fps
R['checks']['throughput']={'fps':fps,'old_declared_12SPAD_plus_camera_bytes_per_sec':Rold,
 'old_declared_bytes_per_frame':Vframe,'2ms_burst_payload_bytes_per_sec':Vframe/.002,
 'additional_sensor_bytes_per_sec_nonnegative_unknown':True,
 'sufficient_condition':'Measured worst-case stage durations and bounded queue service <= frame period; all sensors need aligned timestamps and branch-specific photons',
 'actual_hardware_30fps_proven':False}

# Long-run exact deterministic bounds checked symbolically and pointwise above; evidence classification.
(BASE/'data'/'R31_VERIFICATION.json').write_text(json.dumps(R,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
print(json.dumps({'status':R['status'],'checks':list(R['checks']),
 'screen':{k:out[k] for k in ['screen_rank','synthetic_max_pixel_flux_error_W_m2','rigorous_max_pixel_flux_noise_bound_W_m2']},
 'plasma':{'single_phase_SNR':snr_single,'hypothetical_448independent_SNR':snr_per_pixel,'Ntotal_needed':N_for_each5},
 'grav_g_period_m_s2':amb},indent=2))

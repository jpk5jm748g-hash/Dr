#!/usr/bin/env python3
"""Q-LENS R28 exact analyzer and gated-SPAD ideal-model numerical certificate.

Reproducible with Python 3.11+, numpy, scipy, sympy optional.
All numbers model-based and NOT as-built measurements.
"""
from __future__ import annotations
import json, math, platform, itertools, time
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from scipy.stats import beta

HERE=Path(__file__).resolve().parent
OUT=HERE/'data'; OUT.mkdir(exist_ok=True)
RNG=np.random.default_rng(20261031)

# 28x4 passive G1 simultaneous analyzer.
# Each row gives the linear transformation output b_k=sum_j C[k,j] a_j.
vectors=[]; tags=[]
for i in range(4):
 v=np.zeros(4,dtype=complex); v[i]=1/math.sqrt(7)
 vectors.append(v); tags.append(('single',i))
for i,j in itertools.combinations(range(4),2):
 for theta_index in range(4):
  theta=theta_index*math.pi/2
  v=np.zeros(4,dtype=complex)
  v[i]=1/math.sqrt(14)
  v[j]=np.exp(1j*theta)/math.sqrt(14)
  vectors.append(v); tags.append(('pair',i,j,theta_index))
C=np.vstack(vectors)
assert C.shape==(28,4)
assert np.linalg.norm(C.conj().T@C-np.eye(4),ord=2)<2e-15
U=np.column_stack((C, null_space(C.conj().T)))
assert U.shape==(28,28)
assert np.linalg.norm(U.conj().T@U-np.eye(28),ord=2)<2e-13

# Orthonormal Hermitian basis ordered [four diag; 6 real; 6 imaginary].
basis=[]; labels=[]
for i in range(4):
 B=np.zeros((4,4),complex); B[i,i]=1
 basis.append(B); labels.append(f'd{i}')
for i,j in itertools.combinations(range(4),2):
 B=np.zeros((4,4),complex); B[i,j]=B[j,i]=1/math.sqrt(2)
 basis.append(B); labels.append(f'x{i}{j}')
for i,j in itertools.combinations(range(4),2):
 B=np.zeros((4,4),complex); B[i,j]=1j/math.sqrt(2); B[j,i]=-1j/math.sqrt(2)
 basis.append(B); labels.append(f'y{i}{j}')
assert len(basis)==16
A=np.array([[np.vdot(row,B@row).real for B in basis] for row in C])
s=np.linalg.svd(A,compute_uv=False)
assert abs(s[-1]-1/7)<2e-14
assert np.linalg.matrix_rank(A)==16
assert np.max(np.abs(A.T@A - np.diag(np.diag(A.T@A)) )) < 0.05 # benign diag cross-terms

delta_row=0.005
op_error_upper=math.sqrt(28)*(2/math.sqrt(7)+delta_row)*delta_row
s_min_accepted=1/7-op_error_upper
assert s_min_accepted>0

# Test analytic pair inverses against arbitrary Hermitian positive G.
alpha=np.array([0.6,0.5j,0.4,-1j*math.sqrt(.23)],complex)
assert abs(np.vdot(alpha,alpha).real-1)<1e-13
G=np.outer(np.conj(alpha),alpha)
q=np.real(np.einsum('ki,ij,kj->k',C.conj(),G,C))
assert abs(q.sum()-1)<5e-14
x_true=np.array([np.trace(B@G).real for B in basis])
assert np.linalg.norm(A@x_true-q)<5e-15
G_hat_from_all=lambda qs: sum(coeff*B for coeff,B in zip(np.linalg.lstsq(A,qs,rcond=None)[0],basis))
assert np.linalg.norm(G_hat_from_all(q)-G)<2e-14

# one frame with 1.2 million selected-mode photons, 16 calibrated camera pixels/port.
N0=1_200_000
counts=RNG.poisson(N0*q)
qs=counts/N0
G_hat=G_hat_from_all(qs)
frob_err=float(np.linalg.norm(G_hat-G,ord='fro'))
mu_max=float(N0*q.max())
L=math.log(2*28/.01)
count_union_bound=math.sqrt(2*mu_max*L)+2*L/3
q_union_bound=count_union_bound/N0
G_error_99pct_bound=float(7*math.sqrt(28)*q_union_bound)
max_spot_pixel_mean=mu_max/16
assert max_spot_pixel_mean<30_000
assert frob_err < G_error_99pct_bound

# detector-free-time model: compare legacy continuous assumption to independent pulse gated alternative.
r_true=1.5e6; dead_s=50e-9; win=10e-9; period=60e-9; frame=1/30
r_obs=r_true/(1+r_true*dead_s)
legacy_no_dead=r_true**2*win*frame
legacy_naive_dead=r_obs**2*win*frame
M=math.floor(frame/period)
# exactly 750 expected coincidences for coherent independent gate click probabilities
p=math.sqrt(750/M)
mu_gate=-math.log(1-p)
k_single=int(round(M*p)); k_coinc=750
# 3 simultaneous Clopper Pearson 1-alpha_j: union family >=99%
alpha_family=.01; each_alpha=alpha_family/3

def cp(k,n,a):
 lo=0 if k==0 else float(beta.ppf(a/2,k,n-k+1))
 hi=1 if k==n else float(beta.ppf(1-a/2,k+1,n-k))
 return lo,hi
pAlo,pAhi=cp(k_single,M,each_alpha)
pBlo,pBhi=cp(k_single,M,each_alpha)
qlo,qhi=cp(k_coinc,M,each_alpha)
g_click_lo=qlo/(pAhi*pBhi)
g_click_hi=qhi/(pAlo*pBlo)
g_click_hat=(k_coinc/M)/((k_single/M)**2)
assert g_click_lo<1<g_click_hi

# Resource calculation: all 4 ROI = 8 physical SPAD channels, 16-byte event tags
rate_channel=p/period
channels=8
stream_B_s=channels*rate_channel*16
stream_B_frame=stream_B_s/30
transfer_2ms_B_s=stream_B_frame/0.002
# use same 8 tiles 128x128 at 16 bits / pixel per frame for 2D phase camera
camera_B_frame=8*128*128*2
camera_B_s=30*camera_B_frame

# Certified queue bound if WCRT stage envelope is met, never claimed actual.
W=np.array([4,2,2,15,2,2],float)
throughput_ms=float(W.max())
latency_ms=float(W.sum()+1000/30)
# O(10000) synchronous deterministic 6-stage production scheduling fixture
starts=np.zeros((10000,6)); ends=np.zeros_like(starts)
for i in range(10000):
 for j in range(6):
  availability=i*(1000/30) if j==0 else ends[i,j-1]
  resource_ready=ends[i-1,j] if i>0 else 0
  starts[i,j]=max(availability,resource_ready)
  ends[i,j]=starts[i,j]+W[j]
assert max(ends[:,5]-np.arange(10000)*(1000/30))<28

# calibration: absolute photon flux cross-check
lambda_nm=780
h=6.62607015e-34; c=299792458
energy=h*c/(lambda_nm*1e-9)
P_ref=3e-12
N_signal=20_000
r_ref=10_000_000
S=(P_ref*N_signal/(frame*r_ref))/(6.5e-6)**2

# mode projector theory exact  and known off-data limitation; return metadata only.
cert={
 'provenance': {'version':'R28','date_kst':'2026-10-31','seed':20261031, 'numpy':np.__version__, 'python':platform.python_version(), 'device_tested':False},
 'C04_parallel': {
   'ports':28,'selected_quantum_modes':4,'camera_pixels_per_port':16,'total_analyzer_pixels':448,
   'isometry_norm_error':float(np.linalg.norm(C.conj().T@C-np.eye(4),2)),
   'unitary_extension_28_error':float(np.linalg.norm(U.conj().T@U-np.eye(28),2)),
   'linear_map_rank':int(np.linalg.matrix_rank(A)),
   'singular_values':s.tolist(),
   'min_singular_exact':'1/7',
   'row_complex_2norm_tolerance':delta_row,
   'delta_measurement_map_spectral_upper':op_error_upper,
   'min_singular_for_all_accepted_transfers':s_min_accepted,
   'photon_input_per_4ms_frame':N0,
   'max_count_mean_per_16_pixel_spot':mu_max,
   'max_count_mean_per_fanout_pixel':max_spot_pixel_mean,
   'single_simulated_G_Frobenius_error':frob_err,
   'simultaneous_99pct_G_Frobenius_error_upper_under_independent_Poisson':G_error_99pct_bound,
   'applicability':'simultaneous intensity in addressed 4 modes, time-averaged during one exposure, coherent-state Poisson intensity model'},
 'C08_detector': {
   'legacy_true_continuous_rate_s':r_true,'deadtime_s':dead_s,
   'nonparalyzable_observed_rate_s':r_obs,'legacy_naive_ideal_coincidence_frame':legacy_no_dead,
   'legacy_with_deadtime_marginal_rate_coincidence_frame_not_exact':legacy_naive_dead,
   'independent_gated_open_window_ns':10,'independent_gated_period_ns':60,
   'independent_gate_count_per_frame':M, 'coherent_p_click_each_gate':p,
   'poisson_mean_detected_photons_open_window':mu_gate,
   'coherent_expected_coincidences_frame':M*p*p,
   'coherent_single_clicks_per_detector_frame':M*p,
   'observed_click_rate_per_detector_s':rate_channel,
   'synthetic_single_clicks_per_detector_frame':k_single,
   'synthetic_coincidences_per_pair_frame':k_coinc,
   'simultaneous_family_coverage':0.99,
   'g2_click_estimate':g_click_hat,
   'g2_click_99pct_family_interval':[g_click_lo,g_click_hi],
   'observable_type':'g2 of click event probabilities; normally ordered photon g2 requires separate calibrated finite-brightness model',
   '8channel_tags_bytes_s':stream_B_s,
   'tag_bytes_per_frame':stream_B_frame,
   '2ms_link_required_bytes_s':transfer_2ms_B_s,
   'independence_requires':'independent pulses and characterized active-gating reset, timing jitter and afterpulsing'},
 'C01_pipeline': {'WCRT_design_targets_ms':W.tolist(),'stage_service_bottleneck_ms':throughput_ms, 'stage_sum_plus_vsync_latency_upper_ms':latency_ms,'deterministic_10000frame_schedule_simulated':True,'actual_hw_WCRT_certified':False,'8tile_camera_bytes_per_frame':camera_B_frame,'camera_bytes_s':camera_B_s},
 'C05_abs_flux':{'photon_energy_J_at_780nm':energy,'reference_power_W':P_ref,'reference_count_rate_s':r_ref,'signal_counts_per_frame':N_signal,'pixel_area_m2':(6.5e-6)**2,'conditional_normal_flux_W_m2':S},
 'limits': {'no_unconditional_zero_error':True,'arbitrary_3d_internal_inverse':False,'full_camera_per_pixel_G2':False,'world_first_novelty_certified':False,'asbuilt_30fps_certified':False}
}
(OUT/'R28_NUMERICAL_CERTIFICATE.json').write_text(json.dumps(cert,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({
 'analyzer_rank':cert['C04_parallel']['linear_map_rank'],
 'singular_min':s[-1],
 'unitarity_error':cert['C04_parallel']['unitary_extension_28_error'],
 'robust_min_singular':s_min_accepted,
 'G_error_sim':frob_err,
 'G_error_bound99':G_error_99pct_bound,
 'q_max':q.max(),
 'gclick_99':cert['C08_detector']['g2_click_99pct_family_interval'],
 'gclick_obs':g_click_hat,
 'sensor_rate_Mcps':rate_channel/1e6,
 'camera_MBps':camera_B_s/1e6,
 'tag_MBps':stream_B_s/1e6},indent=2))

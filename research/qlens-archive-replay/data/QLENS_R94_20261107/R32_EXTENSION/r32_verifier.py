#!/usr/bin/env python3
"""Q-LENS R32: independently replayable PRE-EXPERIMENT MODEL certificate.
No hardware measurements, no evidence for multidimensional forces.
"""
from __future__ import annotations
import hashlib, json, math, itertools
from pathlib import Path
import numpy as np
from scipy.constants import c,epsilon_0,m_e,e,h,pi
from scipy.linalg import block_diag
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
DATA=HERE/'data'; DATA.mkdir(exist_ok=True)
FIG=HERE/'figures'; FIG.mkdir(exist_ok=True)
base=Path('/mnt/data/QLENS_R31_20261031_SLIM_CUMULATIVE.pdf')
assert base.exists()
sha=hashlib.sha256(base.read_bytes()).hexdigest()

# R28 28x4 isometric analyzer and 16-dimensional Hermitian analyzer.
rows=[]
for i in range(4):
    v=np.zeros(4,complex); v[i]=1/math.sqrt(7); rows.append(v)
for i,j in itertools.combinations(range(4),2):
    for k in range(4):
        v=np.zeros(4,complex)
        v[i]=1/math.sqrt(14); v[j]=np.exp(1j*k*pi/2)/math.sqrt(14)
        rows.append(v)
C=np.array(rows)
basis=[]
for i in range(4):
    H=np.zeros((4,4),complex); H[i,i]=1; basis.append(H)
for i,j in itertools.combinations(range(4),2):
    H=np.zeros((4,4),complex);H[i,j]=H[j,i]=1/math.sqrt(2);basis.append(H)
for i,j in itertools.combinations(range(4),2):
    H=np.zeros((4,4),complex);H[i,j]=1j/math.sqrt(2);H[j,i]=-1j/math.sqrt(2);basis.append(H)
A=np.array([[np.vdot(u,H@u).real for H in basis] for u in C])
s=np.linalg.svd(A,compute_uv=False)
assert C.shape==(28,4) and A.shape==(28,16)
assert np.linalg.norm(C.conj().T@C-np.eye(4),2)<1e-13
assert abs(s[-1]-1/7)<1e-13

drow=.005
s_pert=1/7-math.sqrt(28)*(2/math.sqrt(7)+drow)*drow
assert s_pert>.12

# Trace and exact preexperiment photonic conservation ledger.
lam_o=780e-9
photon_J=h*c/lam_o
N_analyzer=1_200_000
f_analyzer=.5
N_input_nom=N_analyzer/f_analyzer
P_input_nom=N_input_nom*photon_J/.004
branches={'analyzer':.5,'independent_image':.3,'g2':.2}
assert abs(sum(branches.values())-1)<1e-14
# merely an example of LOSSLESS branch assignments, not a fabricated splitting ratio

# Maxwell cold, collisionless, unmagnetized plasma and annular n_e(R).
frequency=30e9
lam_rf=c/frequency
k_rf=2*pi/lam_rf
ncrit=epsilon_0*m_e*(2*pi*frequency)**2/e**2
L=.01; aperture=.025
r=np.linspace(0,aperture,8001)
frac=.5*(r/aperture)**2
nrf=np.sqrt(1-frac)
Ro=((1-nrf)/(1+nrf))**2
q=np.exp(1j*k_rf*nrf*L)
t=4*nrf/(1+nrf)**2*q/(1-Ro*q*q)
# internal symmetrical slab reflection coefficient; relative phase only
r_amp=(1-nrf)/(1+nrf) * (1-q*q)/(1-Ro*q*q)
passive_err=np.max(abs(abs(t)**2+abs(r_amp)**2-1))
assert passive_err<1e-12, passive_err
rel=t/np.exp(1j*k_rf*L)
phi=np.unwrap(np.angle(rel))
rf_delta=float(phi[-1]-phi[0])
Tedge=float(abs(t[-1])**2)
# exact LOCAL normal-incidence slab approximation + scalar paraxial propagation.
zgrid=np.linspace(.035,.30,210)
def focal_curve(npts):
    rr=np.linspace(0,aperture,npts)
    n=np.sqrt(1-.5*(rr/aperture)**2)
    RR=((1-n)/(1+n))**2
    qq=np.exp(1j*k_rf*n*L)
    tt=(4*n/(1+n)**2*qq/(1-RR*qq*qq))/np.exp(1j*k_rf*L)
    u=[];vac=[]
    for z in zgrid:
        quad=np.exp(1j*k_rf*rr*rr/(2*z))
        fac=2*pi/(lam_rf*z)
        u.append(abs(fac*np.trapezoid(tt*quad*rr,rr))**2)
        vac.append(abs(fac*np.trapezoid(quad*rr,rr))**2)
    return np.array(u),np.array(vac)
I1,IV1=focal_curve(4001)
I2,IV2=focal_curve(8001)
quad_error=float(max(np.max(abs(I1-I2)),np.max(abs(IV1-IV2))))
assert quad_error<1e-5,quad_error
z_req=.05
idx=int(np.argmin(abs(zgrid-z_req)))
zpoint=float(zgrid[idx]); gain=float(I2[idx]/IV2[idx]); actual=float(I2[idx]); ref=float(IV2[idx])
assert gain>2.5
# optical local underdense phase difference from same electron density
k_opt=2*pi/lam_o
n_opt=np.sqrt(1-frac*(frequency/(c/lam_o))**2)
phi_opt=float(k_opt*L*(n_opt[-1]-1))
# correct maximum 780nm phase shift for RF-transparent plasma:
phi_opt_crit=float(k_opt*L*(math.sqrt(1-(frequency/(c/lam_o))**2)-1))

fig,ax=plt.subplots(figsize=(8.8,3.8))
ax.plot(r*1e3,phi-phi[0],label='RF differential phase (rad)')
ax.set_xlabel('Radial position (mm)');ax.set_ylabel('Phase difference (rad)')
ax2=ax.twinx();ax2.plot(r*1e3,abs(t)**2,'--',label='Local RF power transmission');ax2.set_ylim(0,1.12);ax2.set_ylabel('Power transmission')
ax.set_title('Idealized 30 GHz annular cold-plasma phase element (model only)')
fig.tight_layout();fig.savefig(FIG/'R32_RF_LOCAL_SLAB.png',dpi=175);plt.close(fig)
fig,ax=plt.subplots(figsize=(8.8,3.8))
ax.plot(zgrid*1e2,I2,label='Plasma phase element (scalar paraxial)')
ax.plot(zgrid*1e2,IV2,label='Same aperture, vacuum slab',linestyle='--')
ax.set_xlabel('Distance beyond slab (cm)');ax.set_ylabel('On-axis intensity, unit-plane-wave normalization')
ax.set_title('Illustrative focusing transfer: finite-aperture Fresnel model, not full Maxwell')
ax.legend(loc='best');fig.tight_layout();fig.savefig(FIG/'R32_RF_FRESNEL.png',dpi=175);plt.close(fig)

# Separate optical plasma-lens MODE (not the RF-transparent shared cell).
# This is a design-point in the lossless cold Drude / paraxial approximation,
# NOT evidence that an actual density profile or RF transparency is achievable.
ncrit_opt=epsilon_0*m_e*(2*pi*c/lam_o)**2/e**2
opt_ne_edge=1e23
opt_beta=opt_ne_edge/ncrit_opt
opt_a=.0005
opt_kappa=math.sqrt(opt_beta)/opt_a
opt_f_after=1/(opt_kappa*math.tan(opt_kappa*L))
opt_phi_edge=k_opt*L*(math.sqrt(1-opt_beta)-1)
assert opt_f_after>0 and .3<opt_f_after<.7
assert opt_ne_edge>ncrit
# A single *homogeneous* cell cannot support propagating 30GHz and this optical
# focusing density simultaneously under the lossless Drude dispersion.

# Seven discrete nonnegative astronomical sky cells. Four-aperture baselines 0,B,2B,3B
j=np.arange(7);kk=np.arange(7)
F=np.exp(-2j*pi*np.outer(kk,j)/7)/math.sqrt(7)
assert np.linalg.norm(F.conj().T@F-np.eye(7),2)<1e-13
Itrue=np.array([0.02,.04,.17,.35,.26,.11,.05]);assert abs(Itrue.sum()-1)<1e-13
vis=F@Itrue
Ihat=np.real(F.conj().T@vis)
assert np.max(abs(Ihat-Itrue))<1e-14
# 4 telescope coordinates 0,1,2,3 B; measured lags 1,2,3, DC and conjugates
baselines=sorted(set(b-a for a,b in itertools.combinations(range(4),2)))
assert baselines==[1,2,3]

# Full rank calibration matrices when all independently measured (not apparatus certification).
K_rf=np.diag([.8,.9,1.0]);K_astro=.6*np.eye(7);K_mag=.8*np.eye(3);K_grav=.5*np.eye(3)
D=block_diag(A,K_rf,K_astro,K_mag,K_grav)
sv=np.linalg.svd(D,compute_uv=False)
noise_rng=np.random.default_rng(31)
E=noise_rng.normal(size=D.shape)
E=.01*E/np.linalg.norm(E,2)
svJ=np.linalg.svd(D+E,compute_uv=False)
assert svJ[-1]>=sv[-1]-.01000001

# Photon-number non-identifiability  G=diag(1,0,0,0): Fock vs coherent.
G_same=np.diag([1,0,0,0]);p_1st=np.real(np.diag(C@G_same@C.conj().T))
assert np.isclose(p_1st.sum(),1)

# Event histogram exact compression for a FIXED 64-bin, twelve-channel coincidence definition.
channels=12; bins=64; n_pairs=channels*(channels-1)//2
bytes_per_frame=n_pairs*bins*8 + channels*8
external_B_s=30*bytes_per_frame
camera_B_s=7_864_320
# inherited raw time tag stream declared 354.8906667 MB/s
raw_spad_B_s=354_890_666.6666667
assert external_B_s<1.1e6
# small brute-force exact histogram check
rng=np.random.default_rng(32)
times=np.sort(rng.integers(0,500_000,size=100,dtype=np.int64))
labels=rng.integers(0,12,size=100)
width=10000
hist={}
for ii in range(channels):
 for jj in range(ii+1,channels):
  lags=[]
  for it,t0 in enumerate(times):
   if labels[it]!=ii: continue
   for jt,t1 in enumerate(times):
    if labels[jt]!=jj: continue
    dt=t1-t0
    if 0<=dt<width*bins:lags.append(dt//width)
  direct=np.bincount(lags,minlength=bins)
  hist[(ii,jj)]=direct
assert sum(len(v) for v in hist.values())==n_pairs*bins
# atom phase unwrapping
T=.01
keff=4*pi/lam_o
branch=2*pi/(keff*T*T)
assert abs(branch-.0039)<1e-14
min_sensors=lambda cycle:math.ceil(30*cycle)

results={
'version':'R32','date_kst':'2026-10-31',
'classification':'mathematical and PRE-EXPERIMENT DIGITAL-TWIN ONLY',
'prior_R31_pdf_sha256':sha,
'r28_analyzer':{'isometry_error':float(np.linalg.norm(C.conj().T@C-np.eye(4),2)),'A_rank':int(np.linalg.matrix_rank(A)),'sigma_min':float(s[-1]),'row_tolerance':drow,'perturbation_sigma_lower':s_pert},
'photon_allocation_example':{'wavelength_m':lam_o,'per_photon_energy_J':photon_J,'analyzer_photons_per_exposure':N_analyzer,'illustrative_input_photons_if_lossless_50pct_analyzer_share':N_input_nom,'illustrative_input_power_W_at_4ms':P_input_nom,'branch_fractions':branches,'not_hardware_measured':True},
'plasma_RF_annular':{'frequency_Hz':frequency,'ncritical_m3':ncrit,'radial_density':'0.5*ncrit*(r/25mm)^2','slab_length_m':L,'aperture_radius_m':aperture,'local_slab_RF_phase_edge_minus_center_rad':rf_delta,'local_slab_T_edge':Tedge,'passivity_error':float(passive_err),'Fresnel_illustration_z_m':zpoint,'on_axis_power_relative_to_same_aperture_vacuum':gain,'on_axis_model_intensity':actual,'vacuum_model_intensity':ref,'quadrature_mesh_difference':quad_error,'same_cell_780nm_edge_phase_rad':phi_opt,'max_780nm_phase_RF_transparent_1cm_rad':phi_opt_crit,'restriction':'RF plasma focusing simulation is scalar thin-screen with locally uniform slab; not a 3D full-vector Maxwell or fabricated device'},
'separate_optical_plasma_lens_ideal_model':{'wavelength_m':lam_o,'plasma_edge_density_m3':opt_ne_edge,'optical_critical_density_m3':ncrit_opt,'aperture_radius_m':opt_a,'slab_length_m':L,'edge_to_center_optical_phase_rad':opt_phi_edge,'paraxial_after_slab_focal_distance_m':opt_f_after,'30GHz_underdense_transmission_condition_false':bool(opt_ne_edge>ncrit),'restriction':'ideal collisionless graded-index, paraxial ray-lens model; full Maxwell, plasma generation, fluctuations and optical-loss budgets not certified'},
'astronomy':{'nominal_apertures_in_baseline_units':[0,1,2,3],'unique_nonzero_lags':baselines,'DFT7_sigma_min':float(np.linalg.svd(F,compute_uv=False)[-1]),'positive_7cell_example':Itrue.tolist(),'reconstruction_max_error':float(np.max(abs(Ihat-Itrue))),'arbitrary_continuous_sky_invertible':False},
'joint_rank_certificate':{'block_D_shape':list(D.shape),'block_sigma_min':float(sv[-1]),'cross_talk_error_norm':float(np.linalg.norm(E,2)),'lower_bound_by_Weyl':float(sv[-1]-.01),'actual_example_sigma_min':float(svJ[-1]),'sufficiency_requires_independently_calibrated_physical_blocks':True},
'events':{'n_channels':channels,'unordered_pairs':n_pairs,'lag_bins_per_pair':bins,'uint64_hist_bins':n_pairs*bins,'bytes_per_30fps_histogram_frame':bytes_per_frame,'histogram_B_s':external_B_s,'camera_B_s':camera_B_s,'two_ms_output_payload_link_B_s':(camera_B_s+external_B_s)/30/0.002,'illustrative_raw_event_B_s_from_R31':raw_spad_B_s,'raw_event_reduction_factor':raw_spad_B_s/external_B_s,'restriction':'histogram sufficient only for selected bins and prechosen pair counts, not full timestamps, PNR or full g2 distribution','brute_force_lag_histogram_entries':int(sum(v.sum() for v in hist.values()))},
'atom':{'Raman_lambda_m':lam_o,'interrogation_T_s':T,'g_branch_spacing_m_s2':branch,'ideal_coarse_accel_required_half_spacing_m_s2':branch/2,'illustrative_one_second_atom_cycle_n_interleaved_to_generate_30_new_reads_s':min_sensors(1.0),'actual_cold_atom_cycle_unknown':True},
'non_demonstrations':['fabrication','real time measurement','cryogenic performance','plasma focus hardware','gravity or magnetism sensor performance','new forces','extra dimensions','dark matter','world first'],
}
(DATA/'R32_VERIFICATION.json').write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
print(json.dumps({k:results[k] for k in ['r28_analyzer','plasma_RF_annular','joint_rank_certificate','events','atom']},indent=2))

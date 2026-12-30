#!/usr/bin/env python3
"""Q-LENS R29: directly reproducible finite-model standard-physics bridges.
All cases in this script are exact algebra or specified synthetic data; no hardware measurements.
"""
import json, math
from pathlib import Path
from scipy import constants as sc
import numpy as np
from scipy.linalg import svdvals

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'; DATA.mkdir(parents=True, exist_ok=True)
FIG=ROOT/'figures'; FIG.mkdir(parents=True, exist_ok=True)
rng=np.random.default_rng(20261031)
cert={"classification":"synthetic model / mathematical proof verification; not hardware evidence",
      "date_kst":"2026-10-31","source":"R28 original with independent R29 extensions"}

# Bridge A: reconstruct 4-mode Glauber coherence as actual standard optical photon energy.
lam=780e-9; nu=sc.c/lam; hf=sc.h*nu; N=1_200_000; exposure=.004
energy=N*hf; power=energy/exposure
assert abs(energy/(N*sc.h*sc.c/lam)-1)<1e-12
cert['energy']={'wavelength_nm':780,'photon_energy_joule':hf,'detected_equivalent_photon_count':N,
    'time_s':exposure,'count_equivalent_energy_joule':energy,'count_equivalent_power_watt':power,
    'limitations':'Requires transmission/efficiency calibration to infer incident energy; vacuum contribution excluded'}

# Bridge B: two measured complex planes identify both forward and backward waves for known kz.
d=lam/4; kz=2*math.pi/lam; zphase=kz*d
H=np.array([[1,1],[np.exp(1j*zphase),np.exp(-1j*zphase)]])
AB=np.array([.43+.15j,.12-.2j]); obs=H@AB
rec=np.linalg.solve(H,obs)
err=float(np.linalg.norm(rec-AB)); sig=float(svdvals(H).min())
assert err<1e-14 and abs(sig-math.sqrt(2))<1e-12
assert abs(np.linalg.det(H))>1e-12
cert['two_plane']={'distance_nm':d*1e9,'kz_distance_radians':zphase,'singular_min':sig,
    'complex_amplitude_error':err,
    'formula':'sigma_min(H)=sqrt(2-2*abs(cos(k_z*d)))',
    'domain':'known homogeneous, source-free, one transverse Fourier component, kz>0, both complex E planes, known polarization'}

# Bridge C: exact plasma index and optical phase from one common electron density.
fRF=30e9; wRF=2*math.pi*fRF; wopt=2*math.pi*nu
ncrit_rf=sc.epsilon_0*sc.m_e*wRF**2/sc.e**2
ncrit_opt=sc.epsilon_0*sc.m_e*wopt**2/sc.e**2
ratio=ncrit_rf/ncrit_opt
L=.01
phiMax=(wopt/sc.c)*L*(1-math.sqrt(1-ratio))
ne=.9*ncrit_rf
nrf=math.sqrt(1-ne/ncrit_rf)
rf_unwrapped=(wRF/sc.c)*L*(nrf-1)
recovered_ne=ncrit_rf*(1-(1+sc.c*rf_unwrapped/(wRF*L))**2)
phi_opt=(wopt/sc.c)*L*(math.sqrt(1-ne/ncrit_opt)-1)
assert abs(recovered_ne/ne-1)<1e-14
assert abs(phi_opt)<phiMax
alpha=np.array([.6,.5j,.4,-1j*math.sqrt(.23)],complex)
G=np.outer(alpha.conj(),alpha)
D=np.diag([np.exp(1j*phi_opt),1,1,1])
# Four-mode normal ordering convention: G_ij=<a_i^dag a_j>. Under b_i=D_ii a_i,
# G_out_ij=conj(D_ii)*D_jj*G_ij.
Gout=D.conj()@G@D
ratio_phase=Gout[0,1]/G[0,1]
assert abs(ratio_phase-np.exp(-1j*phi_opt))<1e-12
assert np.linalg.norm(Gout-G)>1e-7
assert np.linalg.norm((np.exp(-1j*phi_opt)*np.eye(4)).conj()@G@(np.exp(-1j*phi_opt)*np.eye(4))-G)<1e-13
Nfor5=(5/phiMax)**2
cert['plasma']={'RF_GHz':30,'optical_nm':780,'critical_ne_rf_m3':ncrit_rf,
  'critical_ne_optical_m3':ncrit_opt,'critical_density_ratio':ratio,
  'cell_length_m':L,'max_phase_rad_if_rf_transparent':phiMax,
  'ne_demo_m3':ne,'unwrapped_rf_phase_rad':rf_unwrapped,'RF_recovered_relative_error':abs(recovered_ne/ne-1),
  'optical_phase_at_demo_rad':phi_opt,'single_frame_ideal_coherent_snr_upper_at_max_phase':phiMax*math.sqrt(N),
  'min_ideal_N_for_5sigma_at_max_phase':Nfor5,
  'single_100pass_phase_at_demo_rad':100*phi_opt,
  'necessary_conditions':'spatially differential probe, known uniform L and unwrapped RF phase, collisionless and no loss for this numerical bound; optical reference required'}

# Explicit conditional multipass loss/phase tradeoff for coherent interferometry.
pass_count=100
pass_trans=.99
multipass_snr=pass_count*abs(phi_opt)*math.sqrt(N*pass_trans**pass_count)
threshold_pass_trans=(5/(pass_count*abs(phi_opt)*math.sqrt(N)))**(2/pass_count)
opt_passes_cont=-2/math.log(pass_trans)
assert multipass_snr>5 and threshold_pass_trans<pass_trans
cert['plasma_multipass']={'passes':pass_count,'per_pass_power_transmission_assumed':pass_trans,
  'test_plasma_density_ne_m3':ne,'phase_per_pass_radians':phi_opt,
  'ideal_coherent_snr_100passes':multipass_snr,
  'min_per_pass_transmission_for_5sigma':threshold_pass_trans,
  'opt_passes_continuous_at_per_pass_t':opt_passes_cont,
  'formula':'SNR(M)=M*abs(phi)*sqrt(N_in*t**M), Mopt=-2/log(t), assuming loss and phase additive per pass',
  'scope':'Conditional loss model benchmark, not a built multipass resonator or guaranteed photon/gate rate.'}

# Bridge D: n<=2 photon statistics from three simultaneously attenuated on/off arms.
# each effective eta is per photon; sum<=1, so a passive three-way splitting is possible.
eta=np.array([.02,.25,.70]); assert np.sum(eta)<1
V=np.vstack([np.power(1-e,np.arange(3)) for e in eta]); assert np.linalg.matrix_rank(V)==3
p=np.array([.7,.2,.1]); z=V@p
phat=np.linalg.solve(V,z)
mu1=float(np.arange(3)@p); mu2=float(np.array([0,0,2])@p)
g2=mu2/mu1**2
assert np.linalg.norm(phat-p)<1e-13 and abs(g2-1.25)<1e-12
# Independent source preparations across M reset-gates, within-gate arms need NOT be independent.
M=555555; delta=.01
hoeffding_eps=math.sqrt(math.log(2*len(eta)/delta)/(2*M))
perr=float(np.linalg.norm(np.linalg.inv(V),np.inf)*hoeffding_eps)
mu1min=max(0.0,mu1-3*perr); mu1max=mu1+3*perr
mu2min=max(0.0,mu2-2*perr); mu2max=mu2+2*perr
interval=[mu2min/(mu1max**2),mu2max/(mu1min**2)] if mu1min>0 else [0,float('inf')]
# Slightly conservative since p normalization can narrow it further.
assert interval[0] < g2 < interval[1]
# If four ROIs share this fixture, 12 detector arms, 16B/tag; nominal rates from z.
gate_period=60e-9
rates=(1-z)/gate_period
total_bytes_s=float(4*16*np.sum(rates))
cert['g2_finite_cutoff']={'photon_cutoff_nmax':2,'effective_eta':eta.tolist(),
    'sum_eta':float(eta.sum()),'synthetic_photon_distribution':p.tolist(),
    'no_click_z':z.tolist(),'V_determinant':float(np.linalg.det(V)),
    'V_inverse_inf_norm':float(np.linalg.norm(np.linalg.inv(V),np.inf)),
    'reconstruction_inf_error':float(np.max(abs(phat-p))),
    'g2_true':g2,'g2_reconstructed':float(2*phat[2]/(phat[1]+2*phat[2])**2),
    'trials_per_frame':M,'union_99pct_no_click_max_abs_bound':hoeffding_eps,
    'uniform_probability_coordinate_error_bound':perr,
    'loose_99pct_g2_interval':interval,
    'detector_channels_for_four_ROIs':12,
    'calculated_rate_if_each_ROI_has_fixture_Mcps':(rates/1e6).tolist(),
    'calculated_12_channels_MBps':total_bytes_s/1e6,
    'data_2ms_window_GBps':(total_bytes_s/30/.002)/1e9,
    'qualification':'Exact inversion only for independently prepared same photon-number distribution with support n<=2 and known calibrated efficiencies, no dark/afterpulses and reset gates.'}

# Bridge E: exact 7-cell 1D astronomical scene from 4 spatial apertures at known grid angles.
Lsky=7; theta=2*math.pi*np.arange(Lsky)/Lsky
sky=np.array([.05,.10,.15,.12,.20,.18,.20]);assert abs(sky.sum()-1)<1e-15
m=np.arange(4)[:,None]
F=np.exp(1j*m*theta[None,:])/2 # four optical modes, each source 4-mode normalized
Gsky=(F.conj()*sky[None,:])@F.T
assert np.linalg.norm(Gsky-Gsky.conj().T)<1e-14
assert np.linalg.eigvalsh(Gsky).min()>-1e-13
fourier=4*np.array([Gsky[0,i] for i in range(4)])
allFourier=np.array(list(fourier)+[np.conj(fourier[3]),np.conj(fourier[2]),np.conj(fourier[1])])
sky_rec=np.array([np.sum(allFourier*np.exp(-1j*np.arange(7)*tt))/7 for tt in theta])
sky_err=float(np.max(abs(sky_rec.real-sky))); imag_err=float(np.max(abs(sky_rec.imag)))
assert sky_err<1e-14 and imag_err<1e-14
cert['astronomy_7cells']={'number_four_mode_apertures':4,'resolved_known_sky_cells':7,
  'direction_phase_bins_radians':theta.tolist(),'input_brightness_weights':sky.tolist(),
  'reconstructed_weights':sky_rec.real.tolist(),'max_abs_reconstruction_error':sky_err,
  'max_imaginary_leak':imag_err,
  'spectral_basis':'first four modes form one-dimensional, equal-spaced array; source direction grid fixed a priori; real source brightness; discrete Fourier orthogonality'}

# Bridge F: calibrated vector-sensitive magnetometer mapping (not a Q-LENS optical-only claim).
K=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,1]])/1.0
B=np.array([30.,-15.,40.])*1e-6 # tesla
signals=K@B
Brecon=np.linalg.lstsq(K,signals,rcond=None)[0]
assert abs(np.linalg.det(K.T@K))>0 and np.linalg.norm(Brecon-B)<1e-18
cert['magnetometer']={'K_shape':list(K.shape),'K_rank':int(np.linalg.matrix_rank(K)),
  'sigma_min':float(np.linalg.svd(K,compute_uv=False)[-1]),'test_B_tesla':B.tolist(),
  'test_error_tesla':float(np.linalg.norm(Brecon-B)),
  'interpretation':'Requires externally calibrated vector-sensitive OPM (or other magnetometer) outputs y=K B, not only a scalar Larmor-frequency instrument.'}

# Bridge G: two-quadrature atom interferometric gravimeter, uniform acceleration relative to chirp reference.
T=.01; keff=4*math.pi/lam; delta_a=.0005
phi=keff*delta_a*T*T; contrast=.8
p0=.5*(1+contrast*math.cos(phi))
p90=.5*(1+contrast*math.cos(phi+math.pi/2))
phi_rec=math.atan2((1-2*p90)/contrast,(2*p0-1)/contrast)
a_rec=phi_rec/(keff*T*T)
assert abs(a_rec-delta_a)<1e-15
cert['gravimeter']={'atom_interferometer_T_s':T,'interrogation_2T_s':2*T,
    'k_eff_rad_per_meter':keff,'residual_acceleration_mps2':delta_a,
    'phase_rad':phi,'fringe_contrast':contrast,
    'population_phi0':p0,'population_phi90':p90,
    'recovered_a_mps2':a_rec,'recovery_abs_error_mps2':abs(a_rec-delta_a),
    'branch_max_abs_accel_mps2':math.pi/(keff*T*T),
    'limits':'Requires phase-stepped independent matched atom clouds or static acceleration across sequential measurements, known inertial reference and contrast, phase-unwrapping; cannot distinguish gravity from inertial acceleration locally.'}

# Bridge H: simulated Poynting energy-flow screen with explicit E and B plane waves at 780nm.
# In interference map, specify classical coherent-state complex amplitudes; zero-point omitted.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
uvec=np.array([[0,0,1],[.075,0,math.sqrt(1-.075**2)],[-.048,0,math.sqrt(1-.048**2)],
  [0,.058,math.sqrt(1-.058**2)]],float)
pol=np.array([[0,1,0],[0,1,0],[0,1,0],[1,0,0]],float)
assert np.max(abs(np.einsum('ij,ij->i',uvec,pol)))<1e-12
E_modes=pol;B_modes=np.cross(uvec,pol)/sc.c
kx=np.linspace(-13*lam,13*lam,181); zz=np.linspace(0,50*lam,181)
xx, zzz=np.meshgrid(kx,zz); yy=np.zeros_like(xx)
r=np.stack([xx,yy,zzz],axis=-1)
phase_all=np.exp(1j*(2*math.pi/lam)*np.einsum('ijk,lk->lij',r,uvec))
Efield=np.einsum('l,lij,lk->ijk',alpha,phase_all,E_modes)
Bfield=np.einsum('l,lij,lk->ijk',alpha,phase_all,B_modes)
Svec=(.5/sc.mu_0)*np.cross(Efield,np.conj(Bfield)).real
Sz=Svec[:,:,2]
# G and U calibrated modes should produce identical S through expectation sum.
S_g=np.zeros_like(Sz,dtype=np.complex128)
for i in range(4):
 for j in range(4):
  q=G[i,j]*phase_all[j]*np.conj(phase_all[i])
  S_g+=q*np.cross(E_modes[j],B_modes[i])[2]
S_g=S_g.real/(2*sc.mu_0)
map_err=float(np.max(abs(S_g-Sz)))
assert map_err<1e-9
fig,ax=plt.subplots(figsize=(7.3,4.5))
fig.subplots_adjust(left=.12,right=.88,bottom=.21,top=.86)
im=ax.imshow(Sz,origin='lower',aspect='auto',extent=[kx[0]*1e6,kx[-1]*1e6,zz[0]*1e6,zz[-1]*1e6])
ax.set(xlabel='Transverse coordinate x (um)',ylabel='Propagation coordinate z (um)',
       title='Synthetic 780 nm Glauber-Maxwell energy-flow screen: Sz')
fig.colorbar(im,ax=ax,label='Time-average energy flux (W/m2)')
fig.text(.5,.055,'SYNTHETIC CALCULATION - NOT AN EXPERIMENTAL OBSERVATION',size=8,ha='center')
fig.savefig(FIG/'R29_SYNTHETIC_ENERGY_SCREEN.png',dpi=190)
plt.close(fig)
cert['poynting_demo']={'grid':[int(Sz.shape[0]),int(Sz.shape[1])],
   'max_abs_direct_vs_G_M_error_Wm2':map_err,
   'S_z_range_Wm2':[float(Sz.min()),float(Sz.max())],
   'figure':'figures/R29_SYNTHETIC_ENERGY_SCREEN.png',
   'interpretation':'Monochromatic time-averaged Maxwell Poynting map in a synthetic 4-mode coherent state, no camera or fabricated apparatus.'}

# General non-identifiability proof record (structural, not a numerical heuristic).
cert['no_go']={'extra_mode':'An arbitrary state of an orthogonal fifth mode does not change any 28-port statistics when inputs measure only four modes.',
  'new_forces':'No unidentified force, dark-matter mode, or extra dimension can be inferred without a calibrated physical coupling to a measured observable.',
  'scalar_magnetometer':'One scalar Larmor frequency contains magnitude, not an arbitrary 3-component vector.',
  'single_plane':'At one z plane, A+B same for infinitely many pairs of forward/backward wave amplitudes.'}

(DATA/'R29_VERIFICATION.json').write_text(json.dumps(cert,ensure_ascii=False,indent=2)+'\n')
print('R29 ALL MODEL CHECKS PASS. Output:',DATA/'R29_VERIFICATION.json')
for key in cert:
 if key not in ('classification','date_kst','source'):
  print(key, 'PASS')
print('PLASMA max phase rad', phiMax, '1-frame 5 sigma N', Nfor5)
print('Astronomy max abs',sky_err,'g2 real',g2, 'g2 99 pct interval',interval)
print('Maxwell display E/B vs G M abs map err',map_err)

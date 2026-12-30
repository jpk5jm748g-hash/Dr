#!/usr/bin/env python3
"""R47: actual R28 28-port four-tool ideal-port calibration fixture, and R46 Gaussian lift.
Reads archived numerical artifacts. No hardware measurement or continuous Maxwell residual is asserted.
"""
from pathlib import Path
import csv, json, math
import numpy as np
from scipy.stats import chi2
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

HERE=Path(__file__).resolve().parent
SRC=(HERE/'source'/'QLENS_R46_20261101') if (HERE/'source'/'QLENS_R46_20261101').is_dir() else HERE.parent
rows=list(csv.DictReader(open(SRC/'R28_PRESERVED/data/R28_28_PORT_TRANSFER.csv')))
C=np.array([[complex(float(r[f'a{j}_re']),float(r[f'a{j}_im'])) for j in range(1,5)] for r in rows],complex)
assert C.shape==(28,4)
assert np.linalg.norm(C.conj().T@C-np.eye(4),2)<5e-15
basis=[]
for i in range(4):
 b=np.zeros((4,4),complex);b[i,i]=1;basis.append(b)
for i in range(4):
 for j in range(i+1,4):
  b=np.zeros((4,4),complex);b[i,j]=b[j,i]=1/np.sqrt(2);basis.append(b)
for i in range(4):
 for j in range(i+1,4):
  b=np.zeros((4,4),complex);b[i,j]=1j/np.sqrt(2);b[j,i]=-1j/np.sqrt(2);basis.append(b)
A=np.array([[np.vdot(c,B@c).real for B in basis] for c in C])
assert A.shape==(28,16)
s=np.linalg.svd(A,compute_uv=False)
assert abs(s[-1]-1/7)<1e-13

def coords(G):
 return np.array([np.trace(B@G).real for B in basis])
def mat(x):
 return sum(xi*B for xi,B in zip(x,basis))

def jr_ideal():
 # Explicit synthetic Jones transfer of a half-twist, not a measured Mobius loop.
 J=np.zeros((4,4),complex)
 for j in (0,2):
  J[j,j+1]=1;J[j+1,j]=1
 return J

def ring_ideal():
 # Explicit synthetic lossless reference-ring intermodal rotation, not the unknown physical transfer.
 p=0.13;ang=0.23;c=np.cos(ang);s=np.sin(ang)
 S=np.zeros((4,4),complex)
 S[0,0]=c;S[0,2]=s;S[2,0]=-s;S[2,2]=c
 S[1,1]=c;S[1,3]=s;S[3,1]=-s;S[3,3]=c
 return np.exp(1j*p)*S
J=jr_ideal();S=ring_ideal()
theta=np.array([.2,-.17,.31])
D=np.diag(np.exp(1j*np.r_[theta,0]))
W=S@J@D
assert np.linalg.norm(W.conj().T@W-np.eye(4),2)<2e-15
# Note: archived G=E[a^dag_i a_j] uses G=(aa^dag)^T, hence G_out=conj(W) G_in W^T.
R=np.column_stack([coords(W.conj()@B@W.T) for B in basis])
assert np.linalg.norm(R.T@R-np.eye(16),2)<1e-12
sw=np.linalg.svd(A@R,compute_uv=False)
assert abs(sw[-1]-1/7)<1e-12

# Gaussian (spatial/coherent-mode) illumination fixture, 3 independent T3 phases,
# Mobius Jones and solid torus calibration, actual R28 28-port analyzer.
j=np.arange(4);sigma_modes=1.10
amp=np.exp(-(j-1.5)**2/(2*sigma_modes**2))*np.exp(1j*(j*.27))
amp/=np.linalg.norm(amp)
G_in=np.outer(amp.conj(),amp)
assert np.linalg.norm(G_in-G_in.conj().T)<1e-14
G_out=W.conj()@G_in@W.T
q=A@coords(G_out)
assert np.min(q)>-1e-12 and abs(q.sum()-1)<1e-12
N=1_200_000
rng=np.random.default_rng(20261101)
counts=rng.poisson(N*q)
G_out_hat=mat(np.linalg.lstsq(A,counts/N,rcond=None)[0])
# Phase pilots independent Gaussian, design target std=0.5 mrad; NOT sensor data.
sigma_phi=.0005
noise_phi=rng.normal(0,sigma_phi,size=3)
theta_hat=theta+noise_phi
D_hat=np.diag(np.exp(1j*np.r_[theta_hat,0]))
W_hat=S@J@D_hat
G_in_hat=W_hat.T@G_out_hat@W_hat.conj()
actual_error=np.linalg.norm(G_in_hat-G_in,'fro')

# 99% combined failure via 0.5% pilot + 0.5% Poisson union.
alpha_ph=.005;alpha_sh=.005
x=math.log(2*28/alpha_sh)
mu_max=N/7 # all output rows have c^dag c = 1/7, trace G=1
q_radius=(math.sqrt(2*mu_max*x)+2*x/3)/N
shot_radius=(1/s[-1])*math.sqrt(28)*q_radius
phase_radius=sigma_phi*math.sqrt(chi2.ppf(1-alpha_ph,df=3))
combined_bound=shot_radius+2*np.linalg.norm(G_in,'fro')*phase_radius
assert actual_error<combined_bound

# Exact ambiguity without measuring loop transfer:
# (C_in,W) and (V C_in V^dagger,W V^dagger) produce exactly same final output.
V=np.diag(np.exp(1j*np.array([.3,-.15,.27,0.])))
Cin=G_in.T
Cin_prime=V@Cin@V.conj().T
W_prime=W@V.conj().T
ambig=np.linalg.norm(W@Cin@W.conj().T - W_prime@Cin_prime@W_prime.conj().T,'fro')
separation=np.linalg.norm(Cin-Cin_prime,'fro')
assert ambig<2e-14 and separation>0.1

# Gaussian analytic interpolation of actual R46 1376 complex 3-vector scattered-field coefficients.
z=np.load(SRC/'R46_EXTENSION/R46_COARSE_PHYSICAL_LIFT_INPUT.npz')
centers=z['cell_centers_m'];w=z['scattered_E_coefficient'];h=float(z['h_m'])
tree=cKDTree(centers)
sqdist=cdist(centers,centers,metric='sqeuclidean')
weights=np.exp(-sqdist/(2*h*h))
weights/=weights.sum(axis=1,keepdims=True)
ws=weights@w
# The earlier 3h-truncated-neighborhood diagnostic is retained for comparison.
trunc=np.where(sqdist<=(3*h)**2,np.exp(-sqdist/(2*h*h)),0.)
trunc/=trunc.sum(axis=1,keepdims=True)
w_trunc=trunc@w
# W_sigma(r) is a smooth (analytic) gaussian cardinal interpolant. Multiply by physical chi(r)
# to support the polarization exactly in the real cylinder. Values do not constitute VIE residual.
rel_change=np.linalg.norm(ws-w)/np.linalg.norm(w)
jump=[];jump_s=[]
for idx,p in enumerate(centers):
 for axis in range(3):
  target=p.copy();target[axis]+=h
  dis,nn=tree.query(target)
  if dis<1e-9:
   jump.append(float(np.linalg.norm(w[idx]-w[nn])))
   jump_s.append(float(np.linalg.norm(ws[idx]-ws[nn])))
jump=np.array(jump);jump_s=np.array(jump_s)
rel_trunc=np.linalg.norm(w_trunc-w)/np.linalg.norm(w)
trunc_jump=[]
for idx,p in enumerate(centers):
 for axis in range(3):
  target=p.copy();target[axis]+=h
  dis,nn=tree.query(target)
  if dis<1e-9: trunc_jump.append(float(np.linalg.norm(w_trunc[idx]-w_trunc[nn])))
trunc_jump=np.array(trunc_jump)

out={
 'source':'Actual R46 archive R28 28-port CSV, original R27 four-tool definitions, R46 1376-cell NPZ',
 'models_only':True,
 'four_tools':{
  'Gaussian':{'coherent_amplitude_envelope_sigma_modes':sigma_modes,'pilot_noise_standard_deviation_rad':sigma_phi,'physical_analytic_gaussian_interpolant_sigma_m':h},
  'T3':{'pilot_phases_rad':theta.tolist(),'independent_pilot_Jacobian_rank':3,'simulated_phase_errors_rad':noise_phi.tolist()},
  'Moebius':{'Jones': 'ideal polarization swap in each two-mode subspace; reference loop transfer NOT measured','unitarity_error':float(np.linalg.norm(J.conj().T@J-np.eye(4),2))},
  'Solid_torus':{'ring':'ideal lossless two-spatial-mode rotation angle=0.23rad with common phase 0.13rad, NOT measured','unitarity_error':float(np.linalg.norm(S.conj().T@S-np.eye(4),2))}
 },
 'analyzer':{'rank':int(np.linalg.matrix_rank(A)),'min_singular':float(s[-1]),'combined_rank':int(np.linalg.matrix_rank(A@R)),'combined_min_singular':float(sw[-1]),'hermitian_action_orthogonality_error':float(np.linalg.norm(R.T@R-np.eye(16),2)),'G_transpose_convention':'G is E[a_i^dag a_j], equal to transpose of aa^dag'},
 'simulated_noisy_reconstruction':{'input_photons':N,'actual_Frobenius_error':float(actual_error),'99pct_family_worstcase_error_upper':float(combined_bound),'shot_component_upper':float(shot_radius),'phase_component_upper':float(2*phase_radius),'shot_alpha':alpha_sh,'pilot_alpha':alpha_ph},
 'unmeasured_transfer_gauge':{'same_output_difference_Frobenius':float(ambig),'distinct_input_difference_Frobenius':float(separation)},
 'Gaussian_R46_candidate':{'cells':len(centers),'grid_h_m':h,'interpolated_cell_relative_change':float(rel_change),'adjacent_pairs':len(jump),'jump_rms_before':float(np.sqrt(np.mean(jump**2))),'jump_rms_gaussian_centers_after':float(np.sqrt(np.mean(jump_s**2))),'comparison_3h_truncation':{'relative_change':float(rel_trunc),'jump_rms':float(np.sqrt(np.mean(trunc_jump**2)))},'continuous_VIE_residual_certified':False,'caveat':'Gaussian smoother changes candidate; exact continuous Maxwell VIE residual must be evaluated using full outgoing operator and certified near-singular quadrature.'},
 'status':{'4tool_design_was_already_in_R27':True,'4tool_conditional_optical_transfer_math_closed':True,'physical_S_and_J_sci_transfer_calibrated':False,'continuous_29mode_Maxwell_residual_1e_minus_5_verified':False}
}
(HERE/'R47_FOUR_TOOL_NUMERICAL.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
for x in ('analyzer','simulated_noisy_reconstruction','unmeasured_transfer_gauge','Gaussian_R46_candidate'):
 print(x,out[x])

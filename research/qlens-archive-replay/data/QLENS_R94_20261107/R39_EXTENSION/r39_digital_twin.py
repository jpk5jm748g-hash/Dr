#!/usr/bin/env python3
"""Digital (synthetic) 30fps Q-LENS pipeline: replay real R28 transfer matrix,
Poisson photons, correct normal-ordered G->C transpose, multirate time tags.
No measured Q-LENS data, no hardware WCET evidence. Deterministic seed.
"""
from pathlib import Path
import json,csv,time,zipfile,math
import numpy as np
from numpy.linalg import svd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent
zip_path=Path('/mnt/data/QLENS_R38_20261101_SLIM_CUMULATIVE.zip')
with zipfile.ZipFile(zip_path) as z:
 names=[s for s in z.namelist() if s.endswith('/R28_PRESERVED/data/R28_28_PORT_TRANSFER.csv')]
 assert len(names)==1
 from io import StringIO
 rows=list(csv.DictReader(StringIO(z.read(names[0]).decode())))
C=np.array([[float(row[f'a{i}_re'])+1j*float(row[f'a{i}_im']) for i in range(1,5)] for row in rows])
assert C.shape==(28,4)
assert np.linalg.norm(C.conj().T@C-np.eye(4),2)<1e-14
basis=[]
for i in range(4):
 B=np.zeros((4,4),complex);B[i,i]=1;basis.append(B)
for i in range(4):
 for j in range(i+1,4):
  B=np.zeros((4,4),complex);B[i,j]=B[j,i]=1/math.sqrt(2);basis.append(B)
for i in range(4):
 for j in range(i+1,4):
  B=np.zeros((4,4),complex);B[i,j]=1j/math.sqrt(2);B[j,i]=-1j/math.sqrt(2);basis.append(B)
assert len(basis)==16
A=np.array([[np.vdot(row,B@row).real for B in basis] for row in C]); s=svd(A,compute_uv=False)
assert np.linalg.matrix_rank(A)==16 and abs(s[-1]-1/7)<1e-14
pinv=np.linalg.pinv(A)
alpha=np.array([.6,.5j,.4,-1j*math.sqrt(.23)],complex)
Gtrue=np.outer(alpha.conj(),alpha)
q=np.array([np.vdot(row,Gtrue@row).real for row in C])
assert abs(q.sum()-1)<1e-14
rng=np.random.default_rng(20261101)
N=1200000
frames=300
records=[]
start=time.perf_counter()
for n in range(frames):
 t=n/30
 counts=rng.poisson(N*q)
 y=counts/N
 x=pinv@y
 Ghat=sum(x[i]*basis[i] for i in range(16))
 err=float(np.linalg.norm(Ghat-Gtrue))
 Coh=Ghat.T
 # check the transposed interface reconstructs the correct mean coherent field if no noise
 if n==0:
  assert np.linalg.norm(Coh-Gtrue.T)<.1
 grav_index=math.floor(t*.7+1e-12)
 grav_timestamp=grav_index/.7
 mag_index=math.floor(t*10+1e-12)
 mag_timestamp=mag_index/10
 grav_age=t-grav_timestamp
 mag_age=t-mag_timestamp
 assert grav_age>=-1e-10 and mag_age>=-1e-10
 records.append({'frame':n,'display_time_s':round(t,9),
 'optical_frame_new':1, 'optical_coherence_frobenius_error':err,
 'gravity_meas_index':grav_index,'gravity_meas_time_s':round(grav_timestamp,9),
 'gravity_age_s':round(grav_age,9),'gravity_fresh':int(n==0 or grav_index!=records[-1]['gravity_meas_index']),
 'mag_meas_index':mag_index,'mag_age_s':round(mag_age,9),
 'mag_fresh':int(n==0 or mag_index!=records[-1]['mag_meas_index'])})
elapsed=time.perf_counter()-start
assert sum(r['gravity_fresh'] for r in records)==7
assert sum(r['mag_fresh'] for r in records)==100
assert len(records)==300
with (R/'R39_30FPS_SYNTHETIC_FRAME_LOG.csv').open('w',newline='') as f:
 writer=csv.DictWriter(f,fieldnames=records[0].keys());writer.writeheader();writer.writerows(records)
# Exact two-mode phase/covariance counterexample: G from R28 needs transpose before R38 Poynting.
Z=376.730313668
coh_alpha=np.array([1,1j])/math.sqrt(2)
G=np.outer(coh_alpha.conj(),coh_alpha); Cn=G.T
E=np.array([[1,1j],[0,0],[0,0]],complex)
H=np.array([[0,0],[1/Z,1j/Z],[0,0]],complex)
def poynting(Cov):
 return .5*np.real(sum(Cov[i,j]*np.cross(E[:,i],np.conj(H[:,j])) for i in range(2) for j in range(2)))
correct=poynting(Cn); wrong=poynting(G);direct=.5*np.real(np.cross(E@coh_alpha,np.conj(H@coh_alpha)))
assert np.linalg.norm(correct)<1e-14 and np.linalg.norm(direct)<1e-14 and wrong[2]>.0026
# plot
R39=json.loads((R/'R39_CERTIFICATE.json').read_text())
import pandas as pd
cut=pd.read_csv(R/'R39_MODAL_CUTOFF.csv')
fig,axes=plt.subplots(2,1,figsize=(9,8),layout='constrained')
axes[0].semilogy(cut.M,cut.nearfield_error_V_per_m_for_E0_1,label='Omitted harmonics only')
axes[0].semilogy(cut.M,704.533428855*(cut.incident_tail.astype(float)+1e-5),label='Including retained residual 1e-5 V/m')
axes[0].axhline(.01,linestyle='--',label='Near-field error budget 0.01 V/m')
axes[0].axvline(14,linestyle=':',alpha=.8)
axes[0].axvline(15,linestyle=':',alpha=.8)
axes[0].set(xlabel='Maximum retained |m|',ylabel='Bound on E error (V/m)',title='R39 rigorous angular-cutoff Pareto frontier (30GHz, d>=1cm)')
axes[0].legend(fontsize=8);axes[0].grid(True,alpha=.3)
axes[1].plot([r['display_time_s'] for r in records],[r['gravity_age_s'] for r in records],label='Gravity sample age, example sensor 0.7 Hz')
axes[1].plot([r['display_time_s'] for r in records],[r['mag_age_s'] for r in records],label='Magnetic sample age, example 10 Hz')
axes[1].set(xlabel='Virtual display time (s)',ylabel='Last sensor measurement age (s)',title='30fps SYNTHETIC display does not create new gravimeter samples')
axes[1].legend(fontsize=8);axes[1].grid(True,alpha=.3)
fig.savefig(R/'R39_VERIFICATION_FIGURE.png',dpi=170)
plt.close(fig)
cert={'metadata':{'synthetic':True,'hardware_tested':False,'seed':20261101,'simulated_frames':frames},
 'analyzer':{'isometry_norm':float(np.linalg.norm(C.conj().T@C-np.eye(4),2)),'measurement_rank':int(np.linalg.matrix_rank(A)),
    'singular_min':float(s[-1]),'max_coherence_error':float(max(r['optical_coherence_frobenius_error'] for r in records)),
    'mean_coherence_error':float(np.mean([r['optical_coherence_frobenius_error'] for r in records]))},
 'timing':{'virtual_rate_fps':30,'virtual_display_duration_s':10,'actual_script_elapsed_s_not_device_WCET':elapsed,
  'gravity_example_rate_hz':.7, 'gravity_new_meas_count':7,'gravity_reused_frame_count':293,
  'max_gravity_sample_age_s':max(r['gravity_age_s'] for r in records),
  'mag_example_rate_hz':10,'mag_new_meas_count':100,'mag_reused_frame_count':200},
 'matrix_handoff_counterexample':{'correct_normal_covariance_Poynting_z_W_per_m2':float(correct[2]),
     'wrong_G_direct_Poynting_z_W_per_m2':float(wrong[2]),
     'requires':'Cij=<a_j^dagger a_i> = (G_ij=<a_i^dagger a_j>)^T'},
 'scope':'28 real analyzer rows from R28, seeded synthetic frames; code execution is not Q-LENS hardware measurement or gravity freshness certification'}
(R/'R39_DIGITAL_TWIN_CERTIFICATE.json').write_text(json.dumps(cert,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(cert,indent=2))

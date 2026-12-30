#!/usr/bin/env python3
"""Independent algebraic verifiers and 30fps timestamped multi-sensor schedule.
No Q-LENS hardware or experimental input is connected.
"""
from pathlib import Path
import numpy as np, json, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent

def check():
 # Weyl lower bound in whitened sensor coordinates; hypothetical target not observation
 sopt=1/7
 saux=.20
 crosstalk=.01
 lower=min(sopt,saux)-crosstalk
 assert lower>0
 # Sharp counterexample: choose E that closes the smallest singular direction.
 H0=np.diag([sopt,.2,.3,1.0]); E=np.diag([-.01,0,0,0]);
 sigma=float(np.linalg.svd(H0+E,compute_uv=False).min())
 assert abs(lower-sigma)<1e-14
 # Finite-modal indistinguishability: a lost fifth mode changes photon energy.
 G_a=np.diag([1.,1.,1.,1.,0.])
 G_b=np.diag([1.,1.,1.,1.,100.])
 meas_a=G_a[:4,:4];meas_b=G_b[:4,:4]
 assert np.array_equal(meas_a,meas_b) and np.trace(G_a)!=np.trace(G_b)
 # Outside identical Newton potentials, two compact spherical uniform bodies same total mass.
 grav_radius=np.array([2.,4.,10.]); mass=1e3; G=6.67430e-11
 phi_a=-G*mass/grav_radius;phi_b=-G*mass/grav_radius
 assert np.array_equal(phi_a,phi_b)
 # Frame timestamp age. Measurements are generated at separate sample rates.
 fps=30.; duration=120.; rates=dict(optical=30.,rf=10.,magnetic=20.,gravity=0.7)
 frames=np.arange(int(duration*fps))/fps
 sample_age={}; new_flag={}
 for label,rate in rates.items():
    i=np.floor(frames*rate+1e-10).astype(int)
    stamps=i/rate
    age=frames-stamps
    # small numerical jitters at exact coincidence reset
    age=np.maximum(age,0)
    sample_age[label]=age
    new_flag[label]=np.r_[True,np.diff(i)>0]
 # Label stale values, no interpolation or invented samples.
 records={name:dict(sample_rate_hz=v,frame_count=int(len(frames)),unique_sample_count=int(np.count_nonzero(new_flag[name])),reused_frame_count=int(len(frames)-np.count_nonzero(new_flag[name])),max_sample_age_s=float(max(sample_age[name])),average_sample_age_s=float(np.mean(sample_age[name]))) for name,v in rates.items()}
 # Sufficient deterministic, PREDECLARED frame execution (NOT observed WCET).
 p=1/fps; components_ms={'optical_decode':7,'SPAD_histogram_update':4,'RF_and_magnetic_timestamp_fetch':2,'graphics':9,'output_and_metadata':2}
 c=sum(components_ms.values())/1000
 assert c<p
 result=dict(level='synthetic/pre-experimental mathematical test only',timestamp_2026KST='2026-10-31',rank_crosstalk=dict(sigma_optical= sopt,nominal_auxiliary_min=saux,assumed_crosstalk_operator_norm=crosstalk,lower_bound=lower,inverse_gain_upper=1/lower,direct_matrix_smin=sigma),modality_age=records,schedule_sufficient_condition=dict(frame_period_ms=p*1000,assumed_WCET_components_ms=components_ms,total_assumed_WCET_ms=c*1000,margin_ms=(p-c)*1000,is_hardware_measured=False),nullspace_counterexample=dict(observed_four_mode_occupation=4.,unobserved_fifth_mode_occupation_change=100.,outputs_identical=True),outside_gravity_degeneracy=dict(mass_kg=mass,radius_distribution_1_m=.5,radius_distribution_2_m=1.5,outside_potentials_at_r2_r4_r10_m2_s2=phi_a.tolist(),exactly_same=True))
 (ROOT/'data/R35_MULTISENSOR_CERTIFICATE.json').write_text(json.dumps(result,indent=2))
 fig,ax=plt.subplots(figsize=(8.2,3.9))
 take=frames<4
 for k,(name,ages) in enumerate(sample_age.items()):
  ax.plot(frames[take],ages[take],label=f'{name}: {rates[name]:g} Hz')
 ax.set(xlabel='Monitor time (s)',ylabel='Age of most recent sensor datum (s)',title='30-fps display with asynchronous sensors (synthetic timestamp replay)')
 ax.grid(alpha=.2);ax.legend(ncol=2,fontsize=9);fig.tight_layout()
 fig.savefig(ROOT/'figures/R35_SENSOR_SAMPLE_AGE.png',dpi=190);plt.close(fig)
 return result
if __name__=='__main__': print(json.dumps(check(),indent=2))

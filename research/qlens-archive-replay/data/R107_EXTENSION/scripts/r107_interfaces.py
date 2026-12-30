"""Reproducible design-only sensor data and a hypothetical scalar-portal ODE.
All generated observations are synthetic. No external or experimental data."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import block_diag
from scipy.integrate import solve_ivp
from fractions import Fraction as F
from pathlib import Path
import json,time,itertools
OUT=Path(__file__).resolve().parents[1]/'results';rng=np.random.default_rng(107)
# Calibrated normalized ideal model: 20-port optical, 3 RF, 7 sky, 3 magnetic, 3 grav.
with np.load(OUT/'R107_20PORT_IDEAL_SYNTHETIC.npz') as f:A=f['integer_analyzer']/40
D=block_diag(A,np.eye(3),np.eye(7),np.eye(3),np.eye(3));u=rng.standard_normal(D.shape[0]);v=rng.standard_normal(D.shape[1]);u/=np.linalg.norm(u);v/=np.linalg.norm(v);J=D+.01*np.outer(u,v)
smin=float(np.linalg.svd(J,compute_uv=False)[-1]);assert smin>=.19-1e-14
truth=rng.standard_normal(32);noise=rng.standard_normal(36);noise*=.001/np.linalg.norm(noise);y=J@truth+noise;hat=np.linalg.lstsq(J,y,rcond=None)[0];assert np.linalg.norm(hat-truth)<=.001/.19+1e-13
np.savez_compressed(OUT/'R107_SYNTHETIC_SENSOR_FUSION.npz',D=D,J=J,truth=truth,observations=y,estimate=hat,noise=noise)
# 8-SPAD R28 nominal-rate fixture; signed positive-lag bins 60 ns, 64 bins, distinct channels i<j.
# Fixed synthetic number of events per detector, not real Poisson counts or a hard rate spec.
rate=F('612372.741882242');n=int(rate/30);window=33_333_333;delta=60;nbin=64;ev=np.sort(rng.integers(0,window,(8,n),dtype=np.int64),axis=1);pairs=list(itertools.combinations(range(8),2))
def hist(e):
 H=np.zeros((len(pairs),nbin),np.int64)
 for j,(i,l) in enumerate(pairs):
  x,z=e[i],e[l];a=np.searchsorted(z,x,side='left');b=np.searchsorted(z,x+nbin*delta,side='left');cnt=b-a
  for shift in range(int(cnt.max(initial=0))):
   ix=cnt>shift;bins=(z[a[ix]+shift]-x[ix])//delta;H[j]+=np.bincount(bins,minlength=nbin)
 return H
# Independent exhaustive pair enumeration on a 256-event contiguous-window fixture.
small=np.sort(rng.integers(0,10_000,(8,256),dtype=np.int64),axis=1);HH=hist(small)
for j,(i,l) in enumerate(pairs):
 dif=small[l][None,:]-small[i][:,None];v=dif[(dif>=0)&(dif<nbin*delta)]//delta;assert np.array_equal(HH[j],np.bincount(v,minlength=nbin))
T=[]
for _ in range(5):
 t=time.perf_counter();H=hist(ev);T.append(time.perf_counter()-t)
assert H.max()<=n*n<2**64
np.savez_compressed(OUT/'R107_SYNTHETIC_8SPAD_EVENTS.npz',event_ns=ev,lag_bins=H,pairs=np.array(pairs),bin_width_ns=delta,bruteforce_fixture=small,bruteforce_hist=HH)
# Photon-number resolving thinning (not inferred from threshold clicks).
# Purely synthetic thermal counts, known eta=1/2, n geometric mean=2.
N=100000;nin=rng.geometric(1/3,N)-1;det=rng.binomial(nin,.5);mu=det.mean();fac=(det*(det-1)).mean();np.savez_compressed(OUT/'R107_SYNTHETIC_PNR.npz',incident_number=nin,detected_number=det,eta=.5)
# Exact dimensionless first-order sidebands for prescribed f(t)=exp(epsilon cos(Omega t)).
w=F(1);O=F(1,5);am=-w/(2*(2*w-O));ap=-w/(2*(2*w+O));assert (w*w-(w-O)**2)*am==-w*O/2;assert (w*w-(w+O)**2)*ap==w*O/2
x=np.linspace(0,30*np.pi,4097);a0=complex(am);a1=complex(ap);om=float(O)
portal=[];curves=[]
for eps in (.002,.001,.0005):
 approx=np.exp(-1j*x)+eps*(a0*np.exp(-1j*(1-om)*x)+a1*np.exp(-1j*(1+om)*x))
 initial=[1+eps*(a0+a1),-1j*(1+eps*((1-om)*a0+(1+om)*a1))]
 def rhs(t,z):return np.array([z[1],-z[0]+eps*om*np.sin(om*t)*z[1]])
 sol=solve_ivp(rhs,(x[0],x[-1]),initial,t_eval=x,method='DOP853',rtol=1e-12,atol=1e-13);assert sol.success
 err=float(np.max(abs(sol.y[0]-approx)));portal.append({'epsilon':eps,'max_first_order_error':err});curves.append([sol.y[0],approx]);
np.savez_compressed(OUT/'R107_HYPOTHETICAL_PORTAL_ODE.npz',dimensionless_time=x,fields=np.array(curves),epsilon=np.array([.002,.001,.0005]))
# exact resource budgets, not a real heat load / device WCET.
Tf=F(1,30);gate=F(60,10**9)*555555;assert gate<Tf;payload=(28*64+8)*8;raw=8*rate*16
thermo={'hot_K':300,'cold_K':4,'min_work_per_cold_heat':str(F(300,4)-1)}
d={'scope':'All measurements here are synthetic or stipulated design benchmarks. No physical calibration or external solver run.','fusion_shape':list(J.shape),'fusion_min_sigma':smin,'fusion_exact_bound':'19/100','fusion_error':float(np.linalg.norm(hat-truth)),'8SPAD_nominal_rate_per_detector_s':str(rate),'synthetic_events_per_detector':n,'total_events':8*n,'raw_bytes_per_s':float(raw),'raw_mean_bytes_per_frame':float(raw*Tf),'payload_bytes_per_frame':payload,'payload_bytes_per_s':30*payload,'hist_exact_bruteforce':True,'hist_local_runtime_s':T,'runtime_is_not_WCET':True,'g2_gate_duration_s':str(gate),'frame_period_s':str(Tf),'PNR_synthetic_g2':float(fac/mu**2),'PNR_thermal_truth_g2':2,'portal_sideband_minus':str(am),'portal_sideband_plus':str(ap),'portal_ODE':portal,'thermal_illustrative_carnot':thermo}
(OUT/'R107_INTERFACE_DIAGNOSTICS.json').write_text(json.dumps(d,indent=2)+'\n');print(json.dumps(d,indent=2))

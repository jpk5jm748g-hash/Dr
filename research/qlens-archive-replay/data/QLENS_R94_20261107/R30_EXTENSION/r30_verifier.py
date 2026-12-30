#!/usr/bin/env python3
"""Q-LENS R30 reproducible exact/synthetic verifier (no experimental data).

Only standard Maxwell, quantum optics, linear algebra and basic concentration bounds.
No physics beyond calibration/finite-dimensional or explicitly stated model is inferred.
"""
import json, math, csv
from pathlib import Path
import numpy as np
import sympy as sp
from scipy import constants as pc
from scipy.linalg import svdvals
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent
D=R/'data'; D.mkdir(parents=True,exist_ok=True)
F=R/'figures'; F.mkdir(parents=True,exist_ok=True)
def f(v): return float(v)
S={'status':'PASS', 'evidence':'Exact algebra and synthetic numerical calculations only; no Q-LENS hardware tests','date_kst':'2026-10-31', 'checks':{}}

# A. Four-mode analyzer from original Q-LENS R28.
C=np.zeros((28,4),dtype=complex)
for i in range(4): C[i,i]=1/np.sqrt(7)
k=4
for i in range(4):
 for j in range(i+1,4):
  for phi in [0,np.pi/2,np.pi,3*np.pi/2]:
   C[k,i]=1/np.sqrt(14); C[k,j]=np.exp(1j*phi)/np.sqrt(14); k+=1
assert k==28
assert np.linalg.norm(C.conj().T@C-np.eye(4))<1e-14
basis=[]
for i in range(4):
 B=np.zeros((4,4),complex); B[i,i]=1; basis.append(B)
for i in range(4):
 for j in range(i+1,4):
  B=np.zeros((4,4),complex); B[i,j]=B[j,i]=1/np.sqrt(2); basis.append(B)
  B=np.zeros((4,4),complex); B[i,j]=-1j/np.sqrt(2); B[j,i]=1j/np.sqrt(2); basis.append(B)
assert len(basis)==16
A=np.column_stack([np.real(np.diag(C@B@C.conj().T)) for B in basis])
sval=svdvals(A)
assert abs(min(sval)-1/7)<1e-13
rerror=0.005
sigma_weyl=1/7-np.sqrt(28)*(2/np.sqrt(7)+rerror)*rerror
assert sigma_weyl>0.12
S['checks']['four_mode']={'isometry_residual':f(np.linalg.norm(C.conj().T@C-np.eye(4))),'rank':int(np.linalg.matrix_rank(A)),'sigma_min':f(min(sval)), 'sigma_min_accepted_row_error_0p005':f(sigma_weyl), 'psd_projection_statement':'Metric projection onto convex PSD cone is nonexpansive in Frobenius norm.'}

# B. Block PSD positivity bound: independent synthetic exact checks with coherent cross-blocks.
# G = zz*, true projection = PGP, unmeasured tail norm^2 exactly epsilon.
alpha=np.array([.3+.2j,.5+.1j,.2-.1j,.4],complex)
beta=np.array([.12+.01j,.1-.06j],complex)
z=np.r_[alpha,beta]; G=np.outer(z,z.conj())
N4=f(np.trace(G[:4,:4]).real); eps=f(np.trace(G[4:,4:]).real)
rng=np.random.default_rng(20261031)
Q=rng.normal(size=(6,6))+1j*rng.normal(size=(6,6)); M=(Q+Q.conj().T)/2
Maa=M[:4,:4]; Mab=M[:4,4:]; Mbb=M[4:,4:]
diff=abs(np.trace(G@M)-np.trace(G[:4,:4]@Maa))
bound=2*np.linalg.norm(Mab,2)*np.sqrt(N4*eps)+np.linalg.norm(Mbb,2)*eps
assert diff<=bound*(1+1e-12)
S['checks']['modal_leakage']={'synthetic_trace_N4':N4,'synthetic_trace_tail':eps,'test_observable_error':f(diff),'certified_upper_bound':f(bound),'domain':'Bounded calibrated aperture-averaged Hermitian observable M; point evaluation not necessarily bounded.'}

# C. Band-limited two-plane inversion at most 60 deg from optical axis; no sources inside slab.
lam=780e-9; d=lam/4
angles=np.linspace(0,np.deg2rad(60),600)
sinmins=[]
for theta in angles:
 kd=np.pi/2*np.cos(theta)
 H=np.array([[1,1],[np.exp(1j*kd),np.exp(-1j*kd)]],complex)
 sinmins.append(min(svdvals(H)))
smin=min(sinmins)
theory_smin=np.sqrt(2-np.sqrt(2))
assert abs(smin-theory_smin)<1e-12
S['checks']['bidirectional_3d']={'planar_distance_nm':195.,'angular_band_deg':60.,'band_min_singular':f(smin),'exact_lower':f(theory_smin),'inverse_noise_amplification_max':f(1/smin),'interior_source_nonidentifiability':'Nonzero compactly supported smooth vector potential A yields E=i*omega*A, H=curl(A)/mu, and interior J=curlcurl(A)/mu-omega^2*eps*A, with zero fields at both measurement planes.'}

# D. Plasma refractive index, exact coherent uniform RF slab transmittance, optical phase bound, lens f minimum.
fRF=30e9; wRF=2*np.pi*fRF; kRF=wRF/pc.c
wOpt=2*np.pi*pc.c/lam; kOpt=wOpt/pc.c
ncrit=pc.epsilon_0*pc.m_e*wRF*wRF/(pc.e*pc.e)
ncritopt=pc.epsilon_0*pc.m_e*wOpt*wOpt/(pc.e*pc.e)
ratio=ncrit/ncritopt
L=.01
phi_max=kOpt*L*(1-np.sqrt(1-ratio))
# Same numerical formula as R29: above is roundoff-limited, below a stable form.
phi_max_stable=kOpt*L*ratio/(1+np.sqrt(1-ratio))
assert abs(phi_max-phi_max_stable)/phi_max_stable<1e-7
x=0.9; nrf=np.sqrt(1-x); beta=kRF*L*nrf
transRF=1/(1+((1-nrf*nrf)**2/(4*nrf*nrf))*np.sin(beta)**2)
refl_single=((1-nrf)/(1+nrf))**2
assert abs(transRF-0.3714610700501581)<1e-12
max_f_1mm=kOpt*(1e-3)**2/(2*phi_max_stable)
assert 16000<max_f_1mm<17000
# Correct loss through common slab and amplitude/phase note.
S['checks']['plasma']={'ncrit_RF_m3':f(ncrit),'opt_crit_m3':f(ncritopt),'phi_780_singlepass_max_rad':f(phi_max_stable),'x_ne_over_crit':x,'nrf':f(nrf),'air_plasma_single_interface_power_R':f(refl_single),'lossless_two_interface_RF_slab_power_T':f(transRF),'f_min_780_for_1mm_aperture_m':f(max_f_1mm),'f_min_for_0p1mm_aperture_m':f(max_f_1mm/100),'f_min_for_0p01mm_aperture_m':f(max_f_1mm/10000),'f_min_for_1mm_at_100idealpasses_m':f(max_f_1mm/100),'scope':'Cold unmagnetized lossless electron plasma, n_e <= ncritRF, 1cm, 30GHz and 780nm in same cell; lens phase bound assumes paraxial thin-screen, parabolic radial phase, no windows/reflection phase corrections.'}
# Generate one figure on RF transmission for 0<x<1 with air-plasma-air at 1cm
xx=np.linspace(0,0.999,400); ns=np.sqrt(1-xx); bs=kRF*L*ns
TT=1/(1+((1-ns**2)**2/(4*ns**2))*np.sin(bs)**2)
fig,ax=plt.subplots(figsize=(7.7,3.65))
ax.plot(xx,TT,label='RF slab power transmission (30 GHz)')
ax.scatter([x],[transRF],s=42,color='#aa4532',zorder=3)
ax.annotate(f'0.9 ncrit: T={transRF:.3f}',(x,transRF),xytext=(.52,.2),arrowprops={'arrowstyle':'->'})
ax.set_xlabel('Electron density / 30-GHz critical density'); ax.set_ylabel('Transmitted power fraction')
ax.set_ylim(0,1.05); ax.set_xlim(0,1); ax.grid(alpha=.25)
ax.set_title('Synthetic lossless 1-cm plasma slab; two interfaces included')
fig.tight_layout(); fig.savefig(F/'R30_RF_TRANSMISSION.png',dpi=180);plt.close(fig)

# E. General finite-click data cannot identify arbitrary g2, but continuum generating function is unique in ideal exact theory.
eta=[sp.Rational(2,100),sp.Rational(25,100),sp.Rational(70,100)]
V=sp.Matrix([[ (1-e)**n for n in range(5)] for e in eta]+[[1 for n in range(5)]])
null=V.nullspace()
assert len(null)==1
v=null[0]
# pick uniform p and small rational nonzero perturbation to keep both distributions >=0
base=sp.Matrix([sp.Rational(1,5)]*5)
h=sp.Rational(1,1000)/max(abs(x) for x in v)
p1=base+h*v; p2=base-h*v
assert all(x>0 for x in p1) and all(x>0 for x in p2)
assert V*p1==V*p2
n=sp.Matrix([0,1,2,3,4]); n2=sp.Matrix([0,0,2,6,12])
mu1=(n.T*p1)[0]; mu2=(n.T*p2)[0]
g2a=sp.factor((n2.T*p1)[0]/mu1**2)
g2b=sp.factor((n2.T*p2)[0]/mu2**2)
assert g2a!=g2b
# PNR with n<=3 Hoeffding confidence intervals from 555555 independent gates.
cut=3; M=555555; delta=.01
pp=np.array([.70,.20,.08,.02])
mu=f(sum(k*p for k,p in enumerate(pp)))
qq=f(sum(k*(k-1)*p for k,p in enumerate(pp)))
epsH=np.sqrt(np.log(4/delta)/(2*M))
epsMu=cut*epsH; epsQ=cut*(cut-1)*epsH
ci=[max(0,(qq-epsQ)/(mu+epsMu)**2),(qq+epsQ)/(mu-epsMu)**2]
assert ci[0]<qq/mu**2<ci[1]
S['checks']['g2']={'finite_efficiencies':list(map(float,eta)),'normalized_nmax4_null_vector_integer':[int(a) for a in list(sp.ilcm(*[sp.denom(vj) for vj in v])*v)],'two_positive_distributions':[[str(e) for e in p1],[str(e) for e in p2]],'all_three_no_click_equal_exact':True,'two_different_g2':[str(g2a),str(g2b)],'ideal_PNR_hypothetical_nmax':3,'ideal_PNR_M_independent_gates':M,'ideal_PNR_confidence':0.99,'ideal_PNR_p':pp.tolist(),'ideal_PNR_mean_n':mu,'ideal_PNR_mean_n_nminus1':qq,'ideal_PNR_g2':qq/mu**2,'ideal_PNR_99pct_interval':ci,'identifiability_note':'Exact PGF on a real open interval inside unit disc uniquely fixes all p_n by the analytic identity theorem, but finite samples do not; no general uniform g2 confidence bound without tails or moments.'}

# F. Four-aperture 7-grid astronomy vs unrestricted positive sky distributions.
ths=np.linspace(0,2*np.pi,8192,endpoint=False)
for kk in range(4):
 # exact orthogonality of exp(i*kk theta) cos(4 theta) for |kk|<=3; FFT numerical check
 val=np.mean(np.exp(1j*kk*ths)*np.cos(4*ths))
 assert abs(val)<1e-14
S['checks']['astronomy']={'4_aperture_known_grid_cells':7,'max_lag':3,'unrestricted_counterexample':'p_+(theta)=(1+0.5*cos(4theta))/(2pi) and p_-(theta)=(1-0.5*cos(4theta))/(2pi) have identical lag-0..3 Fourier samples yet differ.','synthetic_null_residual_max':f(max(abs(np.mean(np.exp(1j*k*ths)*np.cos(4*ths))) for k in range(4)))}

# G. Gauge non-uniqueness of single gravity accel and scalar magnetic channel, radial gravitational source density.
S['checks']['gravity_magnetic']={'gravimeter_gauge':'Signal a_eff=g-a_platform invariant under (g,a_platform)->(g+Delta,a_platform+Delta).','scalar_magnetometer':'B and -B have equal scalar |B|.','exterior_gravity':'Two spherically symmetric compact mass densities with same total mass M have identical external Newtonian g=GM/r^2; gravimetry alone cannot distinguish matter composition.','gradiometer':'Difference of simultaneous matched dual-atom interferometer readings removes common platform acceleration, but not differential inertial systematics.'}

# H. 30fps and sensor budget, see R29 fixture. Original camera 8*128*128*2 per frame.
fps=30.; gateperiod=60e-9; gates=math.floor((1/fps)/gateperiod)
old_spad=78.38e6; new_spad=354.8906666666667e6; camera=8*128*128*2*fps
old_total=old_spad+camera; new_total=new_spad+camera
flush=0.002
assert gates==555555
S['checks']['throughput']={'fps':fps,'frame_time_ms':1000/fps,'detector_gates_per_frame':gates,'r28_camera_8tile_MBps':camera/1e6,'r29_twelve_spad_tag_MBps':new_spad/1e6,'r29_plus_camera_steady_MBps':new_total/1e6,'r29_plus_camera_burst_in_2ms_GBps':(new_total/fps/flush)/1e9,'r29_burst_payload_MB':new_total/fps/1e6,'atom_2T_ms':20.,'atom_remaining_prep_plus_read_plus_reset_ms':1000/fps-20.,'comment':'These are necessary ideal payload bandwidth/schedule constraints, not realized worst-case execution timing; other sensors require extra budget.'}

# I. Verify original first pages byte-identical is performed by build_package on PDF pages.
(D/'R30_VERIFICATION.json').write_text(json.dumps(S,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps({'status':'PASS','blocks':list(S['checks']),'plasma_RF_T':transRF,'plasma_fmin_1mm':max_f_1mm,'30fps_burst_GBps':S['checks']['throughput']['r29_plus_camera_burst_in_2ms_GBps'],'PNR_99pct_g2_interval':ci},indent=2))

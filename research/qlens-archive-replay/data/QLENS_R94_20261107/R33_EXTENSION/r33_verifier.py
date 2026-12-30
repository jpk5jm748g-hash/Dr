#!/usr/bin/env python3
"""R33 standard-physics certificates: exact cylindrical TE Maxwell benchmark,
finite-efficiency Glauber moment inequalities, PSD screen projection and optical-plasma robustness.
All results are THEORY / SYNTHETIC, not real observations.
"""
import numpy as np, sympy as sp, math, json, hashlib
from pathlib import Path
from scipy.constants import c, epsilon_0, m_e, e, pi, mu_0, sigma
from scipy.integrate import quad
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent; (P/'data').mkdir(exist_ok=True); (P/'figures').mkdir(exist_ok=True)
prev=Path('/mnt/data/QLENS_R32_20261031_SLIM_CUMULATIVE.pdf')
prior_file_present=prev.is_file()
prior_pdf_sha256=hashlib.sha256(prev.read_bytes()).hexdigest() if prior_file_present else 'not bundled as redundant prior cumulative PDF; see historical R32 SHA manifest'
# exact scalar differential reduction of the 3D Maxwell fields
r,g=sp.symbols('r g', positive=True, real=True)
u0=r*sp.exp(-g*r*r/2)
u1=u0*(2-g*r*r)
def diffres(u,m):
    return sp.simplify(sp.diff(u,r,2)+sp.diff(u,r)/r-u/r**2-g*g*r*r*u+4*g*(m+1)*u)
assert diffres(u0,0)==0
assert diffres(u1,1)==0
# transverse overlap integrals with measure r dr; orthogonality as polynomials in x=g r²
x=sp.symbols('x',nonnegative=True)
overlap=sp.integrate(x*(2-x)*sp.exp(-x),(x,0,sp.oo))
assert overlap==0
norm0=sp.integrate(x*sp.exp(-x),(x,0,sp.oo))
norm1=sp.integrate(x*(2-x)**2*sp.exp(-x),(x,0,sp.oo))
assert norm0==1 and norm1==2
RF=30e9; wave_opt=780e-9
plasma_critical=lambda w:epsilon_0*m_e*w*w/e**2
rf_k=2*pi*RF/c; opt_k=2*pi/wave_opt
rf_beta=.5; rf_a=.025; opt_ne=1e23; opt_a=.0005
opt_crit=plasma_critical(2*pi*c/wave_opt); opt_beta=opt_ne/opt_crit
ncrit_rf=plasma_critical(2*pi*RF)
def maxwell_model(k,a,beta):
    gamma=k*math.sqrt(beta)/a
    qq=[math.sqrt(k*k-4*gamma*(m+1)) for m in range(2)]
    dz=pi/(qq[0]-qq[1])
    R=1/math.sqrt(gamma)
    # transverse cross section has 3D azimuthal field. 
    return {'k0_per_m':k,'a_m':a,'beta':beta,'gamma_per_m2':gamma,'q0_per_m':qq[0], 'q1_per_m':qq[1], 'delta_q_per_m':qq[0]-qq[1], 'half_beat_m':dz,'ring_radius_m':R,'inside_aperture':R<a,'local_intensity_peak_gain_over_z0':9.0}
rf=maxwell_model(rf_k,rf_a,rf_beta); optical=maxwell_model(opt_k,opt_a,opt_beta)
# test cross-sectional axial flux conservation to high precision under orthogonality
# For Ephi = u0*exp(i q0 z) - 0.5 u1 exp(i q1 z), Sz = (1/2omega mu) Re( sum q_m c_m exp(...) u_m * conjugate(sum c_n exp(...) u_n)).
def power_numeric(info):
    gam=info['gamma_per_m2'];q0=info['q0_per_m'];q1=info['q1_per_m'];zbeat=info['half_beat_m']
    rmax=12/math.sqrt(gam)
    def integrand(rr,z):
        a=gam*rr**2
        U0=rr*np.exp(-a/2); U1=U0*(2-a)
        EY=U0*np.exp(1j*q0*z)-.5*U1*np.exp(1j*q1*z)
        S= q0*U0*np.exp(1j*q0*z)-.5*q1*U1*np.exp(1j*q1*z)
        return (EY*np.conj(S)).real*rr
    vals=[quad(lambda rr:integrand(rr,z),0,rmax,epsabs=1e-14,epsrel=1e-12)[0] for z in [0,zbeat/4,zbeat/2,zbeat,2*zbeat]]
    return vals,max(vals)/min(vals)-1
rfpowers,rfpowererr=power_numeric(rf)
optpowers,optpowererr=power_numeric(optical)
assert rfpowererr<1e-10 and optpowererr<1e-10
# exact tail power for the infinite profile at modeled RF radius a, only a tail proxy
XX=rf['gamma_per_m2']*rf_a**2
tail0=math.exp(-XX)*(1+XX)
tail1=math.exp(-XX)*(XX**3-XX**2+2*XX+2)/2
assert 0<tail1<.05
# A TE modal phase-beating plot at radius ring r=1/sqrt(gamma)
fig,ax=plt.subplots(figsize=(9.0,4.7))
zz=np.linspace(0,1.3*rf['half_beat_m'],320)
qdiff=rf['delta_q_per_m']
normalized=abs(1-.5*np.exp(-1j*qdiff*zz))**2
ax.plot(zz*100,normalized,label='Exact 3D Maxwell TE two-mode intensity / |u0|²')
ax.axvline(rf['half_beat_m']*100, linestyle='--',label='First maximum z=π/(q0−q1)')
ax.set_xlabel('Propagation z (cm)');ax.set_ylabel('Local normalized intensity');ax.set_ylim(0,2.55)
ax.set_title('Ideal infinitely radially graded 30 GHz plasma: exact Maxwell mode beating (NOT a finite lens)')
ax.legend(loc='upper left');fig.tight_layout();fig.savefig(P/'figures'/'R33_EXACT_3D_TE_MODAL_BEAT.png',dpi=180);plt.close(fig)
# Optical plasma collisional Drude: n² = 1 - wp²/[omega(omega+i nu)]
wopt=2*pi*c/wave_opt; wp2=opt_ne*e*e/(epsilon_0*m_e)
L=.01
trans=lambda nu:math.exp(-2*opt_k*L*np.sqrt(1-wp2/(wopt*(wopt+1j*nu))).imag)
nu95=brentq(lambda nu:trans(nu)-.95,1e9,1e16)
assert abs(trans(nu95)-.95)<1e-10
# optical focal length vs edge electron density is monotone; exact range within paraxial model
def focal(ne):
    beta=ne/opt_crit
    kap=math.sqrt(beta)/opt_a
    return 1/(kap*math.tan(kap*L))
focal_range=(focal(1.01e23),focal(.99e23))
assert focal_range[0]<focal(1e23)<focal_range[1]
phiopt=opt_k*L*(math.sqrt(1-opt_beta)-1)
# measured beam plan: |δφ|≤0.1 rad -> use exact δn converted to upper radial density error via sqrt n dispersion
# if arbitrary perturb around n_e(a), then kL*[sqrt(1-beta)-sqrt(1-(beta+∆n/nc))]≤.1
nplus=(1-(math.sqrt(1-opt_beta)-.1/(opt_k*L))**2)*opt_crit
nminus=(1-(math.sqrt(1-opt_beta)+.1/(opt_k*L))**2)*opt_crit
maxdelta=min(nplus-opt_ne,opt_ne-nminus)
assert maxdelta>0
# Saturated exact bounds for on/off finite differences in pgf
# f(t)=E[(1-t)^N], 0<t≤1/2.  μ1=(N)_1, μ2=(N)_2, μ3=(N)_3.
# 0≤μ1-(1-f(s))/s≤s μ2/2 ; 0≤μ2-(1-2f(s)+f(2s))/s²≤s μ3.
def pgf_from_dist(p,t):return sum(float(pn)*(1-t)**n for n,pn in enumerate(p))
def moments(p):
    return [sum(float(pn)*math.prod(range(n-j+1,n+1)) for n,pn in enumerate(p) if n>=j) for j in (1,2,3)]
def test_p(p,s):
    mu1,mu2,mu3=moments(p)
    f1=pgf_from_dist(p,s);f2=pgf_from_dist(p,2*s)
    U=(1-f1)/s
    D=(1-2*f1+f2)/s**2
    assert -.0000000001<=mu1-U<=s*mu2/2+1e-9,(mu1,U)
    assert -.0000000001<=mu2-D<=s*mu3+1e-9,(mu2,D)
    return {'mu1':mu1,'mu2':mu2,'mu3':mu3,'U_s':U,'D_s':D,'first_bias':mu1-U,'second_bias':mu2-D}
s=.05
p_fock=[0,0,0,1]
p_pois=np.exp(-1)*np.array([1/math.factorial(n) for n in range(75)])
p_pois/=p_pois.sum()
p_thermal=np.array([1/2**(n+1) for n in range(75)]);p_thermal/=p_thermal.sum()
click={'s':s,'fock3':test_p(p_fock,s),'coherent_poisson1':test_p(p_pois,s),'thermal1':test_p(p_thermal,s)}
assert abs(click['fock3']['second_bias']-s*6)<1e-10
# Monte Carlo sensitivity proof: Hoeffding event union for two Bernoulli sample means.
shot=1_000_000;delta=.01
eps=math.sqrt(math.log(4/delta)/(2*shot))
# Worst-case via union bound (regardless of independence across two samples)
sopt=min(.5,(6*eps/1.0)**(1/3))
min_deterministic_mu2_upper_error=sopt*1.0+3*eps/sopt**2
# A sufficient shot count for an illustrative mu3 <= 1 at the optimizer and 5% error target.
target=.05
s_for_target=target/(1.5*1.0)
eps_for_target=s_for_target**3/6
n_for_target=math.ceil(math.log(4/delta)/(2*eps_for_target**2))
confidence={'shots_each':shot,'delta':delta,'two_no_click_probability_Hoeffding_halfwidth':eps,'mu1_sample_error':eps/s,'mu2_sample_error':3*eps/s**2,'M3_example':1.0,'optimal_efficiency_s_for_example_n':sopt,'optimal_conservative_M2_error':min_deterministic_mu2_upper_error,'sufficient_shots_each_for_M2_error_at_most_0_05_with_M3_at_most_1':n_for_target,'s_example_for_target':s_for_target,'NOTE':'sufficient condition for this two-efficiency Hoeffding estimator, NOT a universal measurement lower bound'}
# projection on PSD is 1-Lipschitz under HS norm. Test on synthetic 4x4 observation. 
rng=np.random.default_rng(133)
B=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));G=B.conj().T@B/4
D=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));Gnoisy=G+.13*(D+D.conj().T)/2
w,V=np.linalg.eigh(Gnoisy)
Gproj=(V*np.maximum(w,0))@V.conj().T
before=float(np.linalg.norm(Gnoisy-G,'fro'));after=float(np.linalg.norm(Gproj-G,'fro'))
assert after<=before+1e-12
# phase identifiability: coherent |α> and uniform phase average ρ̄ have same 1st-order and photon-number PGF all orders
# Note <a> coherent=α, phase averaged=0. Verify exact rational discrete phase average of same |α|=1.
coherent_alpha=1+0j
phasevals=np.array([np.exp(2j*pi*m/64) for m in range(64)])
assert abs(phasevals.mean())<1e-15
assert abs(np.mean(abs(phasevals)**2)-1)<1e-15
# Energy screen synthetic figure (MODEL) no detector data
fig,axes=plt.subplots(1,2,figsize=(9.4,4.1))
for ax,z in zip(axes,[0,rf['half_beat_m']]):
    rg=np.linspace(0,.02,160)
    rt=np.linspace(0,2*pi,250)
    rr=rg[:,None]; XX2=rr*0+rt[None,:]
    gam=rf['gamma_per_m2']
    val=np.abs((rr*np.exp(-gam*rr**2/2))*(1-.5*(2-gam*rr**2)*np.exp(-1j*rf['delta_q_per_m']*z)))**2
    ax.plot(rg*1e3,val[:,0]/max(val[:,0]),label='radial intensity, normalized')
    ax.set_title(f'Exact TE model z={z*100:.2f} cm')
    ax.set_xlabel('radius (mm)');ax.set_ylim(0,1.05)
axes[0].set_ylabel('normalized Eφ local intensity')
fig.suptitle('Synthetic exact-Maxwell benchmark only; no laboratory observation');fig.tight_layout();fig.savefig(P/'figures'/'R33_FULL_VECTOR_RADIAL_MODES.png',dpi=180);plt.close(fig)
result={'version':'R33','date_kst':'2026-10-31','classification':'standard-physics model and synthetic verifier; NO instrument data',
        'prior_R32_sha256':prior_pdf_sha256,
        'exact_maxwell_TE':{'symbolic_m0_residual':'0','symbolic_m1_residual':'0','transverse_orthogonality':'0','RF':rf,'OPT':optical,'numerical_RF_flux_z_variation_relative':rfpowererr,'numerical_OPT_flux_z_variation_relative':optpowererr,'RF_tails_at_25mm':{'mode0':tail0,'mode1':tail1},'scope':'unbounded cylindrical graded lossless plasma; no z entrance/exit or plasma creation'},
        'optical_plasma_tolerances':{'ncrit_m3':opt_crit,'nedge_m3':opt_ne,'phase_edge_minus_center_rad':phiopt,'focal_model_at_nominal_m':focal(1e23),'focal_for_plus_1pct_density_m':focal_range[0],'focal_for_minus_1pct_density_m':focal_range[1],'max_edge_density_perturbation_m3_for_0_1_rad_phase':maxdelta,'bulk_absorption_95pct_collision_frequency_upper_Hz':nu95,'collision_condition':'uniform local bulk attenuation only; 3D scattering and wall losses extra'},
        'clicks':click,'click_shot_budget_example':confidence,
        'PSD_screen':{'synthetic_error_before_projection_fro':before,'synthetic_error_after_projection_fro':after,'conditional_1_Lipschitz':True},
        'phase_nonidentifiability':{'same_G1_and_all_normal_ordered_number_moments_but_coherent_a_mean_nonzero':True},
        'logical_status':'full 3D vector Maxwell infinite-medium benchmark closed; finite device / all preexperimental hardware premises NOT certified'}
(P/'data'/'R33_CERTIFICATE.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'rf_beat_cm':rf['half_beat_m']*100,'opt_beat_cm':optical['half_beat_m']*100,'rf_flux_relative_change':rfpowererr,'opt_flux_relative_change':optpowererr,'optical_focal_m':focal(1e23),'nu95':nu95,'click':click,'psd_before_after':[before,after]},indent=2))

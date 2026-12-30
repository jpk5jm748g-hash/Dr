#!/usr/bin/env python3
"""Q-LENS R34 exact interfaces and numerical checks, 2026-10-31 KST.
All data here are SYNTHETIC standard-physics models; not device observations.
"""
import json, math, pathlib, hashlib
import numpy as np
import mpmath as mp
from scipy.constants import c, pi, epsilon_0, m_e, e
from scipy.special import spherical_jn,spherical_yn,jv,j0,j1
from scipy.linalg import svdvals
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=pathlib.Path(__file__).resolve().parent
(P/'data').mkdir(exist_ok=True)
(P/'figures').mkdir(exist_ok=True)
RF=30e9
WL=780e-9
F_OPT=c/WL
L=.01
R_SPHERE=.005
N_EDGE_OPT=1e23
A_OPT=.0005
NCR_RF=epsilon_0*m_e*(2*pi*RF)**2/e**2
NCR_OPT=epsilon_0*m_e*(2*pi*F_OPT)**2/e**2
RE=e**2/(4*pi*epsilon_0*m_e*c**2)
# Magnetic TE/TM interface is checked by independent continuity-equation solve.
def fresnel_slab(freq, eps1, length, theta=0, pol='TE'):
    k0=2*pi*freq/c
    kt=k0*math.sin(theta)
    kz0=np.sqrt(complex(k0*k0-kt*kt))
    kz1=np.sqrt(complex(k0*k0*eps1-kt*kt))
    if kz1.imag<0: kz1=-kz1
    if pol=='TE':Y0=kz0;Y1=kz1
    else:Y0=1/kz0;Y1=eps1/kz1
    r01=(Y0-Y1)/(Y0+Y1)
    E=np.exp(1j*kz1*length)
    den=1-r01*r01*E*E
    t=(1-r01*r01)*E/den
    r=r01*(1-E*E)/den
    # Independently enforce all four electric/magnetic tangential boundary conditions.
    # unknown x = [r, A, B, t] with t at z=L
    mat=np.array([[1,-1,-1,0],[-Y0,-Y1,Y1,0],
                  [0,E,1/E,-1],[0,Y1*E,-Y1/E,-Y0]],dtype=complex)
    rhs=np.array([-1,-Y0,0,0],dtype=complex)
    sol=np.linalg.solve(mat,rhs)
    assert abs(sol[0]-r)<1e-9 and abs(sol[-1]-t)<1e-9,(sol,r,t)
    R=abs(r)**2;T=abs(t)**2
    assert R+T <= 1+1e-10
    return dict(T=float(T),R=float(R),absorption=float(max(0,1-T-R)),
                continuity_residual=float(np.linalg.norm(mat@sol-rhs)),
                kz_in=tuple((float(kz1.real),float(kz1.imag))))
rfslab=fresnel_slab(RF,0.1,L)
assert abs(rfslab['T']-0.37146107005015794)<1e-12
opt_eps=1-N_EDGE_OPT/NCR_OPT
optslab=fresnel_slab(F_OPT,opt_eps,L)
assert abs(optslab['T']+optslab['R']-1)<1e-12
angles={}
for theta_deg in [0,10,15]:
    angles[str(theta_deg)]={polar:fresnel_slab(RF,0.5,L,math.radians(theta_deg),polar) for polar in ['TE','TM']}
# Exact finite homogeneous plasma sphere from multipole matching (Mie).
x=2*pi*RF*R_SPHERE/c
def psi(l,z):return z*spherical_jn(l,z)
def dpsi(l,z):return spherical_jn(l,z)+z*spherical_jn(l,z,derivative=True)
def xi(l,z):return z*(spherical_jn(l,z)+1j*spherical_yn(l,z))
def dxi(l,z):return (spherical_jn(l,z)+z*spherical_jn(l,z,derivative=True)) + 1j*(spherical_yn(l,z)+z*spherical_yn(l,z,derivative=True))
def mie(eps,nmax):
    m=np.sqrt(complex(eps));aa=[];bb=[]
    for l in range(1,nmax+1):
        y=m*x
        a=(m*psi(l,y)*dpsi(l,x)-psi(l,x)*dpsi(l,y))/(m*psi(l,y)*dxi(l,x)-xi(l,x)*dpsi(l,y))
        b=(psi(l,y)*dpsi(l,x)-m*psi(l,x)*dpsi(l,y))/(psi(l,y)*dxi(l,x)-m*xi(l,x)*dpsi(l,y))
        aa.append(a);bb.append(b)
    ar=np.array(aa);br=np.array(bb);ls=np.arange(1,nmax+1)
    qsca=float((2/x**2)*np.sum((2*ls+1)*(np.abs(ar)**2+np.abs(br)**2)))
    qext=float((2/x**2)*np.sum((2*ls+1)*np.real(ar+br)))
    return {'nmax':nmax,'Qsca':qsca,'Qext':qext,'Qabs':qext-qsca,
            'max_lossless_unitarity_residual':float(np.max(np.abs(np.real(ar)-abs(ar)**2))) if abs(complex(eps).imag)<1e-15 else None}
lossless={n:mie(.5,n) for n in [10,12,16,20]}
lossy_eps=1-.5/(1+0.05j)
absorbing={n:mie(lossy_eps,n) for n in [10,12,16,20]}
assert abs(lossless[16]['Qsca']-lossless[20]['Qsca'])<1e-13
assert abs(lossless[16]['Qext']-lossless[20]['Qext'])<1e-13
assert abs(absorbing[16]['Qsca']-absorbing[20]['Qsca'])<1e-13
assert abs(absorbing[16]['Qext']-absorbing[20]['Qext'])<1e-13
assert abs(lossless[20]['Qabs'])<1e-12 and absorbing[20]['Qabs']>0
# High precision independent test using half-integer Bessel functions.
mp.mp.dps=70
xm=mp.mpf(str(x))
def mj(l,z):return mp.sqrt(mp.pi/(2*z))*mp.besselj(l+mp.mpf('.5'),z)
def my(l,z):return mp.sqrt(mp.pi/(2*z))*mp.bessely(l+mp.mpf('.5'),z)
def mpsi(l,z):return z*mj(l,z)
def mdpsi(l,z):return z*mj(l-1,z)-l*mj(l,z)
def mxi(l,z):return z*(mj(l,z)+1j*my(l,z))
def mdxi(l,z):return z*(mj(l-1,z)+1j*my(l-1,z))-l*(mj(l,z)+1j*my(l,z))
def mmie(eps,nmax):
    m=mp.sqrt(eps);Qsca=mp.mpf(0);Qext=mp.mpf(0)
    for l in range(1,nmax+1):
        y=m*xm
        aa=(m*mpsi(l,y)*mdpsi(l,xm)-mpsi(l,xm)*mdpsi(l,y))/(m*mpsi(l,y)*mdxi(l,xm)-mxi(l,xm)*mdpsi(l,y))
        bb=(mpsi(l,y)*mdpsi(l,xm)-m*mpsi(l,xm)*mdpsi(l,y))/(mpsi(l,y)*mdxi(l,xm)-m*mxi(l,xm)*mdpsi(l,y))
        Qsca+=(2*l+1)*(abs(aa)**2+abs(bb)**2)
        Qext+=(2*l+1)*mp.re(aa+bb)
    return float(2*Qsca/xm**2),float(2*Qext/xm**2)
hp_ls=mmie(mp.mpf('.5'),12)
hp_abs=mmie(1-mp.mpf('.5')/(1+mp.mpf('.05')*1j),12)
assert abs(hp_ls[0]-lossless[12]['Qsca'])<1e-12
assert abs(hp_abs[0]-absorbing[12]['Qsca'])<1e-12
assert abs(hp_abs[1]-absorbing[12]['Qext'])<1e-12
# Airy finite pupil at R32 ideal optical focus (paraxial and uniform pupil only).
f=.45477086982246917
u_zero=3.8317059702075125
r_airy=u_zero*WL*f/(2*pi*A_OPT)
nf=A_OPT**2/(WL*f)
encircled=1-j0(u_zero)**2
assert .83<encircled<.85
# RF ordinary propagating plasma constraint forbids strong single-pass 780-nm lens in the same cell.
phi_max=RE*WL*L*NCR_RF
f_lower=(2*pi/WL)*A_OPT*A_OPT/(2*phi_max)
assert f_lower>4000
mp.mp.dps=90
nrf=mp.sqrt(1-mp.mpf('1e23')/mp.mpf(str(NCR_RF)))
k_rf=2*mp.pi*mp.mpf(str(RF))/mp.mpf(str(c))
rr=(1-nrf)/(1+nrf)
E=mp.exp(1j*k_rf*nrf*mp.mpf(str(L)))
t=(1-rr*rr)*E/(1-rr*rr*E*E)
rf_opt_density_log10T=float(mp.log10(abs(t)**2))
assert rf_opt_density_log10T< -500
# Four-mode propagation through known calibrated linear passive 4x4 transfer.
rng=np.random.default_rng(34)
W=rng.standard_normal((4,4))+1j*rng.standard_normal((4,4))
u,s,vt=np.linalg.svd(W)
T=u@np.diag([.98,.92,.78,.51])@vt
Q=rng.standard_normal((4,4))+1j*rng.standard_normal((4,4))
Kin=Q@Q.conj().T
Kout=T@Kin@T.conj().T
in_rec=np.linalg.inv(T)@Kout@np.linalg.inv(T.conj().T)
assert np.linalg.norm(Kin-in_rec,'fro')<1e-12
obs_noise=rng.standard_normal((4,4))+1j*rng.standard_normal((4,4))
obs_noise=(obs_noise+obs_noise.conj().T)/2*1e-4
Erec=np.linalg.inv(T)@obs_noise@np.linalg.inv(T.conj().T)
error_bound=np.linalg.norm(obs_noise,'fro')/min(svdvals(T))**2
assert np.linalg.norm(Erec,'fro') <= error_bound+1e-12
Tsing=np.diag([1,1,1,0])
K1=np.zeros((4,4));K2=np.diag([0,0,0,1])
assert np.array_equal(Tsing@K1@Tsing.conj().T,Tsing@K2@Tsing.conj().T)
# Diagrams
fig,ax=plt.subplots(figsize=(8,4.2))
coll=np.linspace(0,.14,30)
qabs=[];qsca=[]
for tcollision in coll:
    ed=1-.5/(1+1j*tcollision)
    mm=mie(ed,16)
    qabs.append(mm['Qabs']);qsca.append(mm['Qsca'])
ax.plot(coll,qsca,label='Q scattering (full-vector finite sphere)')
ax.plot(coll,qabs,label='Q absorption (full-vector finite sphere)')
ax.set_xlabel('Collision frequency / RF angular frequency (30 GHz)')
ax.set_ylabel('Dimensionless efficiency')
ax.set_title('Finite spherical plasma: exact Maxwell Mie model (synthetic)')
ax.grid(alpha=.2);ax.legend();fig.tight_layout();fig.savefig(P/'figures/R34_FINITE_SPHERE_MIE.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.2))
rho=np.linspace(0,.0012,600)
arg=2*pi*A_OPT*rho/(WL*f)
intens=np.ones_like(arg)
intens[1:]=(2*j1(arg[1:])/arg[1:])**2
ax.plot(rho*1e3,intens)
ax.axvline(r_airy*1e3,linestyle='--',label='First Airy null, 0.433 mm')
ax.set_title('R32 780nm finite circular pupil: paraxial diffraction benchmark')
ax.set_xlabel('Focal-plane radial displacement (mm)')
ax.set_ylabel('Normalized intensity')
ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(P/'figures/R34_FOCUS_DIFFRACTION.png',dpi=180);plt.close(fig)

result={
'version':'R34', 'date_kst':'2026-10-31', 'class':'THEORY/SYNTHETIC ONLY; no physical measurements',
'prior_R33_pdf_sha256':hashlib.sha256(pathlib.Path('/mnt/data/QLENS_R33_20261031_SLIM_CUMULATIVE.pdf').read_bytes()).hexdigest(),
'no_guided_TE_vacuum_clad':{'theorem':'for real epsilon(r)<=1 and vacuum exterior, no nontrivial square-integrable azimuthal TE solution with real q^2>k0^2','domain':'z-invariant finite-radius plasma cylinder; finite z lens excluded'},
'finite_z_exact_slab':{'rf_0p9_ncritical':rfslab,'optical_1e23':optslab,'incidence_tests':angles},
'full_3d_finite_sphere_Mie':{'radius_m':R_SPHERE,'rf_hz':RF,'size_x':x,'density_fraction_ncritical':.5,'lossless':lossless[20],'collisional_ratio_nu_over_omega':.05,'absorbing':absorbing[20],'independent_high_precision_lossless_12':hp_ls,'independent_high_precision_absorbing_12':hp_abs},
'cross_frequency_conflict':{'ncritical_RF_m3':NCR_RF,'optical_lens_edge_density_m3':N_EDGE_OPT,'ratio_n_edge_over_RF_ncritical':N_EDGE_OPT/NCR_RF,'log10_RF_T_in_1cm_slab_with_optical_density':rf_opt_density_log10T,'max_single_pass_780nm_phase_rad_given_30GHz_bulk_propagation':phi_max,'minimum_paraxial_thin_screen_f_at_a0p5mm_m':f_lower},
'optical_finite_pupil':{'lambda_m':WL,'radius_m':A_OPT,'nominal_paraxial_focal_length_m':f,'first_Airy_null_m':r_airy,'Fresnel_number_a2_over_lambda_f':nf,'uniform_circular_pupil_encircled_fraction_first_null':encircled},
'four_mode_transfer':{'minimum_singular_value_synthetic':float(min(svdvals(T))),'inverse_test_Fnorm_residual':float(np.linalg.norm(Kin-in_rec,'fro')),'synthetic_noise_residual_Fnorm':float(np.linalg.norm(Erec,'fro')),'analytical_noise_error_bound_Fnorm':float(error_bound),'singular_counterexample_exact':True},
'limitations':'Finite sphere is not the finite radially graded cylinder; no laboratory density/temperature/cryostat or 30 fps device measurements.'}
with open(P/'data'/'R34_CERTIFICATE.json','w') as fh:json.dump(result,fh,ensure_ascii=False,indent=2)
for key in ['no_guided_TE_vacuum_clad','finite_z_exact_slab','full_3d_finite_sphere_Mie','cross_frequency_conflict','optical_finite_pupil','four_mode_transfer']:
 print(key, result[key])
print('ALL R34 THEORY CHECKS PASS')

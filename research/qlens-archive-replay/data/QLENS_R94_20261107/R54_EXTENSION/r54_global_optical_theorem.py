#!/usr/bin/env python3
"""R54: energy-ledger-based *necessary* lower bound for the R52 Q20 voxel polarization.
All material constants follow the archived 30 GHz model. This is an exact formal
identity for a cubic-voxel polarization/contrast, with numerical angular cubature
and a *rigorous analytic cubature truncation* bound; floating-point error not
interval certified. It does not certify the physical graded cylinder solution.
"""
from pathlib import Path
import json, math, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.constants import c,epsilon_0,mu_0
BASE=Path(__file__).resolve().parent
SOURCE=(BASE.parent/'R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz' if (BASE.parent/'R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz').exists() else BASE/'QLENS_R53_20261101/R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz')
z=np.load(SOURCE)
P=np.asarray(z['polarization']); chi=np.asarray(z['chi']); pts=np.asarray(z['points']); h=.0025
assert P.shape==(1264,3) and pts.shape==(1264,3)
w=2*math.pi*30e9;k=w/c; Z0=math.sqrt(mu_0/epsilon_0); K=w*epsilon_0/2
vec_in=np.array([.3,0,math.sqrt(1-.3**2)])
phase=np.exp(1j*k*(pts@vec_in))
Ein=np.zeros_like(P);Ein[:,1]=phase
src_sums=np.sum(np.abs(P)**2,axis=1)
absorption=K*h**3*np.sum(np.imag(chi)*src_sums/np.abs(chi)**2)
# Exact volumetric incident plane-wave integral over complete cubic voxels
factor_in=np.prod(np.sinc(k*vec_in*h/(2*math.pi)))
extinction_center=K*h**3*np.imag(np.vdot(Ein,P))
extinction=extinction_center*factor_in
C=h**3*np.sum(np.abs(chi)**2/np.imag(chi))
P1=h**3*np.sum(np.linalg.norm(P,axis=1))
R=float(np.max(np.linalg.norm(pts,axis=1))+math.sqrt(3)*h/2)

def scat_spherical(n_mu,n_phi):
    mus,wg=leggauss(n_mu)
    ph=np.arange(n_phi)*2*math.pi/n_phi
    cosphi=np.cos(ph);sinphi=np.sin(ph)
    factor=(k*k/(4*math.pi))*h**3
    all_power=0.
    for mu,weight in zip(mus,wg):
        sxy=math.sqrt(1-mu*mu)
        ss=np.column_stack((sxy*cosphi,sxy*sinphi,np.full(n_phi,mu)))
        phase=np.exp(-1j*k*(pts@ss.T))
        Q=(P.T@phase).T
        Q-=np.sum(Q*ss,axis=1)[:,None]*ss
        form=np.prod(np.sinc(k*h*ss/(2*math.pi)),axis=1)
        f=Q*form[:,None]*factor
        all_power+=weight*(2*math.pi/n_phi)*float(np.sum(np.sum(np.abs(f)**2,axis=1)))/(2*Z0)
    return all_power

samples=[]
for nmu,nphi in [(28,56),(42,84),(56,112),(68,138),(72,146)]:
    power=scat_spherical(nmu,nphi)
    samples.append({'n_mu':nmu,'n_phi':nphi,'radiated_power_W':power,
                    'energy_imbalance_W':extinction-absorption-power,
                    'necessary_weighted_residual_lower_V_per_m':abs(extinction-absorption-power)/math.sqrt(K*C*absorption)})
N=65
# A spherical polynomial of total degree <=2*N+4 is integrated exactly by
# the 68x138 product rule. For the exponential's Taylor remainder with real u,
# |R_N(iu)| <= |u|^(N+1)/(N+1)!. All source voxels are within |r|<=R.
remainder=math.exp((N+1)*math.log(k*R)-math.lgamma(N+2))
Fmax=(k*k/(4*math.pi))*P1
epsF=Fmax*remainder
quadrature_cert=8*math.pi/(2*Z0) *(2*Fmax+epsF)*epsF
power=samples[-2]['radiated_power_W']
energy_defect=extinction-absorption-power
eta=abs(energy_defect)/math.sqrt(K*C*absorption)
# These are diagnostic computational values, not interval-certified rounding bounds.
summary={
  'model':'R52 Q20 source as exactly piecewise-constant finite cubic voxel polarization and contrast',
  'source_name':SOURCE.name,'frequency_hz':30e9,'voxel_edge_m':h,'voxel_count':int(len(P)),
  'mathematics':{
      'identity':'Pext-Pabs-Pscat = (omega*epsilon0/2)*Im int_D rho_E.conj dot P dV; rho_E=Einc+Vout[P]-P/chi',
      'eta_weighted':'sqrt( int_D (abs(chi)^2/Imchi)*abs(rho_E)^2 dV / C )',
      'C':'int_D (abs(chi)^2/Imchi) dV',
      'inequality':'eta_weighted >= abs(Pext-Pabs-Pscat) / sqrt( (omega*epsilon0/2)*C*Pabs )'
  },
  'values':{'vacuum_impedance_ohm':Z0,'omega_epsilon0_over2':K,'k_m_inverse':k,
       'incident_finite_cell_sinc_factor':float(factor_in),'extinction_center_only_W':float(extinction_center),
       'extinction_exact_voxel_incident_W':float(extinction),
       'absorption_exact_voxel_W':float(absorption),
       'radiated_power_quadrature_W':float(power),'power_defect_W':float(energy_defect),
       'C_weight_m3':float(C),'necessary_eta_lower_V_per_m':float(eta),
       'target_V_per_m':1e-5,'lower_over_target':float(eta/1e-5)},
  'certified_angular_quadrature_truncation':{'Taylor_degree':N,'n_mu':68,'n_phi':138,
       'max_source_radius_upper_m':R,'kR':k*R,'sum_abs_source_amplitude_m2':P1,
       'exp_remainder_sup':remainder,'power_integral_error_bound_W':quadrature_cert,
       'note':'Analytic integral-versus-quadrature bound only. Separate finite-precision rounding enclosure would be required to call the printed numerical energy interval formal interval certification.'},
  'independent_angular_quadratures':samples,
  'final_status':'Archived piecewise-constant voxel candidate excluded from 1e-5 weighted residual target by global optical-power ledger, subject to indicated numerical rounding, even with correct incident voxel integration; DOES NOT exclude a new H(curl)-conforming outgoing Maxwell candidate.'
}
(BASE/'R54_GLOBAL_POWER_CERTIFICATE.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary['values'],indent=2))
print('Certified angular quadrature truncation <',quadrature_cert,'W')
print('angular convergence:',[(d['n_mu'],d['n_phi'],d['radiated_power_W']) for d in samples])

#!/usr/bin/env python3
"""Actually evaluate the 33-mode incident SOURCE (not the scattered solution).

Creates 2-D mode arrays, cross-checks a 3D reconstruction at random points,
and a source-tail diagnostic figure. No Maxwell scattering solve is performed.
"""
from pathlib import Path
import json, numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jv
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DIR = Path(__file__).resolve().parent
M = 16; mode=np.arange(-M,M+1)
a=0.025;l=0.005;k=2*np.pi*30e9/299792458
beta=0.5;delta=0.03;dx=0.3;dz=np.sqrt(1-dx*dx)
Nr=64;Nz=40
pr,wr=leggauss(Nr);pz,wz=leggauss(Nz)
r=.5*a*(pr+1);z=l*pz
wr=.5*a*wr;wz=l*wz
w=beta/delta*(r/a)**2
kappa=k*dx*r
bmn=lambda n: (1j)**(n)*jv(n,kappa)  # phase * real Bessel
rad=np.array([(bmn(int(m-1))-bmn(int(m+1)))/(2j) for m in mode]).T
az=np.array([(bmn(int(m-1))+bmn(int(m+1)))/2 for m in mode]).T
ampl=1j*np.sqrt(w)[:,None]*np.exp(1j*k*dz*z)[None,:]
c_modes=np.zeros((Nr,Nz,len(mode),3),dtype=np.complex128)
c_modes[:,:,:,0]=ampl[:,:,None]*rad[:,None,:]
c_modes[:,:,:,1]=ampl[:,:,None]*az[:,None,:]
# 3D reconstruction at selected physical points in rotating cylindrical basis.
phis=np.linspace(0,2*np.pi,257,endpoint=False)
reconstructed=np.einsum('rm,pm->rp',rad,np.exp(1j*np.outer(phis,mode)))
reconstructed_az=np.einsum('rm,pm->rp',az,np.exp(1j*np.outer(phis,mode)))
truewave=np.exp(1j*kappa[:,None]*np.cos(phis)[None,:])
true_rad=truewave*np.sin(phis)[None,:]
true_az=truewave*np.cos(phis)[None,:]
err=np.sqrt(abs(reconstructed-true_rad)**2+abs(reconstructed_az-true_az)**2)
max_err=float(np.max(err))
# Source-mode Parseval: ∑_m (|rad|²+|az|²) vs 1.
energy=np.sum(abs(rad)**2+abs(az)**2,axis=1)
loss=float(np.max(abs(energy-1)))
assert max_err<1e-7, max_err
assert loss<1e-12, loss
# Numerical radial integration: theta² = (∫ r*w tail)/∫r*w.
def tail_at_t(t):
 n=np.arange(M+1,M+60)
 return float(np.sum(jv(n-1,t)**2+jv(n+1,t)**2))
weighted_tail_squared=quad(lambda x:4*x**3*tail_at_t(k*dx*a*x),0,1,epsabs=1e-24)[0]
print('source tail diagnostic: ',np.sqrt(weighted_tail_squared))
np.savez_compressed(DIR/'R63_EXECUTED_INCIDENT_SOURCE_33_MODES.npz',
    m=mode,r=r,z=z,r_weights=wr,z_weights=wz,
    c_modes_r_phi_z=c_modes,
    radial_weight=w,
    physical_parameters=np.array([a,2*l,k,beta,delta,dx,dz]))
# Certified upper bound computed here solely for display; exact verifier proves it.
from math import factorial
b=1887/800
theoretical_bound=[]
for m in range(6,26):
 t=np.sqrt(18*b**(2*m)/factorial(m)**2/(1-(b/(m+1))**2))
 theoretical_bound.append(t)
fig,ax=plt.subplots(figsize=(8.5,4.5))
ax.semilogy(np.arange(6,26),theoretical_bound,'o-',label='Certified analytic upper bound')
ax.axhline(1e-5,ls='--',color='gray',label='Constitutive residual goal')
ax.axvline(16,ls=':',color='black',label='R63 cutoff M=16')
ax.set(xlabel='Azimuthal cutoff M (kept modes: -M ... M)',ylabel='Relative loss-weighted source tail upper bound',
       title='Exact cylindrical Maxwell symmetry: 33-mode reduction')
ax.legend(fontsize=8); ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(DIR/'R63_ANGULAR_TAIL_BOUNDS.png',dpi=160);plt.close(fig)
info={
 'saved_numpy_array':'R63_EXECUTED_INCIDENT_SOURCE_33_MODES.npz',
 'mode_indices':[-M,M], 'N_modes':len(mode),'radial_nodes':Nr,'axial_nodes':Nz,
 'reconstruction_max_complex_vector_error_at_257_angles':max_err,
 'max_parseval_deficiency_on_64_r_nodes':loss,
 'weighted_source_tail_numerical_diagnostic':np.sqrt(weighted_tail_squared),
 'note':'All evaluated arrays are incident-source modes c=i sqrt(w) E_inc, NOT Maxwell scattering solution.'
}
(DIR/'R63_SOURCE_MODE_NUMERICAL_DIAGNOSTIC.json').write_text(json.dumps(info,indent=2)+'\n')
print(json.dumps(info,indent=2))

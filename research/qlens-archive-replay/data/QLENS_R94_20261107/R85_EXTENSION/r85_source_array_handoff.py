#!/usr/bin/env python3
"""Executed INPUT-only 26-mode Fourier data for the unchanged R84 Maxwell model.
This does NOT solve the self-consistent outgoing Maxwell volume equation.
"""
from pathlib import Path
import numpy as np
import scipy.special as sp
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
import json, hashlib

HERE=Path(__file__).resolve().parent
A=1/40
L=1/100
C0=299792458.0
K=2*np.pi*30e9/C0
B=0.3*K*A/2
M=np.arange(-12,14,dtype=int)
assert len(M)==26
xr,wr=leggauss(64)
x=(xr+1)/2
r=A*np.sqrt(x)
zx,wz=leggauss(40)
z=(L/2)*zx
kz=K*np.sqrt(91)/10
phase_z=np.exp(1j*kz*z)
w=(50/3)*x
coeffs=np.empty((len(M),len(x),len(z),2),dtype=np.complex128)
for j,m in enumerate(M):
    zarg=2*B*np.sqrt(x)
    jm=sp.jv(m-1,zarg)
    jp=sp.jv(m+1,zarg)
    # e_y=sin(phi)e_r+cos(phi)e_phi, exp(i*kappa cos(phi)) Jacobi-Anger.
    fr=(1j)**(int(m)-2)*(jm+jp)/2
    fp=(1j)**(int(m)-1)*(jm-jp)/2
    coeffs[j,:,:,0]=fr[:,None]*phase_z[None,:]
    coeffs[j,:,:,1]=fp[:,None]*phase_z[None,:]
source=1j*np.sqrt(w)[None,:,None,None]*coeffs
np.savez_compressed(HERE/'R85_EXECUTED_26MODE_INCIDENT_SOURCE.npz',
  m_orders=M,x_gl64=x,r_m=r,z_gl40_m=z,
  legendre_weights_x=wr/2,legendre_weights_z=wz,
  incident_E_cylindrical_modes=coeffs,weighted_rhs_c_modes=source,
  c0=C0,k=K,b=B,radius=A,height=L)
# Independent reconstruction against original incident field at 37 angles,
# 64 radial GL nodes and 4 arbitrary axial locations.
phi=2*np.pi*(np.arange(97)+0.375)/97
rad=np.array([0.001,0.005,0.0125,0.019,0.0249])
zz=np.array([-0.004,0,0.003])
maxerr=0.
for rr in rad:
    zarg=0.3*K*rr
    for z0 in zz:
        fmode=np.empty((len(M),2),complex)
        for j,m in enumerate(M):
            jm,jp=sp.jv(int(m)-1,zarg),sp.jv(int(m)+1,zarg)
            fmode[j,0]=(1j)**(int(m)-2)*(jm+jp)/2*np.exp(1j*kz*z0)
            fmode[j,1]=(1j)**(int(m)-1)*(jm-jp)/2*np.exp(1j*kz*z0)
        Erec=np.exp(1j*phi[:,None]*M[None,:])@fmode
        Edirect=np.exp(1j*(zarg*np.cos(phi)+kz*z0))[:,None]*np.stack([np.sin(phi),np.cos(phi)],axis=1)
        maxerr=max(maxerr,float(np.max(np.linalg.norm(Erec-Edirect,axis=1))))
# Original exact physical source Fourier tail: using analytic Jacobi-Anger m-spectrum.
def order_energy(m,xi):
    t=2*B*np.sqrt(xi)
    return xi*(sp.jv(m-1,t)**2+sp.jv(m+1,t)**2)
energies={m:quad(lambda xx:order_energy(m,xx),0.,1.,epsabs=1e-14)[0] for m in range(-40,41)}
tail26=sum(v for m,v in energies.items() if m not in M)
tail25=sum(v for m,v in energies.items() if abs(m)>12)
# double check GL quadrature directly with stored coefficients (discrete algebra)
retained=float(np.sum((wr/2)[None,:]*x[None,:]*2 * np.sum(np.abs(coeffs[:,:,:,0])**2+np.abs(coeffs[:,:,:,1])**2,axis=2)/len(z), axis=(0,1)))
# Note z E amplitude independent of z, source energy total (normalization by C) = 2∫x sum |Ecoeff|² dx.
sum_proper=float(sum(energies[m] for m in M))
assert abs(retained-sum_proper)<1e-12, (retained,sum_proper)
assert tail26<(1.1570e-5)**2,tail26
out={
  'date_KST':'2026-11-06','version':'R85',
  'data_file':'R85_EXECUTED_26MODE_INCIDENT_SOURCE.npz',
  'scope':'Executed incident-input and weighted-source Fourier arrays ONLY; NOT a computed self-consistent Maxwell scattered field',
  'shape':'[26 angular orders,64 Gauss-Legendre radial nodes,40 Gauss-Legendre axial nodes,2 cylindrical components]',
  'mode_set':M.tolist(),
  'radius_m':A,'height_m':L,'frequency_Hz':30e9,
  'max_original_incident_reconstruction_error_on_15_points_times_97_angles_V_per_m':maxerr,
  'independent_source_26mode_tail_norm_V_per_m':float(np.sqrt(tail26)),
  'independent_source_25mode_symmetric_tail_norm_V_per_m':float(np.sqrt(tail25)),
  'discrete_retained_normalized_source_energy':retained,
  'independent_quad_retained_normalized_source_energy':sum_proper,
  'input_array_sha256':hashlib.sha256((HERE/'R85_EXECUTED_26MODE_INCIDENT_SOURCE.npz').read_bytes()).hexdigest(),
  'certified_finite_residual_of_computed_self_consistent_field':False,
}
(HERE/'R85_SOURCE_HANDOFF_DIAGNOSTIC.json').write_text(json.dumps(out,indent=2)+'\n')
print('SOURCE ARRAY CONSTRUCTION: EXECUTED')
print('max direct incident reconstruction error on 1455 test points:',maxerr)
print('independent 26-mode incident residual norm',np.sqrt(tail26))
print('25-mode symmetric source tail',np.sqrt(tail25))
print('retained quadrature energy',retained,' vs analytic',sum_proper)
print('not a Maxwell scattering solution')

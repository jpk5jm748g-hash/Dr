#!/usr/bin/env python3
"""R97-style full 26-mode radiative Maxwell Fourier term, numerical only.
Analytic azimuthal Fourier-Bessel reduction with explicit Cartesian basis
conversion; radial and axial Gaussian quadrature plus directions on S^2.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,hashlib,json,time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jv
HERE=Path(__file__).resolve().parent
ROOT=Path(os.environ.get('QLENS_R102_ROOT',HERE.parent.parent))/'QLENS_R94_20261107'
DATA_DIR=Path(os.environ.get('QLENS_R102_RESULTS',HERE.parent/'results'))
sys.path.insert(0,str(ROOT/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,K
SRC=DATA_DIR/'R102_R95_5500_DISCRETE_CHEB_26MODE_20x16_RECREATED.npz'
OUT=DATA_DIR/'R102_R97_R95_RECREATED_RADIATIVE_NUMERICAL_AUDIT.json'
NALL=np.arange(-13,15)

def make_polarization(p,q,array):
    data=p.volume_sources(q)
    pb=data['PB'];weights=data['measure'];r=data['r'];z=data['z']
    modes=np.arange(-12,14)
    P=np.empty((26,3,len(r)),complex)
    for k,field in enumerate(('E_r','E_phi','E_z')):
        P[:,k,:]=array[field].reshape(26,p.n)@pb.T
    return P,weights,r,z,modes

def quad(q,n_sphere,n_phi,p,arr):
    P,weights,r,z,modes=make_polarization(p,q,arr)
    ul,wu=leggauss(n_sphere)
    phi_s=(np.arange(n_phi)+0.5)*(2*np.pi/n_phi)
    Ef=np.exp(1j*NALL[:,None]*phi_s[None,:])
    power=0.
    for u,w in zip(ul,wu):
        phase=np.exp(-1j*K*z*u)
        rho=K*r*np.sqrt(1-u*u)
        Bs=np.stack([jv(int(n),rho) for n in NALL])
        calc=np.einsum('mcr,nr->mcn',P*(weights*phase)[None,None,:],Bs,optimize=True)
        amp=calc*(2*np.pi*np.power(-1j,NALL))[None,None,:]
        coeff=np.zeros((len(NALL),3),complex)
        for im,m in enumerate(modes):
            ip=int(m+1-NALL[0]);it=int(m-NALL[0]);iq=int(m-1-NALL[0])
            Rp=amp[im,0,ip];Rm=amp[im,0,iq]
            Pp=amp[im,1,ip];Pm=amp[im,1,iq]
            coeff[ip,0]+=0.5*Rp+0.5j*Pp
            coeff[ip,1]+=-0.5j*Rp+0.5*Pp
            coeff[iq,0]+=0.5*Rm-0.5j*Pm
            coeff[iq,1]+=0.5j*Rm+0.5*Pm
            coeff[it,2]+=amp[im,2,it]
        F=coeff.T@Ef
        ss=np.stack((np.sqrt(1-u*u)*np.cos(phi_s),np.sqrt(1-u*u)*np.sin(phi_s),np.full(n_phi,u)))
        trans=F-ss*np.sum(ss*F,axis=0)[None,:]
        power+=float(w)*float(np.sum(abs(trans)**2))*(2*np.pi/n_phi)
    return (K**3/(16*np.pi**2))*power

def bessel_consistency():
    m=2;r=0.0123;u=0.4;ph=0.7;M=1024
    x=(np.arange(M)+0.5)*2*np.pi/M
    val=(2*np.pi/M)*np.sum(np.exp(1j*m*x-1j*K*r*np.sqrt(1-u*u)*np.cos(x-ph)))
    expval=2*np.pi*(-1j)**m*jv(m,K*r*np.sqrt(1-u*u))*np.exp(1j*m*ph)
    return float(abs(val-expval))

def main():
    t=time.monotonic();arr=np.load(SRC,allow_pickle=False);p=Problem(20,16)
    err=bessel_consistency()
    vals=[]
    for q,ns,nphi in [(3,16,48),(4,24,64)]:
        value=quad(q,ns,nphi,p,arr)
        print('radiative quadratic scalar',q,ns,nphi,value,flush=True)
        vals.append({'volume_gauss_per_axis':q,'sphere_gauss_cos_theta':ns,'sphere_azimuth_nodes':nphi,
                     'radiative_quadratic_numeric':value})
    assert err<1e-12
    report={'R101_numerical':True,'original_R97_reproduction':False,'source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),
      'formula':'Im<P,V P> = (k^3/16pi^2) integral_(S2) |(I-ss^T)Phat(kss)|^2 dOmega',
      'Fourier_Bessel_cartesian_direct_1024phi_comparison_abs':err,
      'quadrature_results':vals,'abs_difference_between_quadrature_results_not_error_bound':abs(vals[1]['radiative_quadratic_numeric']-vals[0]['radiative_quadratic_numeric']),
      'exact_continuum_interval_error_enclosure':False,'global_maxwell_eta_upper_certified':False,
      'seconds':time.monotonic()-t}
    OUT.write_text(json.dumps(report,indent=2)+'\n')
    print('PASS numeric radiative full 26 mode q3/q4',report['seconds'],flush=True)
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Exactly decomposed 27-mode e_y polarized 30GHz vacuum incident field.
The individual harmonic coefficients satisfy both curl Maxwell equations,
up to the explicitly shown arbitrary precision arithmetic error. This script
DOES NOT solve the plasma's multiple-scattering boundary-value problem.
"""
from pathlib import Path
import mpmath as mp
import numpy as np
import json
ROOT=Path(__file__).resolve().parent
mp.mp.dps=65
k0=2*mp.pi*mp.mpf(30_000_000_000)/mp.mpf(299792458)
kt=mp.mpf('0.30')*k0
kz=mp.sqrt(k0*k0-kt*kt)
alpha=kt/k0;gamma=kz/k0
im=mp.mpc(0,1)
max_abs=mp.mpf(0)
results=[]
for m in range(-13,14):
    for r in [mp.mpf('.001'),mp.mpf('.007'),mp.mpf('.014'),mp.mpf('.025')]:
        x=kt*r
        J=lambda n: mp.besselj(n,x)
        Jp=(J(m-1)-J(m+1))/2
        Jpp=(J(m-2)-2*J(m)+J(m+2))/4
        f=im**m
        Er=-f*m*J(m)/x
        Ef=f/im*Jp
        Ez=mp.mpc(0)
        hr=-gamma*Ef
        hf=gamma*Er
        hz=alpha*f*J(m)
        dEr=-f*m*kt*(x*Jp-J(m))/x**2
        dEf=f/im*kt*Jpp
        dhf=gamma*dEr
        dhz=alpha*f*kt*Jp
        curlEr=-im*kz*Ef
        curlEf=im*kz*Er
        curlEz=Ef/r+dEf-im*m*Er/r
        curlhr=im*m*hz/r-im*kz*hf
        curlhf=im*kz*hr-dhz
        curlhz=hf/r+dhf-im*m*hr/r
        residuals=[curlEr-im*k0*hr,curlEf-im*k0*hf,curlEz-im*k0*hz,
                   curlhr+im*k0*Er,curlhf+im*k0*Ef,curlhz+im*k0*Ez]
        err=max(abs(v) for v in residuals)
        max_abs=max(max_abs,err)
        assert err<mp.mpf('1e-55'),(m,r,err)
        if m in [0,1,13] and r in [mp.mpf('.001'),mp.mpf('.025')]:
            results.append({'m':m,'r_m':str(r),'maximum_curl_residual_normalized':mp.nstr(err,15)})
assert len(results)==6
# Independent direct angular quadrature via trapezoidal FFT at actual r=a.
x=float(kt)*.025
ph=np.arange(8192)*2*np.pi/8192
phase=np.exp(1j*x*np.cos(ph))
er=phase*np.sin(ph)
ef=phase*np.cos(ph)
fr=np.fft.fft(er)/len(er)
ff=np.fft.fft(ef)/len(ef)
from scipy.special import jv
fft_max=0
for m in range(-13,14):
    er_m=-(1j)**m*m*jv(m,x)/x
    ef_m=(1j)**(m-1)*(jv(m-1,x)-jv(m+1,x))/2
    fft_max=max(fft_max,abs(fr[m]-er_m),abs(ff[m]-ef_m))
assert fft_max<1e-12
out={
 'scope':'All 27 retained harmonic blocks have analytic VACUUM incident solutions; NO plasma multiple-scattering solve',
 'max_all_648_curl_component_residuals':mp.nstr(max_abs,28),
 'max_angular_fft_coefficient_difference':fft_max,
 'sample_curl_residuals':results,
 'source':'Exact cylindrical Bessel identities for E_y exp[i(kperp*x+kz*z)]',
 'kperp_a':mp.nstr(kt*mp.mpf('.025'),30),
 'n_modes':27
}
(ROOT/'R40_MODAL_MAXWELL_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))

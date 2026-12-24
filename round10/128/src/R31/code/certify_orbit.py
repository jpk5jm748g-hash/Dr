#!/usr/bin/env python3
"""Full channel refinement of the archived R27 interval ball. R30 Fourier
coefficients are proposals. Interval scalar/matrix residual; explicitly bounded
binary64 polynomial arithmetic (see proof)."""
from pathlib import Path
import json, math, numpy as np, mpmath as mp
from scipy.constants import physical_constants
ROOT=Path(__file__).resolve().parents[2]; O=ROOT/'R31/data'; iv=mp.iv; iv.dps=40; I=iv.mpf; Z=iv.mpc
r=json.load(open(ROOT/'R27/data/R27_single_carrier_certificate.json')); L0=np.load(ROOT/'R24/data/R24_model.npz')['LE']; n=48
ell=I(2.625e-11); delta=I(3e-14); M=I(r['M_H']); Lr=I(1e-9); Cj=I(60e-15); Cr=I(1/(1e-9*(2*np.pi*5e9)**2)); D1=I(.001); D2=I(r['D2_S']); w=I(2*np.pi*json.load(open(ROOT/'R25/data/R25_carrier_exact.json'))['carrier_frequency_Hz']); ph=I(float(physical_constants['mag. flux quantum'][0]/(2*np.pi))); jj=I(5e-6)/ph; force=I(r['drive_A']);
E=[[(I(float(L0[i,j]))+I(float(L0[j,i])))/2-(ell if i==j else 0) for j in range(n)] for i in range(n)]; assert all(sum(abs(x) for x in row)<delta for row in E)
up=lambda x:float(np.nextafter(float(x.b),np.inf)); cm=lambda x:Z(float(x.real),float(x.imag)); mx=lambda a:I(max(up(abs(x)) for x in a))
W0=np.loadtxt(ROOT/'R27/data/R27_weights.csv',delimiter=',',skiprows=1)[:,1]; W=lambda k:I(float(W0[k+64])) if abs(k)<=64 else I(1)
ref=np.loadtxt(ROOT/'R27/data/R27_reference_fourier.csv',delimiter=',',skiprows=1); J=8; raw=np.load(ROOT/'R30/data/R30_orbit.npz')['q'][64:65+J]; q=np.concatenate([raw[1:][::-1].conj(),raw]); q[J]=q[J].real
q0=[[cm(v) for v in row] for row in q]; alpha=sum(mx(row) for row in q0); assert alpha<I('.102'); distance=sum(W(k)*mx([x-cm(complex(ref[k+J,1],ref[k+J,2])) for x in q0[k+J]]) for k in range(-J,J+1)); assert distance<I(r['ball_radius'])
# Explicit componentwise convolution. In mixed Wiener norm, error of each
# convolution <= gamma_200 ||a|| ||b||, with <=17 products per coefficient.
# 10 recursive products plus Taylor scaling/addition have <=gamma_10000
# relative absolute-majorant error; 2e-12 dominates it at alpha<.102.
COS=np.zeros((20*J+1,n),complex); SIN=np.zeros_like(COS); p=np.ones((1,n),complex)
for k in range(1,11):
 new=np.zeros((len(p)+len(q)-1,n),complex)
 for j,row in enumerate(q):new[j:j+len(p)]+=p*row
 p=new; dest=SIN if k%2 else COS; sign=(-1)**((k-1)//2 if k%2 else k//2); dest[(10-k)*J:(10+k)*J+1]+=sign*p/math.factorial(k)
poly_error=I('2e-12'); B=I(r['max_weighted_gain_upper']); tail=I('.08'); rr=I(0)
for k in range(-10*J,10*J+1):
 c=[cm(x) for x in COS[k+10*J]]
 if abs(k)>64:rr+=tail*mx(c);continue
 u=I(k)*w; d1=Z(-u*u*Cj,u*D1); d2=Z(-u*u*Cr,u*D2); k2=1+Lr*d2; z=ell-M*M*d2/k2; a=1+d1*z; low=abs(a)-abs(d1)*delta; assert low>0
 g=jj*(abs(z)+delta)/low
 if abs(k)>J:rr+=W(k)*g*mx(c);continue
 v=q0[k+J]; x=[d1*t+jj*b for t,b in zip(v,c)]; ff=M/k2*force/(2*ph) if abs(k)==1 else Z(0)
 res=[v[i]+z*x[i]+sum(E[i][l]*x[l] for l in range(n))-ff for i in range(n)]
 rr+=W(k)*mx(res)/low
rem=iv.exp(alpha)*alpha**12/math.factorial(12); rr+=B*(rem+poly_error)
err=rr/(1-I(r['contraction_upper'])); assert distance+err<I(r['ball_radius']); sinerr=iv.exp(alpha+err)*err+iv.exp(alpha)*alpha**11/math.factorial(11)+poly_error
old=SIN.copy(); SIN[:10*J]=SIN[10*J+1:][::-1].conj(); SIN[10*J]=SIN[10*J].real
sinerr+=sum(mx([cm(x)-cm(y) for x,y in zip(a,b)]) for a,b in zip(old,SIN))
np.savez_compressed(O/'R31_refined_orbit.npz',q=q,ns=np.arange(-J,J+1),negative_sine=-SIN,sine_ns=np.arange(-10*J,10*J+1))
result={'scope':'R27 certified exact 48-loop classical orbit; interval a-posteriori residual of full physical-channel polynomial','center_distance_upper':up(distance),'center_norm_upper':up(alpha),'weighted_residual_upper':up(rr),'weighted_orbit_error_upper':up(err),'sine_Wiener_error_upper':up(sinerr),'cosine_Taylor_tail_upper':up(rem),'polynomial_arithmetic_allowance':up(poly_error),'interval_decimal_digits':40,'J':J,'ph_Wb':float(ph.mid),'w_rad_s':float(w.mid),'M_H':float(M.mid),'D2_S':float(D2.mid),'drive_A':float(force.mid)}
(O/'R31_orbit_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

#!/usr/bin/env python3
"""Q-LENS R53: exact-binary-rational local trace certificate and Born consistency.

Requires sibling R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz and its Q12 file.
Only fixed archived input data are used. Does NOT certify continuum Maxwell solution.
"""
from pathlib import Path
import numpy as np, json, csv, math
from fractions import Fraction as Fr
from scipy.constants import c

OUT=Path(__file__).resolve().parent
R52=OUT.parent/'R52_EXTENSION'
if not R52.exists(): R52=Path('/mnt/data/qlens_r52_work')
assert (R52/'R52_OPEN_COLLOCATION_Q20.npz').exists(), 'Missing archived R52 data'

k=2*math.pi*30e9/c
a=0.025;L=0.010;beta=0.5;delta=0.03
s=np.array([0.3,0.0,math.sqrt(1-0.3**2)])
q20=np.load(R52/'R52_OPEN_COLLOCATION_Q20.npz')
pts=q20['points'];P=q20['polarization'];chi=q20['chi']
assert P.shape==(1264,3)
i,j=1109,1110
assert np.max(np.abs(pts[i]-[.01625,-.00125,-.00125]))<1e-12
assert np.max(np.abs(pts[j]-[.01625,-.00125,.00125]))<1e-12
assert abs(chi[i]-chi[j])==0

def qabs2_complex(z):
    return Fr(float(np.real(z)))**2+Fr(float(np.imag(z)))**2
num=qabs2_complex(P[i,0]-P[j,0])+qabs2_complex(P[i,1]-P[j,1])
den=4*qabs2_complex(chi[i])
assert num> Fr(7280,10000)**2*den, 'Lower bound 0.7280 not proven'
assert num< Fr(7281,10000)**2*den, 'Upper bound 0.7281 not proven'
trace_jump=math.sqrt(float(num/Fr(1,1)))/abs(chi[i])
lower=math.sqrt(float(num/den))

# Cell-centre Born approximation with exact cubic far-field form factor
z0=q20
h1=.0025
Pborn1=z0['chi']*np.exp(1j*k*(pts@s))
factor1=np.prod(np.sinc(k*s*h1/(2*math.pi)))
F1=k*k/(4*math.pi)*h1**3*factor1*np.sum(Pborn1*np.exp(-1j*k*(pts@s)))

# R52 refinement voxelization reconstructed from published script, without rerunning GMRES
h2=.00125; nx=math.ceil(2*a/h2); nz=math.ceil(L/h2)
ax=(np.arange(nx)-(nx-1)/2)*h2; az=(np.arange(nz)-(nz-1)/2)*h2
X,Y,Z=np.meshgrid(ax,ax,az,indexing='ij')
rad2=X*X+Y*Y
chi2=np.where((rad2<a*a)&(np.abs(Z)<L/2), -beta*rad2/a**2/(1+1j*delta), 0j)
factor2=np.prod(np.sinc(k*s*h2/(2*math.pi)))
F2=k*k/(4*math.pi)*h2**3*factor2*chi2.sum()

# Analytical first Born at exact forward scattering: integral chi dV
Fexact= -k*k*beta*a*a*L/(8*(1+1j*delta))
from json import loads
fine=loads((R52/'R52_OUTGOING_REFINEMENT_H0.001250_Q16.json').read_text())
full_coarse=complex(-.11964583304365715,.06558941965078177)
full_fine=complex(*fine['far_y_V'])
old_dist=abs(full_coarse-full_fine)
corr_coarse=full_coarse+Fexact-F1
corr_fine=full_fine+Fexact-F2
new_dist=abs(corr_coarse-corr_fine)

# Gaussian continuous interpolant with true compactly supported analytic radial susceptibility
Ecent=P/chi[:,None]
sigma=h1

def gaussian_eval(x,with_hess=True):
    d=pts-x
    q=-np.einsum('ni,ni->n',d,d)/(2*sigma*sigma)
    w=np.exp(q-q.max())
    D=w.sum(); f=(w@Ecent)/D
    if not with_hess: return f
    grad_w=d/(sigma*sigma)
    Dd=np.einsum('n,na->a',w,grad_w)
    Nd=np.einsum('n,na,nj->aj',w,grad_w,Ecent)
    df=(Nd-f[None,:]*Dd[:,None])/D
    hess_w=grad_w[:,:,None]*grad_w[:,None,:]-np.eye(3)[None,:,:]/(sigma*sigma)
    Ddd=np.einsum('n,nab->ab',w,hess_w)
    Ndd=np.einsum('n,nab,nj->abj',w,hess_w,Ecent)
    ddf=(Ndd-f[None,None,:]*Ddd[:,:,None]-df[:,None,:]*Dd[None,:,None]-df[None,:,:]*Dd[:,None,None])/D
    curlcurl=np.array([sum(ddf[i,j,j] for j in range(3))-sum(ddf[j,j,i] for j in range(3)) for i in range(3)])
    chi_x=-beta*(x[0]*x[0]+x[1]*x[1])/(a*a*(1+1j*delta))
    rho=(curlcurl-k*k*(1+chi_x)*f)/(k*k)
    return f,rho,curlcurl

mid=(pts[i]+pts[j])/2
f0,rho0,_=gaussian_eval(mid)
r0norm=np.linalg.norm(rho0)
# finite-difference independent second derivative check
step=2.5e-6
ff=gaussian_eval(mid,False)
ddf=np.zeros((3,3,3),complex)
for aa in range(3):
 ea=np.eye(3)[aa]*step
 for bb in range(3):
  eb=np.eye(3)[bb]*step
  if aa==bb: ddf[aa,bb,:]=(gaussian_eval(mid+ea,False)-2*ff+gaussian_eval(mid-ea,False))/step**2
  else: ddf[aa,bb,:]=(gaussian_eval(mid+ea+eb,False)-gaussian_eval(mid+ea-eb,False)-gaussian_eval(mid-ea+eb,False)+gaussian_eval(mid-ea-eb,False))/(4*step**2)
cc_fd=np.array([sum(ddf[t,u,u] for u in range(3))-sum(ddf[u,u,t] for u in range(3)) for t in range(3)])
chimid=-beta*(mid[0]**2+mid[1]**2)/(a*a*(1+1j*delta))
rho_fd=(cc_fd-k*k*(1+chimid)*ff)/k**2

out={
 'title':'Q-LENS R53 exact-interface and analytic-first-Born audit',
 'time_kst':'2026-11-01',
 'source':'R52_OPEN_COLLOCATION_Q20.npz, R52_OUTGOING_REFINEMENT_H0.001250_Q16.json',
 'model':{'frequency_GHz':30,'radius_m':a,'length_m':L,'beta':beta,'collision_ratio':delta},
 'face':{'voxel_pair_indices':[i,j], 'centres_m':[pts[i].tolist(),pts[j].tolist()],
         'face_midpoint_m':mid.tolist(), 'normal':'z', 'chi_at_face_re_im':[chi[i].real,chi[i].imag],
         'polarization_tangential_jump_V_per_m':float(np.linalg.norm(P[i,:2]-P[j,:2])),
         'electric_tangential_trace_jump_V_per_m':trace_jump,
         'continuum_integral_residual_Linf_required_lower_V_per_m':lower,
         'lower_is_strictly_greater_than_0p7280_exact_binary_rational':True,
         'upper_is_strictly_less_than_0p7281_exact_binary_rational':True,
         'note':'This is a necessary lower bound for piecewise-constant extension of archived polarization, not for every smooth interpolant.'},
 'born':{'exact_complex_V':[Fexact.real,Fexact.imag],
         'h2p50mm_discrete_complex_V':[F1.real,F1.imag],
         'h1p25mm_discrete_complex_V':[F2.real,F2.imag],
         'h2p50mm_full_complex_V':[full_coarse.real,full_coarse.imag],
         'h1p25mm_full_complex_V':[full_fine.real,full_fine.imag],
         'h2p50mm_first_born_corrected_V':[corr_coarse.real,corr_coarse.imag],
         'h1p25mm_first_born_corrected_V':[corr_fine.real,corr_fine.imag],
         'intergrid_original_difference_V':old_dist,
         'intergrid_corrected_difference_V':new_dist,
         'reduction_percent':100*(1-new_dist/old_dist),
         'claim':'First-Born derivative of corrected discrete scattering equals exact continuum derivative at contrast lambda=0. No full-scattering error certificate.'},
 'gaussian_interpolant':{'sigma_m':sigma,'interface_field_re_im':[[float(x.real),float(x.imag)] for x in f0],
     'normalized_pointwise_curl_residual_V_per_m':r0norm,
     'normalized_pointwise_curl_residual_re_im':[[float(x.real),float(x.imag)] for x in rho0],
     'independent_fd_step_m':step,
     'analytic_vs_fd_normalized_curl_residual_difference_V_per_m':float(np.linalg.norm(rho0-rho_fd)),
     'note':'Gaussian interpolation exactly removes artificial tangential trace jumps but fails the local Maxwell curl equation at this point.'}
}
(OUT/'R53_CERTIFICATE.json').write_text(json.dumps(out,ensure_ascii=False,indent=2))
with (OUT/'R53_BORN_AND_GRID.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['h_mm','model','re_V','im_V']);
 for h,full,born,cor in [(2.5,full_coarse,F1,corr_coarse),(1.25,full_fine,F2,corr_fine)]:
  for typ,v in [('full_discrete',full),('first_born_discrete',born),('first_born_corrected',cor)]:w.writerow([h,typ,format(v.real,'.17g'),format(v.imag,'.17g')])
print(json.dumps({'jump_lower':lower, 'born':out['born'], 'gaussian_curl_residual':r0norm, 'fd_crosscheck':out['gaussian_interpolant']['analytic_vs_fd_normalized_curl_residual_difference_V_per_m']},indent=2))

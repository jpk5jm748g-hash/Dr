"""R43 hybrid-removed linear Norton study: curved m2 P2 eigenspace, curved surface
projection g,J,C, and frequency in one 16-state system, using archived 19-harmonic
open-loop current. NOT 3D Poisson, physical CMOS, thermomechanical Q, allbox nonlinear.
"""
import os,math,json
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from pathlib import Path
from scipy.linalg import eigvals
D=Path(__file__).resolve().parent.parent/'data'
c=np.load(D/'r43_curved_p2_12port.npz');Z=np.load(D/'r36_zonotope_gaussian_coeffs.npz');arr=np.load(D/'r43_mode_alignment_O.npy');M=np.load(D/'r36_exact_patch_moments.npz');
L=json.loads((D/'r43_curved_bernstein.json').read_text())['selected_L'];mroot=float(c['massroot']);qscale=float(M['qscale']); V=c['VB'];C=c['C'];G=1/c['R'];g=c['g']@arr;J=np.einsum('ai,jab,bk->jik',arr,c['J'],arr);wcur=2*np.pi*c['frequency_Hz']; QTED=float(json.loads((D/'r43_curved_TED_q5.json').read_text())['rows'][0]['Q_TED'])
I=Z['norton_current_fourier'][:20]*(8.35/8.6);ncur=len(I)-1
O2=arr.T@np.diag(wcur**2)@arr;Gamma=arr.T@np.diag(wcur/QTED)@arr
B=(V[:,None]*g).T
K=O2-.5*np.einsum('j,jab->ab',V**2,J)

def cfs(fd):
 w=2*np.pi*fd;sc=np.r_[np.repeat(qscale,2),np.repeat(w*qscale,2),np.repeat(.42,12)]
 A=np.zeros((16,16));A[:2,2:4]=np.eye(2);A[2:4,:2]=-K;A[2:4,2:4]=-Gamma;A[2:4,4:]=B;A[4:,2:4]=-B.T/C[:,None];A[4:,4:]=-np.diag(G/C)
 A=A*sc[None,:]/sc[:,None]/w
 h=np.zeros((len(I),16),complex);h[0,2:4]=.5*np.einsum('j,ja->a',V**2,g)/w/sc[2:4];h[:,4:]=I/(C[None,:]*w*sc[None,4:]);cc=np.array([np.linalg.solve(1j*k*np.eye(16)-A,h[k]) for k in range(len(I))]);return cc,A

def cert(fd):
 coeff,A=cfs(fd);q=coeff[:,:2]*qscale;z=coeff[:,4:]*.42
 wall=L*1e9*(np.linalg.norm(q[0])+2*np.sum(np.linalg.norm(q[1:],axis=1)))
 zz=float(np.max(abs(z[0])+2*np.sum(abs(z[1:]),axis=0)))
 zseq=np.concatenate([np.conjugate(z[1:][::-1]),z],axis=0)
 ffs=np.zeros((4*ncur+1,2),complex)
 for j in range(12):
  terms=np.zeros(4*ncur+1,complex)
  terms[ncur:3*ncur+1]+=V[j]*zseq[:,j]
  terms+=.5*np.convolve(zseq[:,j],zseq[:,j])
  ffs+=terms[:,None]*g[j]
 ffs*=mroot*1e6
 radial=np.zeros(len(ffs)+2,complex)
 radial[2:]+= .5*ffs[:,0]+ffs[:,1]/(2j)
 radial[:-2]+= .5*ffs[:,0]-ffs[:,1]/(2j)
 cen=len(radial)//2
 # finite Fourier grid plus global phase-Lipschitz bound, avoiding grossly
 # overconservative coefficient absolute sums for correlated 12-port voltages.
 Ngrid=4096;th=2*np.pi*np.arange(Ngrid)/Ngrid
 Phi=np.exp(1j*np.outer(th,np.arange(1,ncur+1)))
 qreal=q[0].real+2*np.real(Phi@q[1:]);zreal=z[0].real+2*np.real(Phi@z[1:])
 wall_grid=L*1e9*(np.max(np.linalg.norm(qreal,axis=1))+2*np.sum(np.arange(1,ncur+1)*np.linalg.norm(q[1:],axis=1))*np.pi/Ngrid)
 volt_grid=float(np.max(abs(zreal))+2*np.max(np.sum(np.arange(1,ncur+1)[:,None]*abs(z[1:]),axis=0))*np.pi/Ngrid)
 force_min=radial[cen].real-2*np.sum(abs(radial[cen+1:]))
 force_max=radial[cen].real+2*np.sum(abs(radial[cen+1:]))
 force_max2=float(radial[cen].real)
 return {'drive_Hz':fd,'wall_Fourier_l1_upper_nm':float(wall),'terminal_Fourier_l1_upper_V':zz,'radial_force_Fourier_l1_lower_uN':float(force_min),'radial_force_Fourier_l1_upper_uN':float(force_max),'radial_mean_uN':force_max2,'wall_grid_derivative_upper_nm':float(wall_grid),'terminal_grid_derivative_upper_V':float(volt_grid),'condition_allphase': bool(wall_grid<35 and volt_grid<.42 and force_min>8.02024),'dc_norm_nm':float(L*np.linalg.norm(q[0])*1e9),'max_fourier_q_nm':float(2*L*np.sum(np.linalg.norm(q[1:],axis=1))*1e9),'radial_fourier_coeff_symmetry_error':float(np.max(abs(radial[:cen]-np.conjugate(radial[cen+1:][::-1]))))}

if __name__=='__main__':
 result={'scope':'Curved P2 m2 new eigenvectors + curved surface metric / piecewise affine electrode angle clipping, all reused circuit component scalars and TED Q; exact finite Fourier l1 all-phase bounds. NOT 3D Poisson, uncertain Q or physical approval.','relative_ring_mode_error_after_O':float(json.loads((D/'r43_mode_alignment.json').read_text())['relative_ring_residual']) if (D/'r43_mode_alignment.json').exists() else None,'tests':[]}
 fdref=float(json.loads((D/'r42_curved_frequency_retune.json').read_text())['retune_formula_Hz']);
 for fd in [67700,fdref,fdref-10,fdref+10]:result['tests'].append(cert(fd))
 scan=[cert(float(fd)) for fd in np.arange(67560,67760.01,2.0)];passed=[t for t in scan if t['condition_allphase']]
 result['grid']={'n':len(scan),'passed_count':len(passed),'pass_lower_Hz':min(t['drive_Hz'] for t in passed) if passed else None,'pass_upper_Hz':max(t['drive_Hz'] for t in passed) if passed else None,'best_radial_lower_uN':max(t['radial_force_Fourier_l1_lower_uN'] for t in scan),'best_radial_drive_Hz':max(scan,key=lambda t:t['radial_force_Fourier_l1_lower_uN'])['drive_Hz']}
 Ac=np.zeros((16,16));Ac[:2,2:4]=np.eye(2);Ac[2:4,:2]=-K;Ac[2:4,2:4]=-Gamma;Ac[2:4,4:]=B;Ac[4:,2:4]=-B.T/C[:,None];Ac[4:,4:]=-np.diag(G/C)
 eig=eigvals(Ac);result['nominal_loaded_pole_Q_assuming_inherited_TED_Q']=sorted([float(l.imag/(-2*l.real)) for l in eig if l.imag>200000]);result['physical_current_max_nA_19harmonic']=float(np.max(abs(I[0])+2*np.sum(abs(I[1:]),axis=0))*1e9)
 (D/'r43_curved_compatible_drive.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))

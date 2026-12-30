#!/usr/bin/env python3
"""Q-LENS R48: eight sign-phase T^3 settings identify total science-port U(4) transfer up to global phase.
Uses the actual archived 28-port transfer, R47 Gaussian amplitude vector, ideal R47 J and S fixture.
No as-built transfer or actual count data is claimed.
"""
import csv,itertools,json
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parent
SOURCE=next(d for d in [R.parent,R.parent/'QLENS_R47_20261101',R/'QLENS_R47_20261101'] if (d/'R28_PRESERVED/data/R28_28_PORT_TRANSFER.csv').exists())
ROWS=list(csv.DictReader(open(SOURCE/'R28_PRESERVED/data/R28_28_PORT_TRANSFER.csv')))
C=np.array([[complex(float(r[f'a{j}_re']),float(r[f'a{j}_im'])) for j in range(1,5)] for r in ROWS],complex)
B=[]
for i in range(4):
 b=np.zeros((4,4),complex);b[i,i]=1;B.append(b)
for i in range(4):
 for j in range(i+1,4):
  b=np.zeros((4,4),complex);b[i,j]=b[j,i]=1/np.sqrt(2);B.append(b)
for i in range(4):
 for j in range(i+1,4):
  b=np.zeros((4,4),complex);b[i,j]=1j/np.sqrt(2);b[j,i]=-1j/np.sqrt(2);B.append(b)
A=np.array([[np.vdot(c,K@c).real for K in B] for c in C]);assert np.linalg.matrix_rank(A)==16

def tomo_cov(y):
 g=np.outer(y.conj(),y)
 q=np.array([np.vdot(c,g@c).real for c in C])
 coords=np.linalg.lstsq(A,q,rcond=None)[0]
 return (sum(t*K for t,K in zip(coords,B))).T # C_out = G_out^T

def reconstruct(W,amp):
  pro=[]
  for s in itertools.product([0,1],repeat=3):
    signs=np.array([(-1)**bit for bit in s]+[1])
    pro.append((s,tomo_cov(W@(amp*signs))))
  M=[]
  for i in range(3):
     M.append(sum(((-1)**s[i])*p for s,p in pro)/8)
  # exact projector from Walsh coefficients
  p4=.5*(sum(m@m/abs(amp[i]*np.conj(amp[3]))**2 for i,m in enumerate(M))-np.eye(4))
  eigenvals,vec=np.linalg.eigh(p4)
  w4=vec[:,-1]
  Wrec=np.column_stack([M[i]@w4/(amp[i]*np.conj(amp[3])) for i in range(3)]+[w4])
  phase=np.vdot(W[:,3],Wrec[:,3]);Wrec*=np.conj(phase)/abs(phase)
  return {'W_error_phase_aligned_Frobenius':float(np.linalg.norm(Wrec-W,'fro')),
          'projector_error_operator':float(np.linalg.norm(p4-np.outer(W[:,3],W[:,3].conj()),2)),
          'projector_eigenvalues':[float(x) for x in eigenvals],
          'weakest_Walsh_cross_coefficient':float(min(abs(amp[:3]*np.conj(amp[3])))),
          'max_tomography_covariance_error':float(max(np.linalg.norm(p-np.outer(W@(amp*np.array([(-1)**v for v in s]+[1])),(W@(amp*np.array([(-1)**v for v in s]+[1]))).conj()),'fro') for s,p in pro))}

j=np.arange(4);g=np.exp(-(j-1.5)**2/(2*1.10**2))*np.exp(1j*(.27*j));g/=np.linalg.norm(g)
J=np.zeros((4,4),complex)
for t in (0,2):J[t,t+1]=1;J[t+1,t]=1
ang=.23;p=.13;c=np.cos(ang);s=np.sin(ang)
S=np.zeros((4,4),complex)
S[0,0]=c;S[0,2]=s;S[2,0]=-s;S[2,2]=c
S[1,1]=c;S[1,3]=s;S[3,1]=-s;S[3,3]=c
S*=np.exp(1j*p)
W=S@J@np.diag(np.exp(1j*np.array([.20,-.17,.31,0.])))
res=reconstruct(W,g)
rng=np.random.default_rng(20261101)
random_err=[]
for _ in range(32):
 Q,_=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))
 random_err.append(reconstruct(Q,g)['W_error_phase_aligned_Frobenius'])
res['random_unitary_32_max_error']=float(max(random_err))
res['analyzer_singular_min']=float(np.linalg.svd(A,compute_uv=False)[-1])
res['number_known_probes']=8
res['one_probe_state']='fixed four-mode Gaussian amplitudes with all nonzero entries and T^3 phases in {0,pi}^3'
res['physical_loop_calibration_measured']=False
res['what_is_identified']='Composite U(4) science-port transfer up to global phase; not J and S separately'
(R/'R48_WALSH_PHASE_CALIBRATION_CERTIFICATE.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))

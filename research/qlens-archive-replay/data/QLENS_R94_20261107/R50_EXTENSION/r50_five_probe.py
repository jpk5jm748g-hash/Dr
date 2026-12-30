#!/usr/bin/env python3
"""Q-LENS R50: constructive 5-probe phase synchronization of invertible lossy Jones transfer.
Uses original R28 28-port observation matrix (pure state tomo) and independent random invertible W.
"""
from pathlib import Path
import numpy as np, csv, json
P=Path(__file__).resolve().parent
BASE=P.parent if (P.parent/'R28_PRESERVED/data/R28_28_PORT_TRANSFER.csv').exists() else P/'QLENS_R48_20261101'
rows=list(csv.DictReader(open(BASE/'R28_PRESERVED/data/R28_28_PORT_TRANSFER.csv')))
C=np.array([[complex(float(r[f'a{j}_re']),float(r[f'a{j}_im'])) for j in range(1,5)] for r in rows],complex)
assert C.shape==(28,4)
B=[]
for i in range(4):
 b=np.zeros((4,4),complex);b[i,i]=1;B.append(b)
for i in range(4):
 for j in range(i+1,4):
  b=np.zeros((4,4),complex);b[i,j]=b[j,i]=1/np.sqrt(2);B.append(b)
for i in range(4):
 for j in range(i+1,4):
  b=np.zeros((4,4),complex);b[i,j]=1j/np.sqrt(2);b[j,i]=-1j/np.sqrt(2);B.append(b)
A=np.array([[np.vdot(c,b@c).real for b in B] for c in C]);s=np.linalg.svd(A,compute_uv=False)
assert np.linalg.matrix_rank(A)==16
Ainv=np.linalg.pinv(A)
def tomo(y):
    H=y[:,None]@y.conj()[None,:]
    v=np.array([np.trace(b@H).real for b in B]); counts=A@v
    vrec=Ainv@counts
    Hrec=sum(vk*b for vk,b in zip(vrec,B))
    e,vec=np.linalg.eigh(Hrec)
    assert e[-1]>0
    return np.sqrt(e[-1])*vec[:,-1]

def rand_U(rng,n=4):
 v=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
 q,r=np.linalg.qr(v);d=np.diag(r);return q@(np.diag(d/np.abs(d)))

amp=np.exp(-(np.arange(4)-1.5)**2/(2*1.1**2))*np.exp(.27j*np.arange(4));amp/=np.linalg.norm(amp)
D=np.array([[1,1,1,1],[-1,1,1,1],[1,-1,1,1],[1,1,-1,1],[-1,-1,-1,1]],float).T
X=amp[:,None]*D
Xfirst=X[:,:4]; coef=np.array([-2,1,1,1],complex)
assert np.linalg.norm(X@np.r_[coef, -1])<1e-14
errors=[]; min_ranks=[]
for seed in range(120):
 rng=np.random.default_rng(seed+20261101)
 W=rand_U(rng)@np.diag([.21,.39,.65,.94])@rand_U(rng)
 Y=np.column_stack([tomo(W@X[:,j]) for j in range(5)])
 Ybasis=Y[:,:4]
 d=np.linalg.solve(Ybasis,Y[:,4])/coef
 d=d/np.abs(d)
 What=(Ybasis@np.diag(d))@np.linalg.inv(Xfirst)
 phase=np.vdot(What,W);phase/=abs(phase)
 # minimum over global phase gamma of ||gamma * What - W||: gamma=vdot(What,W)/|...|
 errors.append(float(np.linalg.norm(phase*What-W,'fro')/np.linalg.norm(W,'fro')))
 min_ranks.append(float(np.min(np.linalg.svd(W,compute_uv=False))))
res={'source':'original R28 28-port CSV','n_trials':len(errors),
     'min_singular_of_analyzer':float(s[-1]),'max_relative_reconstruction_error':max(errors),
     'median_relative_reconstruction_error':float(np.median(errors)),
     'probes':D.T.astype(int).tolist(),
     'min_singular_input_over_tests':min(min_ranks),
     'assumptions':'noise-free rank-one output, invertible unknown static Jones W, all four input amplitudes nonzero, same W for five probes, calibrated 28-port analyzer',
     'physical_transfer_measured':False}
(P/'R50_FIVE_PROBE_CERT.json').write_text(json.dumps(res,indent=2)+'\n')
print(res)
assert max(errors)<1e-12

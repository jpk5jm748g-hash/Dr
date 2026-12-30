"""Integer Pauli-MUB verification of a new ideal 20-port 4-mode analyzer.
Synthetic shots only, not calibrated hardware data."""
import numpy as np
from fractions import Fraction as F
from pathlib import Path
import json,itertools
OUT=Path(__file__).resolve().parents[1]/'results'
I=np.eye(2,dtype=complex);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1.,-1.]).astype(complex)
p={a+b:np.kron(A,B) for a,A in zip('IXYZ',[I,X,Y,Z]) for b,B in zip('IXYZ',[I,X,Y,Z])};Id=p['II'];keys=['II']+[k for k in p if k!='II'];pairs=[('ZI','IZ'),('XI','IX'),('YI','IY'),('XY','YZ'),('XZ','YX')]
# Exact Gaussian integer arrays: 4P=(I+aA)(I+bB), all intermediates small integers, exactly represented in binary64.
Q=[];classes=[]
for u,v in pairs:
 A,B=p[u],p[v];assert np.array_equal(A@B,B@A)
 prod=A@B;w=next(k for k in keys if np.array_equal(p[k],prod) or np.array_equal(-p[k],prod));classes.append([u,v,w]);
 for a,b in itertools.product((1,-1),repeat=2):
  q=(Id+a*A)@(Id+b*B)
  assert np.array_equal(q,q.conj().T) and np.array_equal(q@q,4*q) and np.trace(q)==4
  Q.append(q)
assert len(set(sum(classes,[])))==15
Q=np.array(Q);assert np.array_equal(Q.sum(axis=0),20*Id)
for i in range(20):
 for j in range(20):
  tr=np.trace(Q[i]@Q[j]);assert tr==(16 if i==j else (0 if i//4==j//4 else 4))
# A entries in HS basis P_j/2 equal trace((Q_i/20)(P_j/2)) = N_ij/40.
N=np.array([[round(np.trace(q@p[k]).real) for k in keys] for q in Q],dtype=np.int64)
assert np.array_equal(N.T@N,np.diag([320]+[64]*15))
# Row norm 1/sqrt(5), epsilon=0.005. prove sigma_pert>0.1798 with rational upper square roots.
e=F(1,200);assert F('4.473')**2>20 and F('0.448')**2>F(1,5)
cap=F('0.1798');assert F(1,5)-F('4.473')*(2*F('0.448')*e+e*e)>cap
# Exact synthetic shot estimator and its risk for normalized state.
P=Q/4;B=Q/20
v=np.array([1,2j,1-1j,-.5],complex);v/=np.linalg.norm(v);rho=.75*np.outer(v,v.conj())+.25*Id/4
probs=np.array([np.trace(b@rho).real for b in B]);assert abs(probs.sum()-1)<1e-14 and probs.min()>=0
assert np.max(abs(5*np.einsum('i,ijk->jk',probs,P)-Id-rho))<1e-14
shots=1_200_000; rng=np.random.default_rng(107); counts=rng.multinomial(shots,probs);hat=5*np.einsum('i,ijk->jk',counts/shots,P)-Id
mse=(19-np.trace(rho@rho).real)/shots
assert F(75,4*shots)<F('0.003953')**2
# Explicit passive isometry: row vectors from projectors. Q_jj is real nonnegative.
C=[]
for proj in P:
 j=int(np.argmax(proj.diagonal().real)); col=proj[:,j]/np.sqrt(proj[j,j].real);C.append(col.conj()/np.sqrt(5))
C=np.array(C);err=float(np.linalg.norm(C.conj().T@C-Id));assert err<1e-14
# For calibration, freeze ideal effects and isometry, not actual transfer matrix.
np.savez_compressed(OUT/'R107_20PORT_IDEAL_SYNTHETIC.npz',four_times_projectors=Q,pauli_basis=np.array([p[k] for k in keys]),integer_analyzer=N,ideal_isometry=C,synthetic_state=rho,synthetic_probabilities=probs,synthetic_counts=counts,synthetic_estimate=hat)
d={'scope':'Exact ideal analyzer and simulated fixed-N multinomial data. No real detector measurements.','classes':classes,'rows':20,'rank':16,'singular_values_squared_exact':['1/5']+['1/25']*15,'equal_trace_rank_one_20port_optimal_min_sigma':'1/5','row_error_cap':'1/200','perturbed_min_sigma_strict_lower':str(cap),'synthetic_shots':shots,'synthetic_state_purity':float(np.trace(rho@rho).real),'synthetic_HS_error':float(np.linalg.norm(hat-rho)),'exact_model_RMS':float(np.sqrt(mse)),'uniform_RMS_strict_upper':0.003953,'isometry_diagnostic_error':err}
(OUT/'R107_20PORT_CERTIFICATE.json').write_text(json.dumps(d,indent=2)+'\n');print(json.dumps(d,indent=2))

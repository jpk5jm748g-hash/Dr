#!/usr/bin/env python3
"""Construct a numerical lossless 28x28 unitary and explicit two-mode Givens factorization.
The output is an optical-mesh transfer specification, NOT a fabricated or calibrated layout.
"""
from pathlib import Path
import numpy as np, math, cmath, json, itertools, csv
from scipy.linalg import null_space
root=Path(__file__).parent
out=root/'data';out.mkdir(exist_ok=True)
C=[];port_labels=[]
for i in range(4):
 w=np.zeros(4,complex);w[i]=1/math.sqrt(7)
 C.append(w);port_labels.append(f'SINGLE_{i+1}')
for i,j in itertools.combinations(range(4),2):
 for th_idx in range(4):
  th=th_idx*math.pi/2
  w=np.zeros(4,complex);w[i]=1/math.sqrt(14);w[j]=np.exp(1j*th)/math.sqrt(14)
  C.append(w);port_labels.append(f'PAIR_{i+1}_{j+1}_PHASE_{th_idx}PI_OVER_2')
C=np.array(C)
U=np.column_stack([C,null_space(C.conj().T)])
N=28
R=U.copy();rots=[]
for j in range(N):
 for i in range(N-1,j,-1):
  a,b=R[i-1,j],R[i,j]
  h=np.hypot(abs(a),abs(b))
  if abs(b)<1e-13:continue
  G=np.array([[np.conj(a),np.conj(b)],[-b,a]],complex)/h
  R[i-1:i+1,:]=G@R[i-1:i+1,:]
  rots.append((i-1,i,G))
assert np.linalg.norm(R-np.diag(np.diag(R)),ord='fro')<5e-12
D=np.diag(R).copy()
assert np.max(np.abs(np.abs(D)-1))<5e-13
M=np.diag(D)
for i,j,G in reversed(rots):
 M[i:j+1,:]=G.conj().T@M[i:j+1,:]
err=np.linalg.norm(M-U,ord=2)
assert err<1e-11
assert np.linalg.norm(U.conj().T@U-np.eye(N),ord=2)<1e-12

# Store explicit 28x4 complex entries and phase-indexed numerical two-port transfer rotations.
with (out/'R28_28_PORT_TRANSFER.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['out_port','function','a1_re','a1_im','a2_re','a2_im','a3_re','a3_im','a4_re','a4_im'])
 for i,row in enumerate(C):w.writerow([i+1,port_labels[i]]+[v for z in row for v in (format(z.real,'.16g'),format(z.imag,'.16g'))])

entries=[]
for n,(i,j,G) in enumerate(rots,1):
 mix=math.atan2(abs(G[0,1]),abs(G[0,0]))
 entries.append({'index':n,'modes_1based':[i+1,j+1], 'G_left_rows':[[[float(z.real),float(z.imag)] for z in rr] for rr in G],
                 'synthesis_transfer':'G conjugate-transpose (reverse listed order after diagonal phases)',
                 'mixing_angle_radian':mix})
record={'mode_count':28,'inputs_science':4,'inputs_vacuum_ancilla':24,'output_rows':28,
 'total_two_mode_unitary_rotations':len(entries),
 'exact_D_phase_values_rad':[float(cmath.phase(z)) for z in D],
 'reconstructed_unitary_spectral_residual':float(err),
 'matrix_source':'numerical orthonormal completion of the closed-form 28x4 analysis isometry',
 'implementation_scope':'ideal 28-port two-mode interferometer mesh; actual fabrication, phase and loss calibration remain unperformed',
 'rotations':entries}
(out/'R28_28MODE_GIVENS_MESH.json').write_text(json.dumps(record,indent=2)+'\n')
print('PASS: 28x28 unitary, 28x4 exact target, two-mode rotations',len(entries),'spectral residual',err)

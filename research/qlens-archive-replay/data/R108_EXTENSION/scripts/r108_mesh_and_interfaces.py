#!/usr/bin/env python3
"""Logical 20-port passive optical mesh plus exact resource envelope. No hardware."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from fractions import Fraction as F
import numpy as np,json,csv
A=Path(__file__).resolve().parents[1];B=A/'blueprints';O=A/'results';ROOT=A.parent
with np.load(ROOT/'R107_EXTENSION/results/R107_20PORT_IDEAL_SYNTHETIC.npz') as d:C=d['ideal_isometry'];Q=d['four_times_projectors']
def complex_json(a):return np.stack((a.real,a.imag),axis=-1).tolist()
mesh=[];rec=[];steps=0
for j in range(5):
 U=np.sqrt(5)*C[4*j:4*j+4];A0=U.copy();el=[]
 for k in range(3):
  for i in range(3,k,-1):
   x,y=A0[i-1,k],A0[i,k];r=np.hypot(abs(x),abs(y))
   if abs(y)<1e-15:continue
   G=np.array([[x.conjugate()/r,y.conjugate()/r],[-y/r,x/r]])
   A0[[i-1,i]]=G@A0[[i-1,i]];el.append((i-1,i,G))
 diag=np.diag(A0);D=np.diag(diag/abs(diag));R=D.copy();seq=[]
 for p,q,G in reversed(el):
  V=G.conj().T;R[[p,q]]=V@R[[p,q]];seq.append({'ports':[p,q],'matrix_real_imag':complex_json(V)})
 err=float(np.max(abs(R-U)));assert err<1e-14;steps+=len(seq);rec.append(R/np.sqrt(5))
 mesh.append({'branch':j,'input_diagonal_phase_rad':np.angle(diag).tolist(),'two_mode_operations_in_execution_order':seq,'max_reconstruction_error':err,'target_unitary_real_imag':complex_json(U)})
M=np.vstack(rec);assert np.max(abs(M-C))<1e-14 and np.max(abs(M.conj().T@M-np.eye(4)))<1e-14
# Split four independent inputs into five paths, with 16 additional vacuum inputs.
remaining=F(1);split=[]
for i in range(4):
 T=F(1,5-i);assert remaining*T==F(1,5);remaining*=1-T;split.append(str(T))
assert remaining==F(1,5)
(B/'R108_20PORT_LOGICAL_MESH.json').write_text(json.dumps({'scope':'logical passive circuit, not fabrication CAD or calibrated device','inputs':4,'vacuum_inputs':16,'outputs':20,'splitters_per_input':4,'splitter_extracted_power_fractions_in_order':split,'remaining_path_power':'1/5','splitter_relative_phases':'choose real positive extracted and through amplitudes with orthogonal vacuum columns; compensate fixed phase in branch unitary','branches':mesh,'total_basis_two_mode_elements':steps,'total_splitter_two_mode_elements':16,'total_two_mode_elements':steps+16},indent=2)+'\n')
with (B/'R108_20PORT_COMPLEX_TRANSFER.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['port','input','real','imag']);w.writerows((i,j,M[i,j].real,M[i,j].imag) for i in range(20) for j in range(4))
# Hard resource envelope for gated click events, explicitly not PNR.
frame=F(1,30);gates=int(frame/F(60,10**9));detectors=8;tag=16;N=detectors*gates;raw=N*tag;rate=raw*30;win=F(2,1000);hard_transfer=F(raw)/win;BINS=64;channels=28;assert gates==555555 and gates*gates<2**64
# Dense exact cumulative counting pointer/outer loop bounds per frame; not processor cycles.
loop_bound=channels*(BINS+1)*2*gates
out={'mesh_exact_split_power':'1/5','basis_two_mode_elements':steps,'total_two_mode_elements':steps+16,'max_complex_transfer_error':float(np.max(abs(M-C))),'max_isometry_error':float(np.max(abs(M.conj().T@M-np.eye(4)))),'gated_click_resource_scope':'at most one event per 60 ns gate on each channel, no extra ungated events; not a PNR bound or measured detector','max_events_per_frame':N,'max_raw_tag_bytes_per_frame':raw,'max_raw_tag_bytes_per_second':rate,'max_net_bytes_per_second_if_two_ms_transfer':float(hard_transfer),'triple_raw_buffer_bytes':3*raw,'max_dense_histogram_pointer_and_outer_steps':loop_bound,'uint64_counter_safe':True,'histogram_64bin_28pair_bytes':channels*BINS*8,'WCET_verified':False}
(O/'R108_MESH_AND_RESOURCE_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))

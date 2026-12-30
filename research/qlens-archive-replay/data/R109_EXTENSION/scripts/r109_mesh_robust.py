#!/usr/bin/env python3
"""Passive 20-port physical-interface tolerance and logical stage blueprint.
No material stack, fabrication CAD, or measured optical response is implied."""
from pathlib import Path
from fractions import Fraction as F
import numpy as np,json,math
R=Path(__file__).resolve().parents[2];O=R/'R109_EXTENSION/results';B=R/'R109_EXTENSION/blueprints'
mesh=json.loads((R/'R108_EXTENSION/blueprints/R108_20PORT_LOGICAL_MESH.json').read_text())
with np.load(R/'R107_EXTENSION/results/R107_20PORT_IDEAL_SYNTHETIC.npz') as d:C=d['ideal_isometry'];P=d['pauli_basis']/2
stages=[];desc=[]
# Inject into branch 4. Extract into branches 0..3, leaving last 1/5 on branch 4.
J=np.zeros((20,4),complex);J[16:]=np.eye(4)
for j in range(4):
 t=F(1,5-j);S=np.eye(20,dtype=complex);blocks=[]
 for i in range(4):
  ind=[16+i,4*j+i];S[np.ix_(ind,ind)]=[[math.sqrt(1-float(t)),-math.sqrt(float(t))],[math.sqrt(float(t)),math.sqrt(1-float(t))]];blocks.append({'ports':ind,'extracted_power':str(t)})
 stages.append(S);desc.append({'stage':j,'kind':'parallel splitting','blocks':blocks})
S=np.eye(20,dtype=complex)
for j,br in enumerate(mesh['branches']):S[4*j:4*j+4,4*j:4*j+4]=np.diag(np.exp(1j*np.array(br['input_diagonal_phase_rad'])))
stages.append(S);desc.append({'stage':4,'kind':'diagonal phase bank','phases_rad':np.angle(np.diag(S)).tolist()})
for k in range(max(len(x['two_mode_operations_in_execution_order']) for x in mesh['branches'])):
 S=np.eye(20,dtype=complex);blocks=[]
 for j,br in enumerate(mesh['branches']):
  ops=br['two_mode_operations_in_execution_order']
  if k>=len(ops):continue
  op=ops[k];idx=[4*j+i for i in op['ports']];a=np.array(op['matrix_real_imag']);S[np.ix_(idx,idx)]=a[...,0]+1j*a[...,1];blocks.append({'ports':idx,'matrix_real_imag':op['matrix_real_imag']})
 stages.append(S);desc.append({'stage':len(stages)-1,'kind':'parallel basis rotations','blocks':blocks})
M=J.copy()
for S in stages:M=S@M
assert len(stages)==11 and np.max(abs(M-C))<1e-14
# Physical interface specification (not measured): each implemented full stage is a
# passive contraction and differs from its ideal stage by at most eps in spectral norm.
eps=F(1,2500);e=len(stages)*eps;sigma=F(1,5)-2*e;power=(1-e)**2
assert e==F(11,2500) and sigma==F(239,1250) and power>F(99,100)
# Exact worst attenuation design fixture, plus fixed-seed passive phase/loss fixtures.
def analyzer(X):return np.einsum('ia,jab,ib->ij',X,P,X.conj()).real
def prop(ss):
 X=J.copy()
 for S in ss:X=S@X
 return X
rng=np.random.default_rng(109);rows=[]
for it in range(256):
 ss=[]
 for S in stages:
  loss=rng.uniform(0,float(eps)/2);phase=rng.uniform(-float(eps)/2,float(eps)/2,20);ss.append((1-loss)*np.exp(1j*phase)[:,None]*S)
 X=prop(ss);v=np.linalg.svd(analyzer(X),compute_uv=False);p=np.linalg.svd(X,compute_uv=False);err=np.linalg.norm(X-M,2);rows.append([err,v[-1],p[-1]**2,max(np.linalg.norm(A-B,2) for A,B in zip(ss,stages))])
arr=np.array(rows);assert arr[:,0].max()<float(e)+1e-12 and arr[:,1].min()>float(sigma)-1e-12 and arr[:,2].min()>float(power)-1e-12
X=prop([(1-float(eps))*S for S in stages]);atten=float(np.linalg.svd(X,compute_uv=False)[-1]**2)
np.savez_compressed(O/'R109_MESH_RAW.npz',stages=stages,injection=J,transfer=M,synthetic_fixture_metrics=arr,attenuation_fixture_transfer=X)
(B/'R109_20PORT_LAYERED_BLUEPRINT.json').write_text(json.dumps({'scope':'20-mode passive logical implementation; engineering tolerance requirements, not measured specs','input_ports':[16,17,18,19],'output_ports':list(range(20)),'stages':desc,'per_stage_operator_norm_error_cap':str(eps),'stage_passive_contraction_required':True,'transfer_error_cap':str(e),'minimum_collected_modal_power_fraction':str(power),'minimum_intensity_analyzer_sigma':str(sigma),'calibration_required':['complex transfer of all 20 outputs','absolute gains','mode mismatch','detector efficiency','wavelength and polarization dependence','thermal drift and insertion loss']},indent=2)+'\n')
res={'stages':len(stages),'transfer_max_entry_error':float(np.max(abs(M-C))),'stage_tolerance_requirement':float(eps),'global_transfer_error_cap':float(e),'analyzer_sigma_lower':float(sigma),'collected_power_lower':float(power),'calibrated_detector_gain_example_lower_0p99':float(F(99,100)*sigma),'synthetic_trials':len(arr),'synthetic_min_sigma':float(arr[:,1].min()),'synthetic_min_power':float(arr[:,2].min()),'attenuation_fixture_min_power':atten,'physical_fabrication_verified':False}
(O/'R109_MESH_CERTIFICATE.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))

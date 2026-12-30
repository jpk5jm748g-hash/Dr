"""R67 local verification of geometry, symmetry, and independent m=0 interface."""
from pathlib import Path
import json,numpy as np
from r67_vector_26_modes import Problem,make_operator,A,L
ROOT=Path(__file__).resolve().parent
p=Problem();src=p.volume_sources(5);side=p.side_sources(5);ends=p.end_sources(5)
geom={
 'vol_dr_dz_r':float(sum(src['measure'])), 'exact_vol_dr_dz_r':A*A*L/2,
 'side_a_dz':float(sum(side['measure'])), 'exact_side_a_dz':A*L,
 'end_r_dr_both_disks':float(sum(ends['measure'])), 'exact_end_r_dr_both_disks':A*A,
}
for k,truth in [('vol_dr_dz_r',A*A*L/2),('side_a_dz',A*L),('end_r_dr_both_disks',A*A)]:
 assert abs(geom[k]-truth)<1e-15,(k,geom[k],truth)
s=np.load(ROOT/'R67_ALL_NONNEGATIVE_MODES_SOLUTION.npz')
old=np.load(ROOT/'QLENS_R66_20261104/R66_EXTENSION/R66_CONTINUOUS_TE0_SOLVED.npz')
e=s['E_phi'][0];f=old['e_phi_m0_nodes']
compare=float(np.linalg.norm(e-f)/np.linalg.norm(f))
assert compare<0.002
import sys
sys.path.insert(0,str(ROOT/'QLENS_R66_20261104/R66_EXTENSION'))
import R66_CONTINUOUS_TE0_RECONSTRUCTION as oldcode
v=make_operator(p,p.r[:1],p.z[:1],q=6,phi=224,modes=[0],log_every=0)
newrow=v[0,1,80:160]
oldrow=oldcode.build_matrix(p.r[:1],p.z[:1],np.array([0]),source_nq=6,phi=96,duffy=8)[0]
kerr=float(np.max(abs(newrow-oldrow)))
assert kerr<1e-5
c=json.load(open(ROOT/'R67_NEGATIVE_MODE_DIRECT_CROSSCHECK.json'))
maxrel=max(x['direct_minus_reflection_relative_l2'] for x in c)
assert maxrel<1e-13
result={'original_domain_cylinder_integrals':geom,'volume_jacobian_includes_r':True,
        'm0_R66_saved_E_coeff_relative_difference':compare,
        'm0_R66_elliptic_Duffy_vs_R67_coulomb_kernel_row_max_difference':kerr,
        'negative_mode_four_direct_solve_max_rel_discrepancy':maxrel,'smoke_tests_pass':True}
(ROOT/'R67_LOCAL_VERIFICATION.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
# archive the exact reflection reconstruction of all 27 numerical arrays
u=np.stack([s[k] for k in ['E_r','E_phi','E_z']],axis=1)
allu=np.zeros((27,3,p.n),complex)
for j,m in enumerate(range(-13,14)):
 if m>=0:allu[j]=u[m]
 else:allu[j]=u[-m]*np.array([-1,1,-1])[:,None]
np.savez_compressed(ROOT/'R67_ALL_27_MODES_EXPLICIT.npz', m=np.arange(-13,14),E_r=allu[:,0,:],E_phi=allu[:,1,:],E_z=allu[:,2,:], r_nodes=p.rn,z_nodes=p.zn, physical_parameters=np.array([A,L,0.5,0.03,30e9]),
    notes=np.array('27 cylindrical frame modes: 14 directly solved, 13 mirrored; numerical collocation, not interval-certified continuum'))

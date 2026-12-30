#!/usr/bin/env python3
"""Independent strong-form check of stored R52 full-cube outgoing collocation."""
from pathlib import Path
import sys,json
import numpy as np
sys.path.insert(0,str(Path(__file__).parent))
import r52_outgoing_collocation as B
OUT=Path(__file__).parent
Kfft=B.create_kernel(20)
conv,mv=B.make_operator(Kfft)
rhs=(B.chi_mask[:,None]*B.Ein_mask).ravel()
out=[]
for n in [6,9,12,16,20]:
 p=np.load(OUT/f'R52_OPEN_COLLOCATION_Q{n}.npz')['polarization']
 res=mv(p.ravel())-rhs
 f=B.farfield([.3,0,np.sqrt(1-.3**2)],p)
 out.append({'stored_quadrature_order':n,'tested_using_kernel_quadrature_order':20,
             'relative_outgoing_equation_residual':float(np.linalg.norm(res)/np.linalg.norm(rhs)),
             'max_outgoing_equation_residual_V_per_m':float(np.max(np.linalg.norm(res.reshape(-1,3),axis=1))),
             'far_y_V':[float(f[1].real),float(f[1].imag)],
             'polarization_difference_q20_norm':float(np.linalg.norm(p-np.load(OUT/'R52_OPEN_COLLOCATION_Q20.npz')['polarization']))})
Wper=B.Wper_mask
p_per=B.NPper
rho_per=Wper-conv(p_per)
Popen=np.load(OUT/'R52_OPEN_COLLOCATION_Q20.npz')['polarization']
Eopen=B.Ein_mask+conv(Popen)
Popen_expected=B.chi_mask[:,None]*Eopen
print('strong residual Wper max',np.max(np.linalg.norm(rho_per,axis=1)),'RMS',np.sqrt(np.mean(np.sum(abs(rho_per)**2,axis=1))))
print('open P residual max',np.max(np.linalg.norm(Popen-Popen_expected,axis=1)))
print('quadrat audit',out)
D={'cross_quadrature':out,'R51_periodic_field_pointwise_outgoing_residual':{
    'max_V_per_m':float(np.max(np.linalg.norm(rho_per,axis=1))),
    'RMS_V_per_m':float(np.sqrt(np.mean(np.sum(abs(rho_per)**2,axis=1))))
},'open_collocation_material_self_consistency_max_V_per_m':float(np.max(np.linalg.norm(Popen-Popen_expected,axis=1)))}
(OUT/'R52_CROSS_CHECK.json').write_text(json.dumps(D,indent=2))

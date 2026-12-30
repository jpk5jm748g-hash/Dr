#!/usr/bin/env python3
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
import json, sys, time, numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); import r83_fraction_core as ref
p=HERE/'R83_TE0_18x12_15MOMENT_REPAIRED.npz'
src=(HERE.parent if (HERE.parent/'R81_EXTENSION').is_dir() else HERE/'QLENS_R82_20261106')/'R81_EXTENSION/R81_TE0_18x12_DUAL_REPAIRED.npz'
a=np.load(p)['E_phi']; original=np.load(src)['E_phi']; assert a.shape == (18,12)
D={'version':'R83','candidate_sha256':sha256(p.read_bytes()).hexdigest(),'input_sha256':sha256(src.read_bytes()).hexdigest(),'candidate_shape':list(a.shape),'tests':[],'purpose':'Actual saved complex array; exact dyadic polynomial Maxwell-PDE dual moments only, not global Maxwell residual upper.','full_27_mode_eta_certified':False}
for pidx,qidx in [(i,j) for i in range(5) for j in range(3)]+[(6,0),(6,2),(3,4),(5,0),(7,0)]:
 t0=time.perf_counter()
 d=ref.build(pidx,qidx,a)
 (re,im,den)=d.pop('_raw_intervals')
 num_upper=max(abs(re[0]),abs(re[1]))**2+max(abs(im[0]),abs(im[1]))**2
 num_lower=(min(abs(re[0]),abs(re[1]))**2 if re[0]*re[1]>0 else F(0)) + (min(abs(im[0]),abs(im[1]))**2 if im[0]*im[1]>0 else F(0))
 if (pidx,qidx) in [(i,j) for i in range(5) for j in range(3)]:
  assert num_upper < F(1,10**30)*den[0], 'Not under 1e-15'
 else:
  d['holdout_gt_1p3e_5']= bool(num_lower>F(13,10**6)**2*den[1])
 d['lt_1e15_strict'] = bool(num_upper<F(1,10**30)*den[0])
 print('W',pidx,qidx,'eta_LB_approx',d['numerical_lower_bound_display'],'Nre',d['N_Re_interval'][0], 'Nim',d['N_Im_interval'][0], 'D',d['D_interval'][1],'seconds',round(time.perf_counter()-t0,2),flush=True)
 D['tests'].append({'p':pidx,'q':qidx, 'Nre_display':d['N_Re_interval'],'Nim_display':d['N_Im_interval'],'D_display':d['D_interval'],'sample_lower_diagnostic':d['numerical_lower_bound_display'], 'lt_1e15_strict':d['lt_1e15_strict'], 'holdout_gt_1p3e_5':d.get('holdout_gt_1p3e_5',False)})
(HERE/'R83_MOMENT_DIAGNOSTICS.json').write_text(json.dumps(D,ensure_ascii=False,indent=2)+'\n')

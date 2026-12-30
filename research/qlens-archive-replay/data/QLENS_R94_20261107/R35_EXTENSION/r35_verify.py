#!/usr/bin/env python3
"""Lightweight reproducibility tests for R35, without experimental claims."""
import json,importlib.util
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('r35_fdfd',ROOT/'r35_fdfd.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
case=m.run(dr=.0005,dz=.0005)
assert case['linear_system_relative_residual']<1e-9
assert case['physical_poynting_ledger']['discrete_ledger_relative_error']<1e-8
assert abs(case['sample_phase_shift_rad']-(-.2725261549922236))<1e-7
no=m.run(dr=.0005,dz=.0005,beta=0)
assert abs(no['sample_phase_shift_rad'])<1e-11
assert abs(no['sample_amp_ratio']-1)<1e-11
lossless=m.run(dr=.0005,dz=.0005,nu_ratio=0)
assert abs(lossless['physical_poynting_ledger']['discrete_cell_absorption_W'])<1e-20
spec2=importlib.util.spec_from_file_location('r35_interfaces',ROOT/'r35_interfaces.py')
n=importlib.util.module_from_spec(spec2);spec2.loader.exec_module(n)
stat=n.check()
assert stat['modality_age']['gravity']['reused_frame_count']==3516
assert abs(stat['rank_crosstalk']['lower_bound']-0.13285714285714284)<1e-13
certificate=dict(status='PASS', disclaimer='Mathematical/numerical, not hardware',finite_cylinder=case,zero_plasma=dict(amp_ratio=no['sample_amp_ratio'],phase=no['sample_phase_shift_rad']),lossless_absorption_W=lossless['physical_poynting_ledger']['discrete_cell_absorption_W'],timestamp_count=stat['modality_age']['gravity']['reused_frame_count'])
(ROOT/'data/R35_INDEPENDENT_REPLAY.json').write_text(json.dumps(certificate,indent=2))
print('R35 lightweight independent replay PASS')

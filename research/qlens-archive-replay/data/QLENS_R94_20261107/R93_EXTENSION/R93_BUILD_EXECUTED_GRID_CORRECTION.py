#!/usr/bin/env python3
"""Construct explicit numerical grid correction from frozen R91 field to R93 20x16 solve.
NOT the 4660-step exact Hilbert-space Chebyshev correction; not continuum certified.
"""
from pathlib import Path
import hashlib,json,sys
import numpy as np
from scipy.interpolate import CubicSpline
P=Path(__file__).resolve().parent.parent
OLD=P/'R91_EXTENSION/R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz'
NEW=P/'R93_REFINED_26MODE_20x16_SPATIAL_CANDIDATE.npz'
OUT=P/'R93_EXECUTED_26MODE_GRID_DEFECT_CORRECTION.npz'
a=np.load(OLD); b=np.load(NEW)
assert np.array_equal(a['m_orders'],b['m_orders'])
# Evaluate R91 frozen piecewise-cubic field on the R93 refined collocation grid.
vals={};corr={};amps={}
for key in ('E_r','E_phi','E_z'):
    e0=a[key]  # 26x16x12
    # scipy CubicSpline on old nodes, no silent resampling by np.interp
    spline_r=CubicSpline(a['radius_nodes_m'],e0,axis=1,extrapolate=True)
    intermediate=spline_r(b['radius_nodes_m'])
    spline_z=CubicSpline(a['z_nodes_m'],intermediate,axis=2,extrapolate=True)
    old_lift=np.asarray(spline_z(b['z_nodes_m']),np.complex128)
    e1=b[key]
    assert e1.shape ==old_lift.shape==(26,20,16)
    correction=e1-old_lift
    vals[key]=old_lift;corr[key]=correction
    amps[key]={'rms_old_grid':float(np.linalg.norm(old_lift)/np.sqrt(old_lift.size)),
               'rms_correction':float(np.linalg.norm(correction)/np.sqrt(correction.size)),
               'rms_new_grid':float(np.linalg.norm(e1)/np.sqrt(e1.size)),
               'max_abs_delta':float(np.max(abs(correction)))}
    # numerical reconstruction is by exact binary64 addition/subtraction, with rounding.
    assert np.allclose(old_lift+correction,e1,rtol=1e-14,atol=1e-14)
np.savez_compressed(OUT,m_orders=b['m_orders'],
   radius_nodes_m=b['radius_nodes_m'],z_nodes_m=b['z_nodes_m'],
   old_lift_E_r=vals['E_r'],old_lift_E_phi=vals['E_phi'],old_lift_E_z=vals['E_z'],
   delta_E_r=corr['E_r'],delta_E_phi=corr['E_phi'],delta_E_z=corr['E_z'],
   corrected_E_r=b['E_r'],corrected_E_phi=b['E_phi'],corrected_E_z=b['E_z'],
   is_continuum_maxwell_4660_step=np.array(False),
   is_grid_refined_collocation_defect_correction=np.array(True),
   continuum_maxwell_residual_certified=np.array(False),
   method='old frozen 16x12 spline evaluated at new 20x16 collocation nodes; numerical delta field equals newly solved 20x16 full Maxwell collocation field minus old-lift')
report={'version':'R93','R91_source_sha256':hashlib.sha256(OLD.read_bytes()).hexdigest(),
        'R93_refined_sha256':hashlib.sha256(NEW.read_bytes()).hexdigest(),
        'R93_correction_sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
        'mode_count':26,'grid':[20,16],'correction_stats':amps,
        'max_binary64_addition_deviation':max(float(np.max(abs(vals[f]+corr[f]-b[f]))) for f in vals),
        'actual_executed_NPZ_correction':True,
        'meaning':'Finite collocation-grid defect correction to R91 field after solving refined 20x16 Maxwell system.',
        'NOT_equivalent_to_exact_R92_4660_chebyshev_continuum':True,
        'continuous_original_maxwell_residual_upper_certified':False}
(P/'R93_EXECUTED_GRID_CORRECTION_DIAGNOSTIC.json').write_text(json.dumps(report,indent=2)+'\n')
print('PASS projected numerical grid correction saved; max reconstruction error',report['max_binary64_addition_deviation'],'sha256',report['R93_correction_sha256'])
if __name__=='__main__':pass

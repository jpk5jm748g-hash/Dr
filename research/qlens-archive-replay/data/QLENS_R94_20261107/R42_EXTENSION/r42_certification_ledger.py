#!/usr/bin/env python3
"""Q-LENS R42 reproducible numerical/accounting and logical-interface audit.
It verifies strict algebra/numbers; NO outgoing 29-vector Maxwell continuum solve or measured data.
"""
import json,math,csv
from pathlib import Path
ROOT=Path(__file__).resolve().parent
prior=json.loads(Path('/mnt/data/qlens_r42_work/prior/R41_EXTENSION/R41_CERTIFICATE.json').read_text())
q=prior['diagnostics']; Knear=q['Knear_max']; Kfar=q['Kfar_max_m']; tail=q['weighted_T14_upper']; n=29
eta_global=1e-5
uniform_eta=eta_global/math.sqrt(n)
per_mode_wrong_total=1e-5*math.sqrt(n)
near_wrong=Knear*(tail+per_mode_wrong_total)
near_correct=Knear*(tail+eta_global)
eta_actual_max=.01/Knear-tail
# Ground-state atomic hydrogen demonstration, explicitly conditional on atom selection and plasma source assumptions.
eps0=8.8541878128e-12
me=9.1093837139e-31
e=1.602176634e-19
omega=2*math.pi*30e9
necrit=eps0*me*omega**2/e**2
rfa=.025;rfL=.010;rfbeta=.5
nrfe=math.pi*rfa*rfa*rfL*necrit*rfbeta/2
opt_a=.0005;opt_L=.010;opt_needge=1e23
nopte=math.pi*opt_a**2*opt_L*opt_needge/2
IEeV=13.598434599702
E_rf=nrfe*IEeV*e
E_opt=nopte*IEeV*e
period=555555*60e-9
frame=1/30
processing=.024
nonoverlap_fps=1/(period+processing)
throughput_fps=1/max(period,processing)
latency=period+processing
optical_lambda=780e-9
h=optical_lambda/10
nx=math.ceil(2*opt_a/h); nz=math.ceil(opt_L/h)
cells=nx*nx*nz
mem_fields=cells*3*16
# nominal optical critical density; spatially independent Drude formula
omegaopt=2*math.pi*299792458.0/optical_lambda
ncritopt=eps0*me*omegaopt**2/e**2
# Programmatic tests for exact algebra and prior model values.
assert n==2*14+1
assert uniform_eta*math.sqrt(n)==eta_global
assert near_correct<0.01<near_wrong
assert tail<eta_actual_max
assert E_opt>E_rf
assert abs(period-0.0333333)<1e-12
assert abs(nonoverlap_fps-17.441869)<.001
assert cells>2e13
res={
 'revision':'R42','date_KST':'2026-11-01',
 'modal_residual_gluing':{'modality':'correct weighted vector azimuthal Fourier Parseval',
   'source_citation':'R38 passive bound + R41 modal envelope',
   'm_min':-14,'m_max':14,'number_of_blocks':n,
   'prior_global_normalized_residual_threshold_V_per_m':eta_global,
   'per_mode_uniform_sufficient_threshold_V_per_m':uniform_eta,
   'per_mode_threshold_if_incorrectly_set_to_global_V_per_m':1e-5,
   'weighted_global_residual_if_each_block_is_1e_minus5_V_per_m':per_mode_wrong_total,
   'robust_near_bound_if_each_block_is_1e_minus5_V_per_m':near_wrong,
   'robust_near_bound_if_weighted_global_residual_is_1e_minus5_V_per_m':near_correct,
   'maximum_allowed_global_eta_for_strict_near_target':eta_actual_max,
   'fixed_near_goal_V_per_m':0.01,'quantifier':'conditional on actual continuum weighted residual of EACH outgoing full-vector solution; no such residual is computed',
 },
 'rf_neutral_hydrogen_illustration':{'condition':'hypothetically producing the entire radial electron population by ionizing ground-state neutral atomic hydrogen once; not a universal plasma energy lower bound',
   'n_critical_m_minus3':necrit,'total_electron_count':nrfe,'hydrogen_first_ionization_eV':IEeV,
   'source_energy_J_for_one_full_ionization':E_rf,'conditional_steady_source_power_if_full_replenishment_every_1ms_W':E_rf/0.001,
   'plasma_rf_absorption_previous_R41_upper_at_E0_1Vpm_W':0.0001641268,
   'not_known':'energy dissipated in cryostat; gas type; plasma lifetime; replenishment; electron temperature; radiation'},
 'optical_neutral_hydrogen_illustration':{'edge_electron_density_m_minus3':opt_needge,'electron_inventory':nopte,
   'conditional_one_full_ionization_J':E_opt,
   'optical_critical_density_m_minus3':ncritopt,'edge_fraction_of_optical_critical':opt_needge/ncritopt,
   'nonoverlapping_30GHz_RF_and_780nm_plasma_paths':True},
 'direct_780nm_cartesian_grid_resource_diagnostic':{'samples_per_free_space_wavelength':10,
   'grid_spacing_m':h,'transverse_sample_count_per_axis':nx,'longitudinal_sample_count':nz,
   'total_cells_bounding_box':cells,'minimal_3_complex128_E_field_bytes':mem_fields,
   'note':'resource lower estimate for this PARTICULAR uniform direct grid, not a lower bound for adapted Fourier-Bessel, envelope, high-order, or boundary-integral algorithms'},
 'timing':{'gate_count':555555,'gate_interval_s':60e-9,'g2_window_s':period,'fps_display_target':30,
   'frame_duration_s':frame,'nominal_unused_interval_s':frame-period,
   'illustrative_compute_s':processing,'serial_nonpipelined_max_fps':nonoverlap_fps,
   'pipelined_steady_state_max_fps_if_parallel_devices':throughput_fps,
   'pipeline_minimum_acquire_plus_compute_latency_s':latency,
   'caution':'24ms is an illustrative assumed runtime, not benchmarked hardware WCET'},
 'r42_not_completed':['29 full-vector outgoing Maxwell scattering solutions','29 full-vector continuous residual bounds',
   '780 nm finite-cylinder vector Maxwell field and actual transfer matrix',
   'cryogenic/plasma/optical actual hardware calibration','real astronomical, magnetic, gravity images','real 30fps acquisition','hidden-sector experimental coupling']}
(ROOT/'R42_CERTIFICATION_LEDGER.json').write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({a:{k:v for k,v in r.items() if isinstance(v,(float,int))} for a,r in res.items() if isinstance(r,dict)},indent=2))

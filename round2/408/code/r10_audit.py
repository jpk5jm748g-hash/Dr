"""Independent ledger and finite-cover audit; not a proof of continuum convergence."""
from pathlib import Path
import csv,json,hashlib,math
import numpy as np
R=Path(__file__).resolve().parent.parent;D=R/'data';B=json.loads((R/'design/basis.json').read_text());S=json.loads((D/'r10_summary.json').read_text());cases=list(csv.DictReader(open(D/'r10_cases.csv')));rows=list(csv.DictReader(open(D/'r10_history.csv')));assert len(cases)==S['cases']==74 and len(rows)==S['time_rows']==21840
assert S['design_sha256']==hashlib.sha256((R/'design/basis.json').read_bytes()).hexdigest();print('PASS frozen design hash, 74 cases and 21840 records')
maxerr=0
for r in rows:
 f=lambda k:float(r[k]);net=f('gross_W')-f('orc_pump_W')-f('primary_pump_W')-f('fan_W')-f('fixed_W');err=abs(net-f('net_W'));maxerr=max(maxerr,err);assert err<1e-7
 assert abs(f('heat_lateral_W')+f('vertical_net_W')-f('heat_surface_W'))<1e-7
 assert abs(f('heat_ORC_W')+f('trim_W')-f('heat_surface_W'))<1e-7
 assert f('net_W')<=f('source_exergy_W')+1e-6
 if r['pinch_K']:assert f('pinch_K')>=5-1e-8
print('PASS independent electrical, geothermal, heater and exergy ledgers; max electric residual W',maxerr)
for r in cases:
 h=[a for a in rows if a['case']==r['case']];assert len(h)==int(r['steps']);assert abs(np.mean([float(a['net_W']) for a in h])/1000-float(r['net_kW']))<1e-10
 if r['cap_W']: assert max(float(a['heat_surface_W']) for a in h)<=float(r['cap_W'])+1e-6
print('PASS all time means and capped heat loads')
a=S['grid_best_refined'];assert a['cooling_capacity_pass'] and a['positive_all_steps'];assert a['max_return_C']<=72 and a['heater_area_req_m2']<=B['heater_area_target_m2'] and a['cond_area_req_m2']<=B['condenser_area_target_m2'] and a['peak_orc_flow']<=B['ORC_mass_target_kg_s'] and a['peak_gross_kW']<=B['gross_generator_target_kW'] and a['pump_kW']<=B['primary_pump_motor_target_kW'] and a['peak_ORC_pump_kW']<=B['ORC_pump_motor_target_kW'];print('PASS final sampled duty screens (not OEM certification)')
mech=S['mechanical'];assert mech['pressure_envelope_pass'] and all(v['pass_screen'] for v in mech['pipe_checks']);print('PASS stipulated pressure and Lame screening ledger only')
truth=list(csv.DictReader(open(D/'r10_interlock_truth.csv')));assert len(truth)==256 and sum(a['heat_enable']=='True' for a in truth)==1 and sum(a['trip']=='True' for a in truth)==255;print('PASS Boolean permissive truth table only')
z=np.load(D/'r9_cover.npy');n=np.load(D/'r10_frozen_cover.npz');v,p=n['cover'],n['parent'];assert len(v)==83912;assert np.all(v[:,4]<=z[p,4]) and np.all(v[:,6]<=z[p,6]);offset=0
for i,row in enumerate(z):
 j=offset;count=4 if (row[4]>6985 or row[6]>.1945) else 1;offset+=count;assert np.all(p[j:offset]==i);a=v[j:offset,:4];l,u,x,y=row[:4]
 if count==1:assert np.array_equal(a[0],row[:4])
 else:
  m=(l+u)/2;t=(x+y)/2;assert np.array_equal(a,[[l,m,x,t],[l,m,t,y],[m,u,x,t],[m,u,t,y]])
assert offset==len(v);print('PASS 83912 inherited frozen cover rectangles and every local partition; no independent full interval replay')
print('R9 archived proof scope distinct from the redesigned plant; no measured, CFD, formal interval, or vendor certification.')

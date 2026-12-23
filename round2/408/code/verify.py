"""Independent exported-data audit. No import of simulation or optimizer."""
from pathlib import Path
import csv, json, itertools, math
import numpy as np
from eos import sat, flash
BASE=Path(__file__).resolve().parent.parent
D=BASE/'data'
def read(f):
    with (D/f).open() as stream: return list(csv.DictReader(stream))
def f(r,k): return float(r[k])
def check(name, condition, value=''):
    if not condition: raise AssertionError((name,value))
    print(f'PASS | {name} | {value}')
def close(a,b): return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-9)
def group(r): return int(r['depth_m']),r['geometry']
def key(r): return (*group(r),round(f(r,'flow_kg_s'),8),round(f(r,'inlet_C'),8))
rows=read('all_designs.csv'); opt=read('optima.csv'); xopt=read('exergy_optima.csv'); hist=read('history.csv'); info=json.loads((D/'summary.json').read_text())
expected={(d,g,m,t) for d,g,m,t in itertools.product(range(1000,4001,1000),['smooth','twist','conductive','combined'],range(4,37,2),range(30,71,5)) if t<15+.03*d}
check('complete unique finite design grid',len(rows)==len(expected)==2040 and {key(r) for r in rows}==expected,len(rows))
groups={group(r) for r in rows}
for table,metric in [(opt,'net_mean_kW'),(xopt,'wall_exergy_pct')]:
    check('global finite-grid maximum: '+metric,len(table)==len(groups) and {group(r) for r in table}==groups and all(key(r) in expected and close(f(r,metric),max(f(s,metric) for s in rows if group(s)==group(r))) for r in table),len(table))
max_energy=max(abs(f(r,'heat_kW')-f(r,'net_kW')-f(r,'reject_kW')) for r in hist)
max_elec=max(abs(f(r,'gross_kW')-sum(f(r,k) for k in ['orc_pump_kW','primary_pump_kW','cooling_kW'])-3-f(r,'net_kW')) for r in hist)
max_load=max(abs(f(r,'heat_kW')-2*sum(f(r,f'q{i}_W_m') for i in range(1,5))) for r in hist)
check('history first-law heat balance (kW)',max_energy<1e-8,max_energy)
check('history electrical ledger (kW)',max_elec<1e-8,max_elec)
check('history integrated lateral loads (kW)',max_load<1e-8,max_load)
check('resource exergy identity and bounds',all(close(f(r,'resource_exergy_kW'),f(r,'heat_kW')*(1-293.15/(288.15+.03*int(r['depth_m'])))) and f(r,'net_kW')<=f(r,'wall_exergy_kW')+1e-9<=f(r,'resource_exergy_kW')+2e-9 for r in hist),len(hist))
for r in opt:
    h=[s for s in hist if group(s)==group(r)]; assert [f(s,'year') for s in h]==list(np.arange(1,121)/4)
    for k,l in [('heat_kW','thermal'),('net_kW','net')]:
        assert close(np.mean([f(s,k) for s in h]),f(r,l+'_mean_kW')) and close(f(h[-1],k),f(r,l+'_end_kW'))
    for k,l in [('resource_exergy_kW','resource_exergy_pct'),('wall_exergy_kW','wall_exergy_pct')]: assert close(100*sum(f(s,'net_kW') for s in h)/sum(f(s,k) for s in h),f(r,l))
check('16 winning histories and aggregate metrics',len(hist)==1920,len(hist))
check('positive heat and active pinch >= 5 K',all(f(r,'heat_kW')>0 and (f(r,'orc_flow_kg_s')==0 or f(r,'pinch_K')>=5-1e-7) for r in hist))
le=max(f(r,'ledger_W') for r in rows); tr=max(f(r,'thermal_residual') for r in rows)
check('exported per-run algebraic ledger (W)',le<1e-6 and close(le,info['max_abs_ledger_W']),le)
check('exported normalized thermal residual',tr<1e-10,tr)
e=max(f(r,'max_relative_error') for r in read('eos_checkpoints.csv')); c=max(f(r,'Clapeyron_relative_error') for r in read('clapeyron.csv')); a=max(abs(f(r,'relative_Antoine_error')) for r in read('clapeyron.csv'))
check('reference EOS checkpoints (relative)',e<1e-8,e)
check('Clapeyron finite-difference comparison (relative)',c<1e-6,c)
check('independent Antoine correlation comparison (relative)',a<.02,a)
sl,sv=sat(330.); _,mix,x=flash(sl[0],1,(sl[1]+sv[1])/2,330.)
check('two-phase flash lever rule: enthalpy and molar volume',close(x,.5) and close(1/mix[3],(.5/sl[3]+.5/sv[3])))
s={r['state']:r for r in read('states_2km_end.csv')}; hh=lambda i:f(s[i],'h_kJ_kg'); ss=lambda i:f(s[i],'s_kJ_kgK')
check('ORC state ledger: positive heat/work; throttle isenthalpic; pump/turbine/throttle entropy',min(hh('2')-hh('1'),hh('3')-hh('2'),hh('3')-hh('4'),hh('4c')-hh('1'))>0 and close(hh('4'),hh('4c')) and ss('2')>=ss('1') and ss('4')>=ss('3') and ss('4c')>=ss('4'))
rec=read('recovery.csv'); deficit=np.array([f(r,'wall_deficit_mean_K') for r in rec]); check('recovery sampled deficit decreases strictly',np.all(deficit>0) and np.all(np.diff(deficit)<0),deficit.tolist())
for r in read('economics.csv'):
    d=int(r['depth_m']); h=[s for s in hist if group(s)==(d,'combined')]; ann=np.array([f(s,'net_kW') for s in h]).reshape(30,4).mean(axis=1); disc=1.08**np.arange(1,31); cap=f(r,'drilling_USD_m')*(2*d+8000)+2e6+3500*max(f(s,'gross_kW') for s in h); om=.025*cap; energy=np.sum(ann*8766*.95/disc)/1000
    assert close(cap,f(r,'capex_USD')) and close(om,f(r,'annual_OM_USD')) and close(energy,f(r,'discounted_net_MWh'))
    if energy>0: assert close((cap+np.sum(om/disc))/energy,f(r,'LCOE_USD_MWh'))
    else: assert r['LCOE_USD_MWh']==''
check('discounted economics recomputation',True)
print('STATUS: CLOSED for the exported finite-data identities and grid maxima above. Site inputs, continuum-discretization error bounds, hardware/OEM validation and global continuous optimization are not certified by this audit.')

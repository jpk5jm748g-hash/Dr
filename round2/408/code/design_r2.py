"""Numerical equipment ledger and exploratory refinement (not interval certificates)."""
from pathlib import Path
import csv,json
import numpy as np
from scipy.optimize import minimize
import study as s
D=Path(__file__).resolve().parent.parent/'data'
def write(name,rows):
    with open(D/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    cert=list(csv.DictReader(open(D/'continuous_certificates.csv')));rows=[]
    for r in cert:
        a=s.evaluate(2000,float(r['flow_kg_s']),float(r['return_K']),r['mode'])
        rows.append(dict(objective=r['objective'],**s.summarize(a)))
    write('continuous_operating_ledgers.csv',rows)
    winner=next(r for r in cert if r['mode']=='combined' and r['objective']=='power');m=float(winner['flow_kg_s']);tin=float(winner['return_K']);a=s.evaluate(2000,m,tin,'combined');d=s.summarize(a)
    d.update(peak_gross_kW=float(a['gross'].max()/1000),peak_rock_kW=float(a['qr'].max()/1000),peak_cond_kW=float(a['cond'].max()/1000),peak_orc_heat_kW=float(a['heat'].max()/1000),max_orc_pressure_bar=float(a['pe'].max()/1e5+.1),peak_orc_flow_kg_s=float(a['mo'].max()),evaporator_area_m2=float(a['heat'].max()/(500*s.DTMIN)),condenser_area_m2=float(a['cond'].max()/(400*7)),annual_mean_net_MWh=float(np.mean(a['net'])*8766/1e6),annual_95pct_MWh=float(np.mean(a['net'])*8766*.95/1e6))
    (D/'r2_operating_summary.json').write_text(json.dumps(d,indent=2));print('Operating',d,flush=True)
    out=[]
    for mode in ['smooth','combined']:
        # Same time/axial/cycle grid, continuous water flow and return temperature.
        for x0 in [(10.,62.),(14.,58.),(18.,55.)]:
            def f(x):return -s.summarize(s.evaluate(2000,float(x[0]),float(x[1])+273.15,mode))['net_mean_kW']
            z=minimize(f,x0,method='Nelder-Mead',bounds=[(4,36),(30,70)],options={'maxiter':100,'xatol':.005,'fatol':1e-6});row=dict(start_flow=x0[0],start_return_C=x0[1],success=bool(z.success),evaluations=int(z.nfev),**s.summarize(s.evaluate(2000,float(z.x[0]),float(z.x[1])+273.15,mode)));out.append(row);print('Exploratory',mode,z.x,-z.fun,flush=True)
    write('exploratory_continuous_flow.csv',out)
    fine=[]
    for mode in ['smooth','combined']:
        r=max([r for r in out if r['geometry']==mode],key=lambda x:x['net_mean_kW']);q=s.evaluate(2000,r['flow_kg_s'],r['inlet_C']+273.15,mode,steps=360,axial=16,step=1,sub=64);fine.append(dict(time_steps=360,axial=16,evap_step_C=1,**s.summarize(q)))
    write('exploratory_refinement.csv',fine);print('Fine',fine,flush=True)
if __name__=='__main__':main()

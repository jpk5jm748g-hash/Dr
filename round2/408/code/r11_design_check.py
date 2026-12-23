"""Additional controlled-close screens and economics; candidate, not certified plant."""
import csv,json,math,platform,sys
import numpy as np
import r10_plant as p
from r11_integrity import surge
D=p.DATA;B=p.B

def main():
    rows=[];raw={}
    for m in [14.,18.,36.]:
      for a in [900.,1200.,1500.]:
        z,h=surge(m,a,30.,10.);rows.append(z);raw[f"case_{len(rows):02d}"]=h
    np.savez_compressed(D/"r11_protected_surge_histories.npz",**raw)
    p.writecsv('r11_protected_surge.csv',rows)
    # 14 kg/s shared geometry; full history at the two-model robust return.
    old=p.unbounded;rob=list(csv.DictReader(open(D/'r11_robust.csv')));r=max(rob,key=lambda a:float(a['robust_lower_W']));ret=float(r['best_common_return_C']);m=float(r['m_kg_s']);out=[];hist=[];econ=[]
    for name in ['wall_64_240','wall_48_240_layered']:
      G=np.load(D/(name+'.npz'))['G'];p.unbounded=lambda st,k,cv:(G,0.);a,h=p.run('common_'+name,steps=240,ax=16,m=m,ret=ret+273.15,cap_W=None);out.append(a);hist.extend(h);annual=np.array([v['net_W'] for v in h]).reshape(30,-1).mean(1)/1000*8766*B['availability'];annualQ=np.array([v['heat_surface_W'] for v in h]).reshape(30,-1).mean(1)/1000*8766*B['availability'];df=(1+B['discount'])**np.arange(1,31);de=np.sum(annual/df);dh=np.sum(annualQ/df)
      for dr in B['drill_cost_USD_m']:
        cap=dr*(2*p.D+p.N*p.L+B['header_equivalent_length_m'])+B['surface_capex_USD'];cost=cap+np.sum(cap*B['OandM_fraction']/df);econ.append(dict(model=name,assumed_drilling_USD_m=dr,capex_USD=cap,mean_annual_electric_kWh=float(annual.mean()),mean_annual_surface_heat_kWh=float(annualQ.mean()),discounted_electric_kWh=float(de),discounted_surface_heat_kWh=float(dh),electric_LCOE_USD_kWh=float(cost/de),gross_heat_cost_if_all_utilized_USD_kWh=float(cost/dh)))
    p.unbounded=old;p.writecsv('r11_common_history.csv',hist);p.writecsv('r11_common_summary.csv',out);p.writecsv('r11_economics.csv',econ)
    # Derived revised low-emissivity candidate; radiation-only secant is sufficient, not necessary.
    j=json.load(open(D/'r11_insulation.json'));r1=j['inner_radius_m'];r2=j['outer_radius_m'];T=j['max_temperature_K'];eps=.01;sig=5.670374419e-8;G=2*math.pi*r1*sig*4*T**3/(1/eps+r1/r2*(1/eps-1));j.update(revised_candidate_emissivity=eps,revised_radiation_upper_W_mK=G,revised_nonradiative_budget_W_mK=.1-G,revised_R_with_bridges_0p04_W_mK=1/(G+.04));(D/'r11_insulation.json').write_text(json.dumps(j,indent=2))
    # Conservative 53 MPa external differential screen only, not actual formation pressure.
    E=2e11;th=E*12e-6*60;allow=225e6;S=math.sqrt(allow**2-th**2);ratio=math.sqrt(3)*53e6/S;z=[]
    for label,di in [('lateral',.18),('vertical carrier',.25),('outer jacket',.41)]:
      ri=di/2+.002;minOD=2*ri/math.sqrt(1-ratio);z.append(dict(section=label,ID_m=di,minimum_OD_m_at_53MPa_Lame_screen=minOD,scope='ideal uniform differential and restrained axial temperature only; no collapse or joint approval'))
    p.writecsv('r11_53MPa_screen.csv',z)
    print('protected min pressure',min(x['min_abs_MPa'] for x in rows),'max pressure',max(x['max_abs_MPa'] for x in rows),'max reduced pressure',max(x['max_reduced_MPa'] for x in rows));print('economics',econ);print('thick alternative',z)
if __name__=='__main__':main()

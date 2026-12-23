"""Independent structural audit, selected interval replays and derived bounds.
The saturation construction itself evaluates all boxes and every common endpoint.
"""
from pathlib import Path
import csv,json,math
import numpy as np
from mpmath import iv as I
from r4_sat import try_cell,boundary
from r3_flow import hydraulic,FlowModel,make_menu
from r4_robust import fixed
from continuous import lo,hi
import study as s
D=Path(__file__).resolve().parent.parent/'data'; I.dps=40
M=lambda x:I.mpf(float(x))
read=lambda name:list(csv.DictReader(open(D/name)))
def lower(x):return float(lo(float(x.a)))
def upper(x):return float(hi(float(x.b)))
def main():
    rows=read('r4_saturation_cover.csv'); l=[float(r['T_left']) for r in rows];u=[float(r['T_right']) for r in rows];assert l[0]==300.125 and u[-1]==346.25 and l[1:]==u[:-1];assert all(b>a for a,b in zip(l,u))
    assert all(float(r['inclusion_ratio'])<1 and float(r['contraction'])<1 and min(float(r[k]) for k in ('latent_lower_Jkg','mechanical_lower','density_gap_lower','pressure_lower_Pa'))>0 for r in rows)
    ids=sorted(set(np.linspace(0,len(rows)-1,11,dtype=int).tolist()+[max(range(len(rows)),key=lambda i:float(rows[i]['contraction']))]));
    for i in ids:
        a=try_cell(l[i],u[i]);assert a is not None;assert abs(a['contraction']-float(rows[i]['contraction']))<1e-8
        if i+1<len(rows):
            b=try_cell(l[i+1],u[i+1]);assert b is not None;boundary(u[i],a,b)
    # Clapeyron dp/dT = L/[T(v_v-v_l)] at coexistence. Stored log-density endpoints are outward.
    deriv=[]
    for r in rows:
        vv=1/(M(.0581222)*I.exp(M(float(r['Vlo'])))) # maximum vapour specific volume
        vl=1/(M(.0581222)*I.exp(M(float(r['Lhi']))))
        deriv.append(lower(M(float(r['latent_lower_Jkg']))/(M(float(r['T_right']))*(vv-vl))))
    slope=min(deriv);assert slope>6000
    # Primary returned hydraulic heat bounded across the complete R3 primary flow cover.
    coarse=read('r3_flow_cover.csv');assert float(coarse[0]['flow_left'])==4 and float(coarse[-1]['flow_right'])==36
    assert all(float(a['flow_right'])==float(b['flow_left']) for a,b in zip(coarse,coarse[1:]))
    hot_inc=max(upper(M(hydraulic(float(r['flow_left']),float(r['flow_right']),'combined')[2][1])/(M(float(r['flow_left']))*M(s.CP))) for r in coarse)
    max_te=upper(M(348.15)+M(hot_inc)-8); rise=upper(10000/M(slope));assert max_te+rise<346.25 and 303.15+rise<346.25
    print('PASS complete saturation cover',len(rows),'cells; selected numerical replay',len(ids),'cells; minimum Clapeyron slope Pa/K',slope)
    print('PASS all feasible evaporator and condenser pressure-offset saturation inversions in declared 2 km model; upper te K',max_te,'max offset K',rise,'hot increment K',hot_inc)
    dg=np.load(D/'r3_frozen_dg.npy');menu=make_menu();rs=read('r4_robust_points.csv');sched=read('r4_open_loop_schedule.csv');assert len(rs)==6 and len(sched)==720
    for r in rs:
        case,mode=r['case'],r['mode'];geo,k,e,t=(.005,.001,.0001,.01) if case=='tight' else (.02,.005,.001,.05);m=float(r['m']);x=float(r['return_C'])+273.15
        params=[(float(lo(a*(1-geo))),float(hi(a*(1+geo)))) for a in s.MODES[mode]]; model=FlowModel(m,m,mode,dg,menu,params,k,e,t);model.eoserr=e;model.terr=t
        lb,ix,mo,val=fixed(model,x); a=[a for a in sched if a['case']==case and a['mode']==mode];assert len(a)==120 and abs(lb-float(r['guaranteed_W']))<1e-6
        assert np.array_equal(ix,[int(v['cycle_index']) for v in a]) and np.max(abs(mo-np.array([float(v['orc_kg_s']) for v in a])))<1e-9
        assert np.max(abs(val-np.array([float(v['net_lower_W']) for v in a])))<1e-6
    print('PASS six fixed-policy replays; 720 time-step schedule entries')
    f=json.loads((D/'r4_continuum_16_8.json').read_text());c=14/4*s.CP;N=4;L=s.ELL;r=f['r'];er=f['residual_rms_upper_K'];calc=N*math.sqrt(L*c/(2*r))*er;assert calc<=f['axial_coercivity_heat_error_W'] and f['axial_coercivity_heat_error_W']<f['standard_heat_error_W'];assert f['heat_lower_W']<f['trial_mean_heat_W']<f['heat_upper_W']
    # Check analytic erf envelope constants used by the continuum quadrature.
    # 65th omitted term: exact finite Taylor remainder for |x|<=3.5.
    xx=I.mpf('3.5');tail=2/I.sqrt(I.pi)*xx**131/(math.factorial(65)*131);mills=I.exp(-xx**2)/(xx*I.sqrt(I.pi));roundoff=(2/I.sqrt(I.pi))*xx*I.exp(xx**2)*500*I.mpf(2)**(-53)/(1-500*I.mpf(2)**(-53));assert upper(tail+roundoff)<2e-6 and upper(mills)<2e-6
    print('PASS analytic erf truncation, rounding and tail majorants; continuum output arithmetic (full convolution is generated separately)')
    old=max(float(r['all_evap_upper']) for r in coarse); loss=M(s.FIX)+30000*4/(M(s.RHO)*M(s.ETA_W))+M(s.FAN)*30000*4/M(s.RHO);new=upper(M(s.ETA_T)*M(old)-(1-M(s.ETA_T))*loss);assert new<21264
    ri=M(.095);ro=M(.125);dr=I.log(ro/ri)/(2*I.pi)*(1/M(1.5)-1/M(3.));rc=dr/(1/(2*I.pi*ri)+1/(2*I.pi*ro));print('PASS turbine-efficiency universal upper W',new,'contact resistance budget K m/W',lower(dr),'equal area resistance m2 K/W',lower(rc))
    (D/'r4_derived.json').write_text(json.dumps(dict(saturation_cells=len(rows),min_Clapeyron_Pa_K=slope,hot_hydraulic_increment_upper_K=hot_inc,evap_upper_K=max_te,saturation_offset_upper_K=rise,universal_net_upper_W=new,contact_series_resistance_budget_Km_W=lower(dr),equal_contact_area_resistance_budget_m2K_W=lower(rc)),indent=2))
    print('Scope: no global Gibbs minimization or single-phase flash interval certificate; no full continuum or hardware field qualification.')
if __name__=='__main__':main()

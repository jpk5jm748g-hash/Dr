"""Deterministic screening and finite-grid optimization, all SI. Run from any cwd."""
import json,csv,math,os
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.special import exp1
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from eos import sat,tp,flash,at_p,state,TR,DR
BASE=Path(__file__).resolve().parent.parent; DATA=BASE/'data'; FIG=BASE/'figures'; DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
YEAR=365.25*86400; CP=4180.; RHO=980.; MU=.00065; KW=.64; T0=293.15; TC=303.15; DTMIN=5.; N=4; ELL=2000.; RB=.125; DI=.18; DO=.19; DV=.25; SP=100.; ETA_W=.72; ETA_T=.8; ETA_G=.96; ETA_P=.7; ETA_M=.94; FIX=3000.; FAN=.015
MODES={'smooth':(1.5,1.,1.),'twist':(1.5,1.5,1.4),'conductive':(3.,1.,1.),'combined':(3.,1.5,1.4)}
@lru_cache(None)
def cycle(te,sub=32):
    # Condenser saturation temperature 30 C, liquid 3 K subcooled; turbine inlet 3 K superheated.
    te=float(te); pe=sat(te)[0][0]; pc=sat(TC)[0][0]; p2=pe+10000.; p4=pc+10000.; ts2=brentq(lambda t:sat(t)[0][0]-p2,te,te+3); ts4=brentq(lambda t:sat(t)[0][0]-p4,TC,TC+3)
    t1=TC-3; a1=tp(t1,pc,'L'); t2s,a2s=at_p(p2,2,a1[2],t1-1,ts2,'L'); wp=(a2s[1]-a1[1])/ETA_P; h2=a1[1]+wp
    t2,a2,x=flash(pe,1,h2,te); t2p,a2p,xp=flash(p2,1,h2,ts2); assert x==0 and xp==0
    t3=te+3; a3=tp(t3,pe,'V'); _,a4s,x4s=flash(p4,2,a3[2],ts4); wt=ETA_T*(a3[1]-a4s[1]); h4=a3[1]-wt; t4,a4,x4=flash(p4,1,h4,ts4); t4c,a4c,x4c=flash(pc,1,h4,TC)
    if x4<.999: return None
    hl,hv=[s[1] for s in sat(te)]; qin=a3[1]-h2; qout=h4-a1[1]
    # Conservative pinch over each monotone single-phase segment: upper T, lower h.
    tl=np.linspace(t2,te,sub+1); tv=np.linspace(te,t3,9)
    hh=np.r_[[tp(t,pe,'L')[1] for t in tl], [tp(t,pe,'V')[1] for t in tv]]; tt=np.r_[tl,tv]
    assert np.all(np.diff(hh)>0) and np.all(np.diff(tt)>=0)
    denom=a3[1]-hh[:-1]; boundT=tt[1:]
    specific=ETA_G*wt-wp/ETA_M-FAN*qout
    assert min(wp,wt,qin,qout)>0 and abs(qin-qout-wt+wp)<1e-7 and a2p[2]>=a1[2]-1e-7 and a2[2]>=a2p[2]-1e-7 and a4[2]>=a3[2]-1e-7 and a4c[2]>=a4[2]-1e-7
    # Condenser heat entropy exported to 20 C bath must exceed ORC entropy decrease.
    assert qout/T0+a1[2]-a4c[2]>=0
    return dict(te=te,pe=pe,pc=pc,p2=p2,p4=p4,t1=t1,t2=t2,t3=t3,t4=t4,t4c=t4c,h1=a1[1],h2=h2,h3=a3[1],h4=h4,s1=a1[2],s2=a2[2],s3=a3[2],s4=a4[2],s4c=a4c[2],wp=wp,wt=wt,qin=qin,qout=qout,spec=specific,denom=denom,bt=boundT,hh=hh,tt=tt,quality=x4)

def cycles(step=2,sub=32):
    cc=[cycle(float(te+273.15),sub) for te in np.arange(36,121,step)]; return [c for c in cc if c and c['spec']+FAN*c['qin']>0]

def friction(m,d):
    v=m/(RHO*np.pi*d*d/4); re=RHO*v*d/MU; f=(-1.8*np.log10((1e-5/d/3.7)**1.11+6.9/re))**-2
    assert re>=3000
    pr=CP*MU/KW; nu=(f/8)*(re-1000)*pr/(1+12.7*np.sqrt(f/8)*(pr**(2/3)-1)); return v,re,f,nu

def hydraulics(depth,m,mode):
    grout,enh,drag=MODES[mode]; v,re,f,nu=friction(m/N,DI); vv,rev,fv,_=friction(m,DV)
    film=1/(np.pi*KW*nu*enh); wall=np.log(DO/DI)/(2*np.pi*45)+np.log(2*RB/DO)/(2*np.pi*grout); r=wall+film
    dp=(drag*f*ELL/DI+10)*RHO*v*v/2+(fv*2*depth/DV+12)*RHO*vv*vv/2+30000
    ph=dp*m/RHO; return r,dp,ph,ph/ETA_W,re,rev,film,wall

def kernel(t,k,cv,spacing):
    t=np.asarray(t); dist=np.abs(np.arange(N,dtype=float)[:,None]-np.arange(N,dtype=float)[None,:])*spacing; np.fill_diagonal(dist,RB); out=np.zeros((t.size,N,N)); mask=t>0
    out[mask]=exp1(dist[None,:,:]**2/(4*k/cv*t[mask,None,None]))/(4*np.pi*k); return out

@lru_cache(None)
def response(depth,m,mode,steps=120,k=2.7,cv=2.4e6,spacing=SP,years=30,axial=8):
    # Independent axial line-source slices; exact local plug-flow at uniform wall T.
    r,dp,ph,pw,re,rev,film,wall=hydraulics(depth,m,mode); dt=years*YEAR/steps; dz=ELL/axial
    G=kernel(np.arange(steps+1)*dt,k,cv,spacing); dg=np.diff(G,axis=0)
    b=dz/((m/N)*CP); ra=b/(-np.expm1(-b/r)); block=np.eye(N)*ra+dg[0]
    mat=np.kron(np.eye(axial),block)+np.kron(np.tril(np.ones((axial,axial)),-1),b*np.eye(N)); inv=np.linalg.inv(mat)
    q=np.zeros((steps,axial,N)); hist=np.zeros_like(q); ones=np.ones(axial*N)
    for i in range(steps):
        if i: hist[i]=np.einsum('ijk,ilk->lj',dg[1:i+1][::-1],q[:i])
        q[i]=(inv@(ones-hist[i].ravel())).reshape(axial,N)
    assert q.min()>0,(depth,m,mode,axial,q.min())
    residual=q.reshape(steps,-1)@mat.T+hist.reshape(steps,-1)-1; assert np.max(abs(residual))<1e-10
    return q,r,dp,ph,pw,re,rev,film,wall,G,dg,float(np.max(abs(residual)))

@lru_cache(None)
def cap_table(step,sub):
    cc=cycles(step,sub); tgrid=np.arange(300.,480.0001,.05); cap=np.empty((len(cc),len(tgrid)))
    for i,c in enumerate(cc):
        # min of affine functions is concave; linear interpolation is a lower bound.
        cap[i]=np.min((tgrid[:,None]-DTMIN-c['bt'][None,:])/c['denom'][None,:],axis=1)
    return cc,tgrid,cap

def evaluate(depth,m,tin,mode,steps=120,k=2.7,cv=2.4e6,gradient=.03,spacing=SP,step=2,sub=32,axial=8):
    q,r,dp,ph,pw,re,rev,film,wall,G,dg,res=response(depth,m,mode,steps,k,cv,spacing,axial=axial)
    rock=288.15+gradient*depth; delta=rock-tin; assert delta>0
    cells=q*delta; loads=cells.mean(axis=1); qr=loads.sum(axis=1)*ELL; thg=tin+qr/(m*CP); th=thg+ph/(m*CP) # lumped hydraulic heat returned before surface HX
    assert np.max(th)<480 and np.min(th)>300 and np.max(thg)<rock
    cc,tgrid,cap=cap_table(step,sub); mm=np.array([np.minimum((qr+ph)/c['qin'],m*CP*np.maximum(0,np.interp(th,tgrid,cap[i]))) for i,c in enumerate(cc)]).T
    # Explicit hot-end feasibility including interpolation interval boundary; cap last segment already conservative.
    mm*=th[:,None]>=np.array([c['t3']+DTMIN for c in cc])[None,:]
    ix=np.arange(steps)
    arr=lambda key:np.array([c[key] for c in best])
    # Objective must include variable trim fan: add back fan*heat in comparing candidates; reselect if necessary.
    val=mm*np.array([c['spec']+FAN*c['qin'] for c in cc])[None,:]; j=np.argmax(val,axis=1); mo=mm[ix,j]; best=[cc[i] for i in j]
    gross=mo*arr('wt')*ETA_G; orcp=mo*arr('wp')/ETA_M; cond=mo*arr('qout'); heat=mo*arr('qin'); trim=np.maximum(0,qr+ph-heat); cool=FAN*(cond+trim); net=gross-orcp-pw-cool-FIX
    assert np.min(trim)>=0 and np.max(abs(qr+ph-heat-trim))<1e-6
    genloss=mo*arr('wt')*(1-ETA_G); motorloss=orcp-mo*arr('wp'); pump_loss=pw-ph
    reject=cond+trim+genloss+motorloss+pump_loss+cool+FIX
    assert np.max(abs(qr-net-reject))<1e-6
    ex=qr*(1-T0/rock); assert np.max(net-ex)<1e-6
    exw=m*CP*((th-tin)-T0*np.log(th/tin)); assert np.max(net-exw)<1e-6
    pinch=np.array([min(th[i]-mo[i]*best[i]['denom']/(m*CP)-best[i]['bt']) if mo[i]>0 else np.nan for i in ix]); assert np.nanmin(pinch)>=DTMIN-1e-7 if np.any(mo>0) else True
    dz=ELL/axial; b=dz/((m/N)*CP); ra=b/(-np.expm1(-b/r)); cellin=tin+b*(np.cumsum(cells,axis=1)-cells); cellout=cellin+b*cells; wallcells=cellin+ra*cells; wallt=wallcells.mean(axis=1)
    assert np.all(wallcells<=rock+1e-7) and np.all(wallcells>=cellout-1e-8)
    # Entropy increase from local positive-temperature-gradient heat transfer.
    sw=(m/N)*CP*np.log(cellout/cellin); srock=cells*dz/wallcells
    assert np.min(sw-srock)>=-1e-6
    exwall=np.sum(cells*dz*(1-T0/wallcells),axis=(1,2)); assert np.max(net-exwall)<1e-6
    hexit=th-heat/(m*CP); shx=m*CP*np.log(hexit/th)+mo*(arr('s3')-arr('s2')); assert np.min(shx)>=-1e-6
    return dict(depth=depth,m=m,tin=tin,mode=mode,k=k,gradient=gradient,spacing=spacing,steps=steps,step=step,sub=sub,axial=axial,rock=rock,r=r,dp=dp,ph=ph,pw=pw,re=re,rev=rev,film=film,wall=wall,loads=loads,wallt=wallt,qr=qr,th=th,thg=thg,mo=mo,te=arr('te'),heat=heat,cond=cond,trim=trim,cool=cool,gross=gross,orcp=orcp,net=net,ex=ex,exwall=exwall,exw=exw,pinch=pinch,pe=arr('pe'),pc=arr('pc'),reject=reject,genloss=genloss,motorloss=motorloss,pump_loss=pump_loss,ledger=float(np.max(abs(qr-net-reject))),res=res,cycles=best)

def summarize(a):
    mean=lambda key:float(np.mean(a[key])); end=lambda key:float(a[key][-1]); return dict(depth_m=a['depth'],geometry=a['mode'],flow_kg_s=a['m'],inlet_C=a['tin']-273.15,rock_C=a['rock']-273.15,thermal_mean_kW=mean('qr')/1000,thermal_end_kW=end('qr')/1000,net_mean_kW=mean('net')/1000,net_end_kW=end('net')/1000,net_first_kW=float(a['net'][0])/1000,hot_mean_C=mean('th')-273.15,hot_end_C=end('th')-273.15,evap_end_C=end('te')-273.15,eff_pct=100*mean('net')/mean('qr'),resource_exergy_pct=100*mean('net')/mean('ex'),wall_exergy_pct=100*mean('net')/mean('exwall'),water_exergy_pct=100*mean('net')/mean('exw'),pump_kW=a['pw']/1000,dp_kPa=a['dp']/1000,pinch_min_K=float(np.nanmin(a['pinch'])) if np.any(a['mo']>0) else None,ledger_W=a['ledger'],thermal_residual=a['res'])

def writecsv(name,rows):
    with open(DATA/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def main():
    # 4 depths x 4 geometries x 17 flows x 9 return temps, filtered by Trock > Tin; global on finite grid only.
    allrows=[]; winners={}; depths=[1000,2000,3000,4000]; modes=list(MODES); gridm=np.arange(4,37,2); gridt=list(range(30,71,5))
    for d in depths:
        for mode in modes:
            candidates=[]
            for m in gridm:
                for t in gridt:
                    if 15+.03*d<=t: continue
                    a=evaluate(d,float(m),t+273.15,mode); row=summarize(a); allrows.append(row); candidates.append((row['net_mean_kW'],float(m),t+273.15))
            best=max(candidates); winners[d,mode]=evaluate(d,best[1],best[2],mode)
        print('depth',d,[(m,round(summarize(winners[d,m])['net_mean_kW'],3)) for m in modes],flush=True)
    writecsv('all_designs.csv',allrows); rows=[summarize(a) for a in winners.values()]; writecsv('optima.csv',rows)
    # Exergy optimum on same candidate set; denominator distinct from net objective.
    xr=[]
    for d in depths:
        for mode in modes:
            eligible=[r for r in allrows if r['depth_m']==d and r['geometry']==mode]; xr.append(max(eligible,key=lambda r:r['wall_exergy_pct']))
    writecsv('exergy_optima.csv',xr)
    a=winners[2000,'combined']; checks=[]
    for steps,step,sub,axial in [(60,2,16,4),(120,2,32,8),(360,1,64,16),(720,1,128,32)]:
        b=evaluate(2000,a['m'],a['tin'],a['mode'],steps=steps,step=step,sub=sub,axial=axial); checks.append(dict(time_steps=steps,evap_step_C=step,pinch_subdivisions=sub,axial_cells=axial,**summarize(b)))
    writecsv('convergence.csv',checks)
    # Sensitivity at fixed design, not reoptimized.
    sens=[]
    for k in [1.8,2.7,3.6]:
        for grad in [.02,.03,.04,.05]:
            if 288.15+grad*2000<=a['tin']: continue
            b=evaluate(2000,a['m'],a['tin'],a['mode'],k=k,gradient=grad); sens.append(dict(k_W_mK=k,gradient_K_km=grad*1000,**summarize(b)))
    writecsv('sensitivity.csv',sens)
    adaptive=[]
    for k in [1.8,2.7,3.6]:
        for grad in [.02,.03,.04,.05]:
            candidates=[summarize(evaluate(2000,float(m),t+273.15,'combined',k=k,gradient=grad)) for m in gridm for t in gridt if 15+grad*2000>t]
            adaptive.append(dict(k_W_mK=k,gradient_K_km=grad*1000,**max(candidates,key=lambda r:r['net_mean_kW'])))
    writecsv('sensitivity_optimized.csv',adaptive)
    # Separate spacing effects, fixed design.
    writecsv('spacing.csv',[dict(spacing_m=s,**summarize(evaluate(2000,a['m'],a['tin'],a['mode'],spacing=s))) for s in [25.,50.,100.,200.]])
    # Recovery at observation borehole wall using full per-lateral heat history and no post-shutdown extraction.
    q=a['loads']; n=len(q); dt=30*YEAR/n; recovery=[]
    for off in [0,.25,1,5,10,30,100]:
        g=kernel((np.arange(n+1)*dt+off*YEAR),a['k'],2.4e6,a['spacing']); deficit=np.einsum('ijk,ik->j',np.diff(g,axis=0)[::-1],q); recovery.append(dict(shutdown_years=off,wall_deficit_mean_K=float(np.mean(deficit)),wall_deficit_max_K=float(np.max(deficit))))
    writecsv('recovery.csv',recovery)
    # Full time series, one row per interval endpoint; electrical power constant over interval in reduced model.
    hist=[]
    for (d,mode),b in winners.items():
        for i in range(b['steps']):
            hist.append(dict(depth_m=d,geometry=mode,year=(i+1)*30/b['steps'],heat_kW=b['qr'][i]/1000,net_kW=b['net'][i]/1000,hot_C=b['th'][i]-273.15,evap_C=b['te'][i]-273.15,wall_C=np.mean(b['wallt'][i])-273.15,orc_flow_kg_s=b['mo'][i],gross_kW=b['gross'][i]/1000,orc_pump_kW=b['orcp'][i]/1000,primary_pump_kW=b['pw']/1000,cooling_kW=b['cool'][i]/1000,condenser_kW=b['cond'][i]/1000,trim_kW=b['trim'][i]/1000,reject_kW=b['reject'][i]/1000,resource_exergy_kW=b['ex'][i]/1000,wall_exergy_kW=b['exwall'][i]/1000,pinch_K=b['pinch'][i],**{f'q{j+1}_W_m':b['loads'][i,j] for j in range(N)}))
    writecsv('history.csv',hist)
    # Source reference checkpoints, Antoine independent pressure comparison, Clapeyron test.
    tests=[]
    for t,p,rl,rv in [(204.37522332780446,5200.604417487606,11241.231418880436,3.074735633399264),(285.21737666375685,235918.66457981025,9746.103521252493,107.56213723994),(366.82032488300786,1762782.833157211,7631.165618112886,841.296714805156)]:
        l,v=sat(t); err=max(abs(l[0]/p-1),abs(l[3]/rl-1),abs(v[3]/rv-1)); assert err<1e-8; tests.append(dict(T_K=t,reference_p_Pa=p,computed_p_Pa=l[0],max_relative_error=err))
    writecsv('eos_checkpoints.csv',tests); clap=[]
    for t in np.arange(303.15,394,10):
        l,v=sat(float(t)); dp=(sat(float(t+.001))[0][0]-sat(float(t-.001))[0][0])/.002; eq=(v[1]-l[1])/(t*(1/v[3]-1/l[3])/0.0581222); e=abs(dp/eq-1); assert e<1e-6
        ant=1e5*10**(4.3281-1132.108/(t+.918)); clap.append(dict(T_K=t,p_Pa=l[0],Antoine_p_Pa=ant,relative_Antoine_error=l[0]/ant-1,Clapeyron_relative_error=e))
    writecsv('clapeyron.csv',clap)
    # State table at final time for selected reference.
    c=a['cycles'][-1]; state_rows=[dict(state='1',T_C=c['t1']-273.15,p_bar=c['pc']/1e5,h_kJ_kg=c['h1']/1000,s_kJ_kgK=c['s1']/1000),dict(state='2',T_C=c['t2']-273.15,p_bar=c['pe']/1e5,h_kJ_kg=c['h2']/1000,s_kJ_kgK=c['s2']/1000),dict(state='3',T_C=c['t3']-273.15,p_bar=c['pe']/1e5,h_kJ_kg=c['h3']/1000,s_kJ_kgK=c['s3']/1000),dict(state='4',T_C=c['t4']-273.15,p_bar=c['p4']/1e5,h_kJ_kg=c['h4']/1000,s_kJ_kgK=c['s4']/1000),dict(state='4c',T_C=c['t4c']-273.15,p_bar=c['pc']/1e5,h_kJ_kg=c['h4']/1000,s_kJ_kgK=c['s4c']/1000)]; writecsv('states_2km_end.csv',state_rows)
    # Illustrative discounted costs, annual energy integrates model year blocks and availability scales revenue only.
    econ=[]
    for d in depths:
        b=winners[d,'combined']; annually=b['net'].reshape(30,-1).mean(axis=1)/1000; assert len(annually)==30
        for drill in [400.,800.,1500.]:
            capex=drill*(2*d+N*ELL)+2e6+3500*max(0,b['gross'].max()/1000); om=.025*capex; disc=1.08**np.arange(1,31); e=np.sum(annually*8766*.95/disc)/1000
            econ.append(dict(depth_m=d,drilling_USD_m=drill,capex_USD=capex,annual_OM_USD=om,discounted_net_MWh=e,LCOE_USD_MWh=(capex+np.sum(om/disc))/e if e>0 else None))
    writecsv('economics.csv',econ)
    # Endpoint plant equipment sizing (screening only): conservative installed peak HX area with assumed U & minimum approach.
    info=dict(best_2km=summarize(a),geometry_counts=N,lateral_m=ELL,spacing_m=SP,peak_rock_kW=float(a['qr'].max()/1000),peak_orc_heat_kW=float(a['heat'].max()/1000),peak_gross_kW=float(a['gross'].max()/1000),peak_cond_kW=float(a['cond'].max()/1000),peak_trim_kW=float(a['trim'].max()/1000),peak_cooling_kW=float(a['cool'].max()/1000),peak_orc_flow=float(a['mo'].max()),peak_orc_pressure_bar=float(a['pe'].max()/1e5+.1),HX_area_m2=float(a['heat'].max()/(500*DTMIN)),cond_area_m2=float(a['cond'].max()/(400*7)),trim_area_m2=float((a['qr']+a['ph']).max()/(400*(a['tin']-T0))),last_ledger={k:float(a[k][-1]/1000) for k in ['qr','gross','orcp','cool','net','heat','cond','trim','reject','genloss','motorloss']},hydraulic_kW=a['ph']/1000,primary_loss_kW=a['pump_loss']/1000,primary_pump_kW=a['pw']/1000,max_abs_ledger_W=max(r['ledger_W'] for r in allrows),max_thermal_residual=max(r['thermal_residual'] for r in allrows),tested_designs=len(allrows),cycle_options=len(cycles()),min_cycle_pinch=float(min(r['pinch_min_K'] for r in allrows if r['pinch_min_K'] is not None)),max_eos_checkpoint_error=max(x['max_relative_error'] for x in tests),max_clapeyron_error=max(x['Clapeyron_relative_error'] for x in clap))
    (DATA/'summary.json').write_text(json.dumps(info,indent=2)); print(json.dumps(info,indent=2),flush=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150})
    def save(name): plt.tight_layout(); plt.savefig(FIG/(name+'.pdf')); plt.savefig(FIG/(name+'.png'),dpi=160); plt.close()
    plt.figure(figsize=(6.6,3.5));
    for mode in modes: plt.plot(depths,[summarize(winners[d,mode])['net_mean_kW'] for d in depths],marker='o',label=mode)
    plt.axhline(0,color='gray',lw=.6); plt.xlabel('Vertical depth (m)'); plt.ylabel('30-year mean net power (kW)'); plt.legend(ncol=2); plt.grid(alpha=.2); save('depth')
    plt.figure(figsize=(6.6,3.5)); years=np.arange(1,a['steps']+1)*30/a['steps'];
    for mode in modes: plt.plot(years,winners[2000,mode]['net']/1000,label=mode)
    plt.xlabel('Operating time (years)'); plt.ylabel('Net electric output (kW)'); plt.legend(ncol=2); plt.grid(alpha=.2); save('decline')
    plt.figure(figsize=(6.6,3.5)); plt.plot([r['shutdown_years'] for r in recovery],[r['wall_deficit_mean_K'] for r in recovery],marker='o'); plt.xlabel('Time after shutdown (years)'); plt.ylabel('Mean borehole-wall deficit (K)'); plt.grid(alpha=.2); save('recovery')
    plt.figure(figsize=(6.6,3.5));
    for k in [1.8,2.7,3.6]:
        rr=[s for s in adaptive if s['k_W_mK']==k]; plt.plot([s['gradient_K_km'] for s in rr],[s['net_mean_kW'] for s in rr],marker='o',label=f'k = {k} W/m/K')
    plt.axhline(0,color='gray',lw=.7); plt.xlabel('Geothermal gradient (K/km)'); plt.ylabel('30-year mean net power (kW)'); plt.legend(); plt.grid(alpha=.2); save('sensitivity')
    plt.figure(figsize=(6.6,3.5)); h=c['hh']; plt.plot((h-c['h2'])/1000,c['tt']-273.15,label='Isobutane'); plt.plot((h-c['h2'])/1000,a['th'][-1]-a['mo'][-1]*(c['h3']-h)/(a['m']*CP)-273.15,label='Water'); plt.xlabel('ORC specific heat added (kJ/kg)'); plt.ylabel('Temperature (°C)'); plt.legend(); plt.grid(alpha=.2); save('pinch')

if __name__=='__main__': main()

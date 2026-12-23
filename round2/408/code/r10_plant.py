"""R10 pre-FEED numerical screening; no external solver. R9 files retained."""
from pathlib import Path
import json,math,csv,hashlib,platform,sys
import numpy as np
from scipy.special import exp1
from scipy.sparse import diags,eye,kron
from scipy.sparse.linalg import splu
import scipy,study as s
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent; DATA=ROOT/'data'; DESIGN=ROOT/'design'; FIG=ROOT/'figures'
B=json.loads((DESIGN/'basis.json').read_text()); N=4; L=B['lateral_length_m']; D=B['depth_m']; CP=B['water_cp_J_kgK']; RHO=B['water_rho_kg_m3']; YEAR=365.25*86400; M=B['primary_mass_kg_s']; TR=B['return_C']+273.15; ETA=B['primary_pump_efficiency']; FAN=B['fan_W_per_W_rejected']; FIX=B['fixed_electrical_aux_W']; BASE=288.15

def writecsv(name,rows):
 with open(DATA/name,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def flow(m,d):
 v=m/(RHO*np.pi*d*d/4);re=RHO*v*d/B['water_mu_Pas'];f=(-1.8*np.log10((1e-5/d/3.7)**1.11+6.9/re))**-2;pr=CP*B['water_mu_Pas']/B['water_k_W_mK'];nu=(f/8)*(re-1000)*pr/(1+12.7*np.sqrt(f/8)*(pr**(2/3)-1));assert re>3000
 return v,re,f,nu

def hydraulic(m,grout,twist=False):
 di=B['lateral_ID_m'];do=B['lateral_OD_m'];dv=B['vertical_ID_m'];v,re,f,nu=flow(m/N,di);vv,rev,fv,_=flow(m,dv);enh,drag=(1.5,1.4) if twist else (1,1)
 r=np.log(do/di)/(2*np.pi*B['steel_k_W_mK'])+np.log(2*B['bore_radius_m']/do)/(2*np.pi*grout)+1/(np.pi*B['water_k_W_mK']*nu*enh)
 dp=(drag*f*L/di+B['minor_K_lateral'])*RHO*v*v/2+(fv*(2*D+B['header_equivalent_length_m'])/dv+B['minor_K_vertical'])*RHO*vv*vv/2+B['surface_pressure_drop_allowance_Pa'];pw=dp*m/RHO/ETA
 return r,dp,pw,re,rev

def vertical(Tin,m,R,grad,down):
 c=R*m*CP; x=D/c; e=-np.expm1(-x); slope=grad if down else -grad; b=BASE if down else BASE+grad*D
 return Tin+(b-Tin)*e+slope*c*(x-e)

def unbounded(steps,k,cv):
 t=np.arange(steps+1)*30*YEAR/steps;dist=abs(np.arange(N)[:,None]-np.arange(N)[None,:])*B['spacing_m'];dist=dist.astype(float);np.fill_diagonal(dist,B['bore_radius_m']);g=np.zeros((steps+1,N,N));g[1:]=exp1(dist[None]**2/(4*k/cv*t[1:,None,None]))/(4*np.pi*k);return g,0.

def box_kernel(steps,k,cv,dx):
 # Cell-centred finite-volume box with 4 sinks and equivalent-radius correction.
 # NOT an exact cylinder-wall mesh; Dirichlet external temperature.
 nx,ny=round(400/dx),round(100/dx);n=nx*ny;dt=30*YEAR/steps
 def op(n):
  d=np.full(n,2.);d[[0,-1]]=3.;return diags([-np.ones(n-1),d,-np.ones(n-1)],[-1,0,1],format='csc')
 A=k*(kron(eye(ny,format='csc'),op(nx))+kron(op(ny),eye(nx,format='csc')));mass=cv*dx*dx/dt;mat=(A+mass*eye(n,format='csc')).tocsc();lu=splu(mat)
 idx=np.array([int(50/dx)*nx+int(x/dx) for x in [50,150,250,350]]);src=np.zeros((n,N));src[idx,np.arange(N)]=1.;u=np.zeros_like(src);g=np.zeros((steps+1,N,N));res=0.
 for i in range(steps):
  rhs=mass*u+src;u=lu.solve(rhs);g[i+1]=u[idx];res=max(res,float(np.max(abs(mat@u-rhs))))
 corr=math.log(.2*dx/B['bore_radius_m'])/(2*np.pi*k);assert corr>=0 and res<1e-9
 return g,corr

def cycles(tc):
 if tc==30:
  c=np.load(DATA/'r9_cycles.npz');return [dict(te=float(c['te'][i]),qin=float(c['qin'][i].mean()),qout=float(c['qout'][i].mean()),wt=float(c['wt'][i].mean()),wp=float(c['wp'][i].mean()),denom=c['denom'][i],bt=c['bt'][i],pe=s.sat(float(c['te'][i]))[0][0],pc=s.sat(303.15)[0][0]) for i in range(len(c['te']))]
 s.TC=tc+273.15;s.T0=tc+263.15;s.cycle.cache_clear();out=[]
 for te in np.arange(tc+4,tc+26,2):
  try:
   a=s.cycle(float(te+273.15),128)
   if a:out.append(a)
  except (AssertionError,ValueError,RuntimeError):pass
 s.TC=303.15;s.T0=293.15;s.cycle.cache_clear();assert out
 return out
CYC={}

def run(name,steps=120,ax=8,k=2.7,cv=2.4e6,grad=.03,vr=10.,m=M,ret=TR,grout=3.,twist=False,kind='line',dx=2.,tc=30,cap_W=None,save_loads=False):
 if tc not in CYC:CYC[tc]=cycles(tc)
 cc=CYC[tc];c=m*CP;rock=BASE+grad*D;down=vertical(ret,m,vr,grad,True);r,dp,pw,re,rev=hydraulic(m,grout,twist)
 G,corr=unbounded(steps,k,cv) if kind=='line' else box_kernel(steps,k,cv,dx);r+=corr;dg=np.diff(G,axis=0);dz=L/ax;b=dz/(c/N);ra=b/-np.expm1(-b/r)
 mat=np.kron(np.eye(ax),np.eye(N)*ra+dg[0])+np.kron(np.tril(np.ones((ax,ax)),-1),b*np.eye(N));inv=np.linalg.inv(mat);q=np.zeros((steps,ax,N));rows=[];res=0.
 for i in range(steps):
  hist=np.einsum('ijk,ilk->lj',dg[1:i+1][::-1],q[:i]) if i else np.zeros((ax,N));rhs=np.full(ax*N,rock-down)-hist.ravel();q[i]=(inv@rhs).reshape(ax,N)
  rtn=ret; dn=down; qlat=float(q[i].sum()*dz);bottom=dn+qlat/c;hot=vertical(bottom,m,vr,grad,False);qsurf=c*(hot-rtn)
  if cap_W is not None and qsurf>cap_W:
   # Exact affine dependence on return temperature at fixed previous heat history.
   response=inv@np.ones(ax*N);atten=np.exp(-D/(vr*c));dq=-atten*response.sum()*dz;dQ=c*(atten*(atten+dq/c)-1);assert dQ<0
   rtn=ret+(cap_W-qsurf)/dQ;dn=vertical(rtn,m,vr,grad,True);rhs=np.full(ax*N,rock-dn)-hist.ravel();q[i]=(inv@rhs).reshape(ax,N);qlat=float(q[i].sum()*dz);bottom=dn+qlat/c;hot=vertical(bottom,m,vr,grad,False);qsurf=c*(hot-rtn);assert abs(qsurf-cap_W)<1e-6
  res=max(res,float(np.max(abs(mat@q[i].ravel()-rhs))));qvert=qsurf-qlat;assert qsurf>0 and q[i].min()>0 and hot<rock
  best=None
  for j,a in enumerate(cc):
   # No pump-heat recovery; hardware caps and conservative pinch segments.
   rate=max(0.,min(qsurf/a['qin'],float(np.min(c*(hot-5-a['bt'])/a['denom'])),B['ORC_mass_target_kg_s'],B['gross_generator_target_kW']*1000/(.96*a['wt']),B['heater_area_target_m2']*B['heater_U_assumed_W_m2K']*5/a['qin'],B['condenser_area_target_m2']*B['condenser_U_assumed_W_m2K']*7/a['qout'])) if hot>=a['te']+8 else 0.
   gross=.96*a['wt']*rate;orc_p=rate*a['wp']/.94;heat=rate*a['qin'];cond=rate*a['qout'];trim=max(0,qsurf-heat);fan=FAN*(cond+trim);net=gross-orc_p-pw-fan-FIX
   val=(net,rate,j,gross,orc_p,heat,cond,trim,fan)
   if best is None or net>best[0]:best=val
  net,rate,j,gross,orc_p,heat,cond,trim,fan=best;a=cc[j];pinch=min(hot-rate*a['denom']/c-a['bt']) if rate>0 else None;assert pinch is None or pinch>=5-1e-8
  reject=cond+trim+rate*a['wt']*.04+orc_p-rate*a['wp']+pw+fan+FIX
  ledger=qsurf-net-reject;assert abs(ledger)<.02,ledger
  sink=tc+263.15;ex=c*((hot-rtn)-sink*np.log(hot/rtn));assert net<=ex+1e-5
  rows.append(dict(case=name,year=(i+1)*30/steps,heat_lateral_W=qlat,vertical_net_W=qvert,heat_surface_W=qsurf,return_C=rtn-273.15,down_bottom_C=dn-273.15,up_bottom_C=bottom-273.15,hot_surface_C=hot-273.15,evap_C=a['te']-273.15,orc_kg_s=rate,gross_W=gross,orc_pump_W=orc_p,primary_pump_W=pw,fan_W=fan,fixed_W=FIX,net_W=net,heat_ORC_W=heat,condenser_W=cond,trim_W=trim,source_exergy_W=ex,pinch_K=pinch,pressure_high_abs_Pa=a['pe']+10000,ledger_W=ledger))
 assert res<1e-8
 mean=lambda k:float(np.mean([a[k] for a in rows]));peak=lambda k:float(np.max([a[k] for a in rows]));minv=lambda k:float(np.min([a[k] for a in rows]));net=mean('net_W');ex=mean('source_exergy_W');sumr=dict(case=name,steps=steps,axial=ax,cap_W=cap_W,rock_k=k,gradient_K_km=grad*1000,vertical_R=vr,m_kg_s=m,return_C=ret-273.15,condenser_C=tc,model=kind,dx_m=dx if kind=='box' else None,heat_lateral_kW=mean('heat_lateral_W')/1000,heat_surface_kW=mean('heat_surface_W')/1000,vertical_loss_kW=-mean('vertical_net_W')/1000,net_kW=net/1000,first_net_kW=rows[0]['net_W']/1000,last_net_kW=rows[-1]['net_W']/1000,net_thermal_efficiency=net/mean('heat_surface_W'),surface_exergy_efficiency=net/ex,pump_kW=pw/1000,pressure_drop_kPa=dp/1000,Re_lateral=re,Re_vertical=rev,peak_gross_kW=peak('gross_W')/1000,peak_orc_flow=peak('orc_kg_s'),peak_ORC_pump_kW=peak('orc_pump_W')/1000,peak_heat_ORC_kW=peak('heat_ORC_W')/1000,peak_cond_kW=peak('condenser_W')/1000,peak_trim_kW=peak('trim_W')/1000,peak_heat_rejection_kW=max(a['condenser_W']+a['trim_W'] for a in rows)/1000,heater_area_req_m2=peak('heat_ORC_W')/(500*5),cond_area_req_m2=peak('condenser_W')/(400*7),trim_area_req_m2=peak('trim_W')/(400*(ret-sink)),max_pressure_bar=peak('pressure_high_abs_Pa')/1e5,hot_surface_min_C=minv('hot_surface_C'),hot_surface_max_C=peak('hot_surface_C'),min_pinch_K=min((a['pinch_K'] for a in rows if a['pinch_K'] is not None),default=None),max_ledger_W=max(abs(a['ledger_W']) for a in rows),max_thermal_residual_K=res,max_return_C=max(a['return_C'] for a in rows),cooling_capacity_pass=bool(max(a['condenser_W']+a['trim_W'] for a in rows)<=600000),positive_all_steps=bool(min(a['net_W'] for a in rows)>0))
 if save_loads:np.savez_compressed(DATA/'r10_final_loads.npz',q=q,dt=30*YEAR/steps,dz=dz,k=k,cv=cv)
 return sumr,rows

def mechanical():
 out=[];vmax=flow(36,B['vertical_ID_m'])[0];pmax=B['primary_surface_pressure_ceiling_MPa']*1e6+B['rho_pressure_screen_kg_m3']*9.81*D+B['rho_pressure_screen_kg_m3']*B['wave_speed_screen_m_s']*vmax
 for kind in ['lateral','vertical']:
  a=B[kind+'_ID_m']/2+B['corrosion_allowance_m'];b=B[kind+'_OD_m']/2;p=B['bottom_differential_screen_MPa']*1e6;sy=B['steel_yield_assumed_Pa'];thermal=B['steel_E_Pa']*B['steel_alpha_K_inv']*B['design_deltaT_K'];vm=0
  for pi,po in [(p,0),(0,p)]:
   A=(pi*a*a-po*b*b)/(b*b-a*a);C=a*a*b*b*(pi-po)/(b*b-a*a)
   for rr in [a,b]:
    sr=A-C/rr**2;sh=A+C/rr**2
    for sa in [A-thermal,A+thermal]:vm=max(vm,math.sqrt(((sr-sh)**2+(sh-sa)**2+(sa-sr)**2)/2))
  out.append(dict(section=kind,ID_mm=B[kind+'_ID_m']*1000,OD_mm=B[kind+'_OD_m']*1000,remaining_wall_mm=(b-a)*1000,pressure_screen_MPa=p/1e6,max_VM_with_axial_restraint_MPa=vm/1e6,screen_allowable_MPa=sy/2/1e6,pass_screen=bool(vm<sy/2)))
 volume=math.pi/4*(B['vertical_ID_m']**2*(2*D+B['header_equivalent_length_m'])+B['lateral_ID_m']**2*N*L);dv=volume*4e-4*60;gas=dv/(1-.5/.8);return dict(pressure_worst_abs_MPa=pmax/1e6,pressure_envelope_pass=bool(pmax<25e6),water_inventory_m3=volume,water_expansion_m3=dv,ideal_isothermal_gas_volume_m3=gas,pipe_checks=out,scope='Lame uniform pressure and axial thermal restraint; no collapse, ovality, fatigue, connection, geomechanical or code certification')

def main():
 cases=[];hist=[]
 def add(name,**kw):
  a,b=run(name,**kw);cases.append(a);hist.extend(b);print(name,round(a['heat_surface_kW'],4),round(a['net_kW'],5),flush=True);return a
 add('base_120x8');add('base_240x16',steps=240,ax=16);fine=add('base_480x24',steps=480,ax=24)
 for dx,st,ax in [(2.,120,8),(1.,120,8),(1.,240,16)]:add(f'box_dx{dx}_n{st}',kind='box',dx=dx,steps=st,ax=ax)
 add('smooth_grout',grout=1.5);add('hypothetical_full_twist',twist=True);add('low_conductivity',k=1.8);add('high_conductivity',k=3.6);add('low_gradient',grad=.025);add('high_gradient',grad=.035);add('insulation_degraded',vr=2.);add('insulation_idealized',vr=1000.);add('hot_sink',tc=40);add('compound_adverse',k=1.8,grad=.025,vr=2.,tc=40)
 for m in [10.,12.,14.,16.,18.]:
  for ret in [55.,56.,57.,58.,59.]:add(f'control_m{m}_T{ret}',m=m,ret=ret+273.15)
 best=max((a for a in cases if a['case'].startswith('control_')),key=lambda a:a['net_kW']);add('best_grid_refined',steps=480,ax=24,m=best['m_kg_s'],ret=best['return_C']+273.15)
 cap=json.loads((DESIGN/'control_revision.json').read_text())['surface_heat_cap_W']
 for m in [13.,13.5,14.,14.5,15.,15.5,16.]:
  for ret in [56.75,57.,57.25,57.5]:add(f'cap_m{m}_T{ret}',steps=480,ax=24,m=m,ret=ret+273.15,cap_W=cap)
 bestcap=max((a for a in cases if a['case'].startswith('cap_m')),key=lambda a:a['net_kW']);opt=add('final_capped_960x32',steps=960,ax=32,m=bestcap['m_kg_s'],ret=bestcap['return_C']+273.15,cap_W=cap)
 add('high_gradient_capped',steps=480,ax=24,grad=.035,cap_W=cap);add('hot_sink_capped',steps=480,ax=24,tc=40,cap_W=cap);add('base_capped_480x24',steps=480,ax=24,cap_W=cap)
 mech=mechanical();writecsv('r10_cases.csv',cases);writecsv('r10_history.csv',hist);econ=[]
 for rate in B['drill_cost_USD_m']:
  cap=rate*(2*D+N*L+B['header_equivalent_length_m'])+B['surface_capex_USD'];ann=opt['net_kW']*8766*B['availability'];rows=[a for a in hist if a['case']=='final_capped_960x32'];annual=np.array([a['net_W'] for a in rows]).reshape(30,-1).mean(1)/1000*8766*B['availability'];df=(1+B['discount'])**np.arange(1,31);de=np.sum(annual/df);cost=cap+np.sum(cap*B['OandM_fraction']/df);econ.append(dict(drilling_USD_m=rate,capex_USD=cap,mean_annual_kWh=ann,discounted_energy_kWh=de,LCOE_USD_kWh=cost/de if de>0 else None))
 writecsv('r10_economics.csv',econ)
 tests=[]
 for mask in range(256):
  inputs=[bool(mask&(1<<i)) for i in range(8)];permit=all(inputs);heat_enable=permit;trip=not permit;assert (not trip and heat_enable) if mask==255 else (trip and not heat_enable);tests.append(dict(mask=mask,heat_enable=heat_enable,trip=trip))
 writecsv('r10_interlock_truth.csv',tests)
 result=dict(design_sha256=hashlib.sha256((DESIGN/'basis.json').read_bytes()).hexdigest(),base=fine,grid_best=best,grid_best_refined=opt,capped_grid_best=bestcap,mechanical=mech,economics=econ,cases=len(cases),time_rows=len(hist),max_ledger_W=max(a['max_ledger_W'] for a in cases),max_residual_K=max(a['max_thermal_residual_K'] for a in cases),interlock_logic_patterns=len(tests),environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()))
 (DATA/'r10_summary.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2),flush=True)
 plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
 for metric,ylabel,fn in [('net_W','Net export (kW)','r10_power'),('heat_surface_W','Surface heat (kW)','r10_heat')]:
  fig,ax=plt.subplots(figsize=(6.7,3.5))
  for n in ['base_480x24','box_dx1.0_n240','smooth_grout','hot_sink','final_capped_960x32']:
   z=[a for a in hist if a['case']==n];ax.plot([a['year'] for a in z],[a[metric]/1000 for a in z],label=n.replace('_',' '))
  ax.set(xlabel='Operating time (years)',ylabel=ylabel);ax.legend(fontsize=8);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(FIG/(fn+'.pdf'));plt.close(fig)
if __name__=='__main__':main()

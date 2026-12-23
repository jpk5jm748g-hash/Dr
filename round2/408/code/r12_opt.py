"""Expanded finite EOS menu, numerical continuous-flow search; exact-in-real-arithmetic fixed-flow breakpoint candidates. Not interval validated."""
import numpy as np, json, time
import study as s, r10_plant as p
from r11_optimize import model, lower_hull, candidates
D=p.DATA; TREF=328.15

def menus():
 old=p.cycles(30); cc=list(old); seen={a['te'] for a in cc}; rows=[]
 for te in np.arange(49,56.001,.25)+273.15:
  if float(te) in seen:continue
  a=s.cycle(float(te),128)
  if a is not None:
   cc.append(a);rows.append({k:float(a[k]) for k in ('te','pe','pc','qin','qout','wt','wp','quality')})
 p.writecsv('r12_new_eos_cycles.csv',rows);np.savez_compressed(D/'r12_menu.npz',te=[a['te'] for a in cc],qin=[a['qin'] for a in cc],qout=[a['qout'] for a in cc],wt=[a['wt'] for a in cc],wp=[a['wp'] for a in cc],den=np.concatenate([a['denom'] for a in cc]),bt=np.concatenate([a['bt'] for a in cc]),lengths=[len(a['bt']) for a in cc]);return old,cc

def prep(cc):
 out=[]
 for a in cc:
  gain=.96*a['wt']-a['wp']/.94+p.FAN*(a['qin']-a['qout']);cap=min(p.B['ORC_mass_target_kg_s'],p.B['gross_generator_target_kW']*1000/(.96*a['wt']),p.B['heater_area_target_m2']*p.B['heater_U_assumed_W_m2K']*5/a['qin'],p.B['condenser_area_target_m2']*p.B['condenser_U_assumed_W_m2K']*7/a['qout']);h,z=lower_hull(list(zip(1/a['denom'],(-5-a['bt'])/a['denom'])));out.append((np.array(h),np.array(z),gain,cap,a['qin'],a['te']))
 return out

def evaluate(z,m,xx,menu):
 H,T,pw,l,u=z;xx=np.asarray(xx);C=m*p.CP;Q=H[:,0,None]*xx+H[:,1,None];hot=TREF+xx+Q/C;best=np.zeros_like(Q)
 for lines,st,g,cap,qi,te in menu:
  ix=np.searchsorted(st,hot,side='right')-1;lim=C*(lines[ix,0]*hot+lines[ix,1]);mass=np.maximum(0,np.minimum(np.minimum(Q/qi,cap),lim));mass=np.where(hot>=te+8,mass,0.);best=np.maximum(best,g*mass)
 val=best-p.FAN*Q-pw-p.FIX;ex=C*((hot-(TREF+xx))-293.15*np.log(hot/(TREF+xx)))
 return val.mean(0),Q.mean(0),ex.mean(0)

def main():
 old,cc=menus();gs=[np.load(D/(n+'.npz'))['G'] for n in ['wall_64_240','wall_48_240_layered']];menu=prep(cc);rows=[];print('menu',len(old),len(cc),flush=True)
 def at(m,step=.04,full=False):
  zz=[model(g,m) for g in gs];l=max(z[3] for z in zz)
  if l>4:return
  if full:
   # The union of per-cycle breakpoints bounds each scenario's own maximum.
   # Also include explicit hot-end threshold; robust optimum has independent-scenario upper.
   parts=[np.array([l,4.])]
   for H,T,pw,_,u in zz:
    x,_=candidates(H,T,m,l,4.,cc);parts.append(x)
    for a in cc:
     mask=T[:,0]!=0;gate=(a['te']+8-T[mask,1])/T[mask,0];parts.append(gate[(gate>l)&(gate<4)])
   xx=np.unique(np.concatenate(parts));xx=np.union1d(xx,np.linspace(l,4,1001))
  else:xx=np.linspace(l,4,max(2,int(np.ceil((4-l)/step))+1))
  val=[evaluate(z,m,xx,menu) for z in zz];power=np.stack([v[0] for v in val]);r=np.min(power,axis=0);j=int(np.argmax(r));jn=int(np.argmax(power[0]));row=dict(m_kg_s=m,return_C=55+xx[j],robust_W=r[j],homogeneous_W=power[0,j],layered_W=power[1,j],nominal_return_C=55+xx[jn],nominal_W=power[0,jn],hom_exergy_pct=100*np.max(power[0]/val[0][2]),layer_exergy_pct=100*np.max(power[1]/val[1][2]),cap_return_min_C=55+l,n_return_points=len(xx),breakpoint_union=full,robust_upper_at_fixed_m_W=min(power[0].max(),power[1].max()) if full else None);rows.append(row)
 for m in np.linspace(10,18,17):at(float(m))
 for key in ('nominal_W','robust_W'):
  m0=max(rows,key=lambda r:r[key])['m_kg_s']
  for m in np.linspace(max(10,m0-.3),min(18,m0+.3),7):at(float(m),.008)
 # Full breakpoint evaluation omitted for expanded menu; numerical search only.
 p.writecsv('r12_flow_search.csv',rows);low={key:max(rows,key=lambda r:r[key]) for key in ('nominal_W','robust_W','hom_exergy_pct','layer_exergy_pct')};print(json.dumps(low,indent=2),flush=True)
 out={'menu_count':len(cc),'old_menu_count':len(old),'evaluated_flow_records':len(rows),'return_points_total':sum(r['n_return_points'] for r in rows),'search':low,'scope':'feasible floating-point finite menu search; no continuous-flow or continuous-EOS global upper'};(D/'r12_opt.json').write_text(json.dumps(out,indent=2))
 hist=[];summ=[];oldK=p.unbounded;oldC=p.CYC.copy();p.CYC[30]=cc
 for key in ['nominal_W','robust_W']:
  row=low[key];ret=row['nominal_return_C'] if key=='nominal_W' else row['return_C'];m=row['m_kg_s']
  for g,name in zip(gs,['homogeneous','layered']):
   p.unbounded=lambda st,k,cv:(g,0.);a,h=p.run(key+'_'+name,steps=240,ax=16,m=m,ret=ret+273.15,cap_W=None);hist.extend(h);summ.append(a);assert max(v['heat_surface_W'] for v in h)<550000.00001
   target=row['nominal_W'] if key=='nominal_W' and name=='homogeneous' else row['homogeneous_W'] if key=='robust_W' and name=='homogeneous' else row['layered_W'] if key=='robust_W' else a['net_kW']*1000;assert abs(a['net_kW']*1000-target)<1e-5
 p.unbounded=oldK;p.CYC=oldC;p.writecsv('r12_dispatch_history.csv',hist);p.writecsv('r12_dispatch_summary.csv',summ)
if __name__=='__main__':main()

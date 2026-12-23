"""Asymmetric four-branch MOC, alternate ideal stress screen and first-order buoyancy head.
No cavitation/FSI, nonlinear collapse, or site-specific safety claim."""
import numpy as np, json, math, csv
from scipy.optimize import brentq
import r10_plant as p
from r11_integrity import surge
import r11_wall as w
D=p.DATA;B=json.load(open(p.DESIGN/'r12_basis.json'));rho=p.RHO;g=9.81

def network(m,a,close,dx,mode,asym=True,duration=90.):
    L0,L1=2300.,2000.; n0,n1=round(L0/dx),round(L1/dx); dt=dx/a; Q0=m/rho; A0=np.pi*.25**2/4; A1=np.pi*.18**2/4; Z0=rho*a/A0; Z1=rho*a/A1
    mul=np.array([.8,1,1.2,1.4]) if asym else np.ones(4)
    fv=p.flow(m,.25)[2];r0=rho*(fv/.25+6/L0)/(2*A0*A0);rd=r0+30000/(Q0**2*L0);ru=r0
    # Nonlinear steady branch friction, using the same Haaland relation as the base model.
    def base_r(q,i):return rho*(mul[i]*p.flow(max(q*rho,0.5),.18)[2]/.18+10/L1)/(2*A1*A1)
    def q_of_h(h,i):return brentq(lambda q:base_r(q,i)*L1*q*q-h,0,Q0*2)
    h=brentq(lambda h:sum(q_of_h(h,i) for i in range(4))-Q0,0,max(base_r(Q0,i)*L1*Q0**2 for i in range(4)));qb=np.array([q_of_h(h,i) for i in range(4)]);rb=np.array([base_r(q,i) for i,q in enumerate(qb)])
    base=5e5;head=(rd+ru)*L0*Q0**2+h;pn=base+ru*L0*Q0**2+h;pj=base+ru*L0*Q0**2
    P0=np.linspace(base+head,pn,n0+1);Qd=np.full(n0+1,Q0);Pb=np.array([np.linspace(pn,pj,n1+1) for _ in range(4)]);Qb=np.repeat(qb[:,None],n1+1,axis=1);P1=np.linspace(pj,base,n0+1);Qu=np.full(n0+1,Q0)
    z0=np.minimum(np.linspace(0,L0,n0+1),2000);z1=z0[::-1];hist=[];err=0.;event=None;lo=1e99;hi=-1e99
    def flow_at(pplus,pj,K):
        d=pplus-pj;return 2*d/(Z1+np.sqrt(Z1**2+4*K*np.abs(d)))
    for k in range(round(duration/dt)+1):
        t=k*dt;pa0=P0+rho*g*z0;pa1=P1+rho*g*z1;pab=Pb+rho*g*2000;mn=min(pa0.min(),pa1.min(),pab.min());mx=max(pa0.max(),pa1.max(),pab.max());lo=min(lo,mn);hi=max(hi,mx);hist.append([t,P0[0],P1[-1],*Qb[:,-1],mn,mx])
        if mn<40000:event=t;break
        if k==round(duration/dt):break
        def chars(P,Q,Z,r):return P[...,:-1]+Z*Q[...,:-1]-r*dx*Q[...,:-1]*abs(Q[...,:-1]),P[...,1:]-Z*Q[...,1:]+r*dx*Q[...,1:]*abs(Q[...,1:])
        cp0,cm0=chars(P0,Qd,Z0,rd);cpb,cmb=chars(Pb,Qb,Z1,rb[:,None]);cp1,cm1=chars(P1,Qu,Z0,ru)
        for P,Q,cp,cm,Z in [(P0,Qd,cp0,cm0,Z0),(Pb,Qb,cpb,cmb,Z1),(P1,Qu,cp1,cm1,Z0)]:P[...,1:-1]=(cp[...,:-1]+cm[...,1:])/2;Q[...,1:-1]=(cp[...,:-1]-cm[...,1:])/(2*Z)
        t1=t+dt;frac=max(0.,1-t1/max(close,dt));P0[0]=base+head*(frac if mode=='pump_trip' else 1.);Qd[0]=(P0[0]-cm0[0])/Z0
        pn=(cp0[-1]/Z0+np.sum(cmb[:,0])/Z1)/(1/Z0+4/Z1);P0[-1]=pn;Qd[-1]=(cp0[-1]-pn)/Z0;Pb[:,0]=pn;Qb[:,0]=(pn-cmb[:,0])/Z1;err=max(err,abs(Qd[-1]-Qb[:,0].sum()))
        K=np.zeros(4)
        if mode=='branch_restriction':K[0]=20*h/qb[0]**2*(1-frac)
        if not np.any(K):pj=(np.sum(cpb[:,-1])/Z1+cm1[0]/Z0)/(4/Z1+1/Z0);q=(cpb[:,-1]-pj)/Z1
        else:
            f=lambda j:float(flow_at(cpb[:,-1],j,K).sum()-(j-cm1[0])/Z0)
            pj=brentq(f,min(cpb[:,-1].min(),cm1[0])-1.,max(cpb[:,-1].max(),cm1[0])+1.,xtol=1e-6);q=flow_at(cpb[:,-1],pj,K)
        Qb[:,-1]=q;Pb[:,-1]=cpb[:,-1]-Z1*q;P1[0]=pj;Qu[0]=(pj-cm1[0])/Z0;err=max(err,abs(q.sum()-Qu[0]))
        if mode=='return_close':Qu[-1]=Q0*frac;P1[-1]=cp1[-1]-Z0*Qu[-1]
        else:P1[-1]=base;Qu[-1]=(cp1[-1]-base)/Z0
    assert err<1e-9
    return dict(flow_kg_s=m,wave_m_s=a,close_s=close,dx_m=dx,mode=mode,asymmetric=asym,min_abs_MPa=lo/1e6,max_abs_MPa=hi/1e6,vapor_screen_fail=event is not None,first_event_s=event,junction_mass_residual_m3_s=err,initial_branch_min_kg_s=qb.min()*rho,initial_branch_max_kg_s=qb.max()*rho),np.array(hist)

def stress_alt():
 alt=B['high_differential_alternative'];rows=[];E=2e11;sig=E*12e-6*60
 for name,di,do in [('lateral',*alt['lateral_ID_OD_m']),('carrier',*alt['vertical_carrier_ID_OD_m']),('jacket',*alt['vacuum_jacket_ID_OD_m'])]:
  a=di/2+.002;b=do/2;coeff=math.sqrt(3)*b*b/(b*b-a*a);pmax=math.sqrt(225e6**2-sig**2)/coeff;vm=math.hypot(coeff*53e6,sig);rows.append(dict(section=name,ID_m=di,OD_m=do,uniform_differential_MPa=53,stress_MPa=vm/1e6,allowable_MPa=225,ideal_limit_MPa=pmax/1e6,pass_ideal=vm<=225e6))
 p.writecsv('r12_pressure_alternative.csv',rows)
 r1=alt['vertical_carrier_ID_OD_m'][1]/2;r2=alt['vacuum_jacket_ID_OD_m'][0]/2;eps=alt['emissivity'];G=2*np.pi*r1*5.670374419e-8*4*348.15**3/(1/eps+r1/r2*(1/eps-1));R=1/(G+alt['other_conductance_W_mK']);(D/'r12_insulation_alt.json').write_text(json.dumps(dict(radiation_upper_W_mK=G,resistance_lower_K_m_W=R),indent=2));return rows,R

def buoyancy():
 # Exact integral of prescribed vertical plug-flow temperature with linear rock geotherm.
 def avg(Tin,m,down):
  C=10*m*p.CP;D0=p.D;grad=.03 if down else -.03;base=p.BASE if down else p.BASE+.03*D0;x=D0/C;phi=-np.expm1(-x)/x
  return base+grad*(D0/2-C)+(Tin-base+grad*C)*phi
 h=list(csv.DictReader(open(D/'r12_dispatch_history.csv')));rows=[]
 for r in h:
  if not r['case'].startswith('robust_W'):continue
  m=14.;td=avg(float(r['return_C'])+273.15,m,True);tu=avg(float(r['up_bottom_C'])+273.15,m,False);dp=p.hydraulic(m,3)[1]
  for beta in B['buoyancy_screen']['beta_K_inv']:
   head=rho*g*p.D*beta*(tu-td);rows.append(dict(case=r['case'],year=r['year'],beta_K_inv=beta,down_mean_C=td-273.15,up_mean_C=tu-273.15,buoyant_head_Pa=head,constant_density_loss_Pa=dp,residual_pump_head_Pa=dp-head,first_order_pump_electric_W=max(0.,dp-head)*m/rho/p.ETA,throttle_head_if_positive_Pa=max(0.,head-dp)))
 p.writecsv('r12_buoyancy_history.csv',rows);summ=[]
 for k in sorted({(r['case'],r['beta_K_inv']) for r in rows}):
  rr=[r for r in rows if (r['case'],r['beta_K_inv'])==k];summ.append(dict(case=k[0],beta_K_inv=k[1],mean_buoyant_head_kPa=np.mean([r['buoyant_head_Pa'] for r in rr])/1000,mean_first_order_pump_W=np.mean([r['first_order_pump_electric_W'] for r in rr]),fraction_head_ge_loss=np.mean([r['residual_pump_head_Pa']<=0 for r in rr])))
 p.writecsv('r12_buoyancy_summary.csv',summ);return summ

def main():
 rows=[];raw={}
 for m in [14.,18.]:
  for a in [900.,1200.,1500.]:
   for mode,close in [('return_close',0.),('return_close',30.),('pump_trip',30.),('branch_restriction',30.)]:
    z,h=network(m,a,close,25.,mode);rows.append(z);raw[f'case_{len(rows):02d}']=h
 for a in [900.,1200.,1500.]:
  for mode in ['return_close','pump_trip','branch_restriction']:
   z,h=network(18.,a,30.,10.,mode);rows.append(z);raw[f'case_{len(rows):02d}']=h
 p.writecsv('r12_network_cases.csv',rows);np.savez_compressed(D/'r12_network_history.npz',**raw);print('network',len(rows),sum(len(h) for h in raw.values()),'events',sum(z['vapor_screen_fail'] for z in rows),'protected min',min(z['min_abs_MPa'] for z in rows if z['close_s']==30),'max junction',max(z['junction_mass_residual_m3_s'] for z in rows),flush=True)
 print('stress',stress_alt(),flush=True);print('buoyancy',buoyancy(),flush=True)
 # Alternative wall radius and pipe OD; same site model, no change to R11 inputs on disk.
 oldR=w.R;old=p.unbounded;oldB=p.B.copy();w.R=.18;p.B['lateral_OD_m']=.28;p.B['bore_radius_m']=.18;G,meta,x,tri,u,free=w.kernel(48,3,240,False);p.unbounded=lambda st,k,cv:(G,0.);a,h=p.run('R12_53MPa_alt',steps=240,ax=16,m=14,ret=330.29359377207535,cap_W=550000);p.B.clear();p.B.update(oldB);w.R=oldR;p.unbounded=old;np.savez_compressed(D/'r12_alt_wall.npz',G=G,x=x,tri=tri,last_u=u,free=free);p.writecsv('r12_alt_history.csv',h);p.writecsv('r12_alt_summary.csv',[a]);(D/'r12_alt_meta.json').write_text(json.dumps(meta,indent=2));print('alt',a['net_kW'],a['heat_surface_kW'],flush=True)
if __name__=='__main__':main()

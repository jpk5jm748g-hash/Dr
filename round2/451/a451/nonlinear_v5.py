"""Reduced causal nonlinear heave + linear tilt; finite reaction carriage, not full nonlinear hydrodynamics.
Preselected V4 sea-state bank. Same policy and wave realizations for both shapes and support models.
Local RK4 implemented with Numba. SI units. Relative stroke and speed are monitored, not enforced.
"""
import json,csv, numpy as np
from pathlib import Path
from numba import njit
from broadband_v4 import spec,counts,H,T
p=Path(__file__).resolve().parent
fits=json.loads((p/'radiation_fit_v5.json').read_text()); geom=json.loads((p/'geometry_comparison_v4.json').read_text());m0=geom['displacement_mass_kg']; eta=.88
Fcap=500e3;Pcap=250e3/eta; D=1e4
station=np.stack([np.ones(3),np.cos(np.arange(3)*2*np.pi/3),np.sin(np.arange(3)*2*np.pi/3)],axis=1)
# support mass, stiffness, damping for three work-normalized coordinates
Mr=np.array([2e5,1e5,1e5]); Kr=np.array([3e6,1.5e6,1.5e6]);Dr=np.array([1e5,5e4,5e4])
@njit
def hydro(q,K,a,kind):
 x=min(abs(q),a)
 if kind==0:
  h=K*.5*(x*np.sqrt(max(0.,1-(x/a)**2))+a*np.arcsin(x/a)); u=abs(q)*h-K*a*a/3*(1-max(0.,1-(x/a)**2)**1.5)
 else:
  h=K*(x-x**3/(3*a*a));u=K*(x*x/2-x**4/(12*a*a))+(abs(q)-x)*h
 return np.sign(q)*h,u
@njit
def calc(y,force,M,K,a,kind,support,hh,pp,weights,om,ga,idx):
 n=len(weights);out=np.zeros_like(y);q=y[:3];v=y[3:6];qr=y[6:9];vr=y[9:12];x=y[12:12+n];z=y[12+n:12+2*n]; rel=station@(v-vr);u=hh*np.mean(rel)+pp*(rel-np.mean(rel));powr=np.dot(u,rel);alpha=min(1., Fcap/max(1e-20,np.max(np.abs(u))),Pcap/max(1e-20,powr));u*=alpha;power=np.dot(u,rel);f=station.T@u
 rad=np.zeros(3);rd=0.
 for j in range(n):
  rad[idx[j]]+=weights[j]*z[j];rd+=2*ga[j]*weights[j]*z[j]**2
 fh=K*q;fh[0]=hydro(q[0],K[0],a,kind)[0];out[:3]=v;out[3:6]=(force-fh-f-D*v-rad)/M
 if support:
  out[6:9]=vr;out[9:12]=(f-Kr*qr-Dr*vr)/Mr
 out[12:12+n]=z;out[12+n:12+2*n]=v[idx]-2*ga*z-om**2*x
 out[-4]=force@v;out[-3]=D*(v@v)+rd+Dr@(vr*vr);out[-2]=power;out[-1]=eta*power
 return out, np.max(np.abs(station@(q-qr))),np.max(np.abs(rel)),np.max(np.abs(u)),power,alpha
@njit
def energy(y,M,K,a,kind,weights,om):
 n=len(weights);q=y[:3];v=y[3:6];qr=y[6:9];vr=y[9:12];x=y[12:12+n];z=y[12+n:12+2*n]
 return .5*(M@(v*v)+K[1:]@(q[1:]*q[1:])+Mr@(vr*vr)+Kr@(qr*qr)+weights@(z*z+om**2*x*x))+hydro(q[0],K[0],a,kind)[1]
@njit
def run(F,dt,M,K,a,kind,support,hh,pp,weights,om,ga,idx):
 n=len(weights);y=np.zeros(16+2*n);mx=np.zeros(6);burn=int(round(300/dt));E0=0.;led0=np.zeros(4);sat=0
 for j in range((len(F)-1)//2):
  k1,q,v,u,powr,alpha=calc(y,F[2*j],M,K,a,kind,support,hh,pp,weights,om,ga,idx);k2=calc(y+.5*dt*k1,F[2*j+1],M,K,a,kind,support,hh,pp,weights,om,ga,idx)[0];k3=calc(y+.5*dt*k2,F[2*j+1],M,K,a,kind,support,hh,pp,weights,om,ga,idx)[0];k4=calc(y+dt*k3,F[2*j+2],M,K,a,kind,support,hh,pp,weights,om,ga,idx)[0]
  y+=dt/6*(k1+2*k2+2*k3+k4)
  if j==burn-1:E0=energy(y,M,K,a,kind,weights,om);led0=y[-4:].copy()
  if j>=burn:
   mx[0]=max(mx[0],q);mx[1]=max(mx[1],v);mx[2]=max(mx[2],u);mx[3]=max(mx[3],powr);mx[4]=max(mx[4],abs(y[0]));mx[5]=max(mx[5],np.max(np.abs(y[6:9])));sat+=alpha<1.-1e-12
 E1=energy(y,M,K,a,kind,weights,om);led=y[-4:]-led0;res=abs(E1-E0-led[0]+led[1]+led[2])/max(1.,abs(led[0]));return np.concatenate((led/1200,mx,np.array([res,sat/(1200/dt)])))
def setup(kind):
 key=['torus','ellipsoid'][kind]; h=json.loads((p/['hydro_v4.json','hydro_ellipsoid_v4.json'][kind]).read_text()); hh=[]
 for m,j in [(0,0),(1,1)]:hh.append(sorted([q for q in h if q['d']==.15 and q['m']==m],key=lambda q:q['f']))
 f=np.array([q['f'] for q in hh[0]]);F=np.array([[complex(q['F_re'][j],q['F_im'][j]) for q in h] for h,j in zip(hh,[0,1])]);m=np.array(geom[key+'_modal_mass'])[[0,1,1]];K=np.array(geom[key+'_stiffness'])[[0,1,1]];a=[1.5,geom['ellipsoid_half_height_m']][kind];fit=[fits[key][i] for i in [0,1,1]];m+=np.array([q['minf'] for q in fit]);weights=np.concatenate([q['a'] for q in fit]);om=np.concatenate([q['om'] for q in fit]);ga=np.concatenate([q['gamma'] for q in fit]);idx=np.concatenate([np.full(len(q['a']),i,dtype=np.int64) for i,q in enumerate(fit)]);assert all(q['b0']==0 for q in fit)
 return f,F,m,K,a,weights,om,ga,idx
if __name__=='__main__':
 cells=[r for r in csv.DictReader((p/'broadband_matrix_v4.csv').open()) if int(r['selected_bank_index'])>=0 and float(r['reconstructed_count'])>0];rows=[]
 for kind in [0,1]:
  f,F,M,K,a,weights,om,ga,idx=setup(kind)
  for cell in cells:
   t,hs,count,hh,pp=[float(cell[z]) for z in ['APD_s','Hs_m','reconstructed_count','station_heave_damping','station_differential_damping']];S=spec(f,t,hs)
   for seed,ang in [(19,0.),(71,np.pi/6)]:
    rng=np.random.default_rng(seed);amp=np.sqrt(S)*(rng.standard_normal(len(f))+1j*rng.standard_normal(len(f)))
    for dt in [.10,.05]:
     times=np.arange(round(1500*2/dt)+1)*dt/2;wave= (F*amp)@np.exp(-2j*np.pi*f[:,None]*times[None,:]);force=np.c_[wave[0].real,wave[1].real*np.cos(ang),wave[1].real*np.sin(ang)].copy()
     for support in [0,1]:
      z=run(force,dt,M,K,a,kind,support,hh,pp,weights,om,ga,idx)
      keys=['mean_wave_W','mean_diss_W','mean_PTO_W','mean_electric_W','peak_station_travel_m','peak_station_speed_m_s','peak_station_force_N','peak_PTO_W','peak_heave_m','peak_support_coordinate_m','work_rel_residual','saturation_fraction']
      rows.append(dict(kind=['torus','ellipsoid'][kind],support=['fixed','finite'][support],APD_s=t,Hs_m=hs,count=count,seed=seed,dt=dt,**dict(zip(keys,z))))
   print(kind,t,hs,flush=True)
  (p/'nonlinear_v5.json').write_text(json.dumps(rows,indent=2))
 with (p/'nonlinear_v5.csv').open('w') as o: wr=csv.DictWriter(o,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)

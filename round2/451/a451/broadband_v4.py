#!/usr/bin/env python3
"""Frequency-resolved, stationary Gaussian passive-control benchmark. All SI.
No future wave measurements, no tuning stiffness, no claim of storm survival or field AEP.
Frequency nodes are a finite Gaussian spectral model; trapezoidal weights normalize moments.
"""
import json,csv
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,linprog
from scipy.special import ndtr,gammainc,gammaincc,j0
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
hyd=json.loads((p/'hydro_v4.json').read_text());counts=np.loadtxt(p/'noaa_counts_reconstruction.csv',delimiter=',');N=counts.sum()
H=np.array([.2,.95,1.95,2.95,3.95,4.95,5.95,6.95,7.95,8.95,9.95,10.95,11.95,12.95,14.]);T=np.array([2.5,3.45,4.45,5.45,6.45,7.45,8.45,9.45,10.5,12.]);rho,g,R,a=1025.,9.81,6.,1.5
mass=rho*np.pi**2*R*a*a;I=mass*(R*R/2+5*a*a/8);Iwp=np.pi*((R+a)**4-(R-a)**4)/4;zB=-4*a/(3*np.pi)
M=np.array([mass,I/R**2]);K=np.array([rho*g*4*np.pi*R*a,(rho*g*Iwp+mass*g*zB)/R**2]);D=np.array([1e4,1e4]);eta=.88; rated=250e3;avail=.9;aux=2000.;tau=1200.;eps=.01;force=500e3;speed=2.;
bank=np.array([(b,x,b*x,b*(1-x)/2) for b in [.3e6,.6e6,1.2e6,2.4e6] for x in [0,.1,.25,1/3,.5,.75,.9,1]])
assert np.allclose(bank[:,2]+2*bank[:,3],bank[:,0]);heave=np.where(bank[:,1]==1)[0]

def arrays(d,step):
 h0=sorted([o for o in hyd if o['d']==d and o['m']==0],key=lambda o:o['f'])[::step];h1=sorted([o for o in hyd if o['d']==d and o['m']==1],key=lambda o:o['f'])[::step]
 f=np.array([o['f'] for o in h0]); assert np.allclose(f,[o['f'] for o in h1]);w=2*np.pi*f
 A=np.array([[o['A'][0][0] for o in h0],[o['A'][1][1] for o in h1]]);B=np.array([[o['B'][0][0] for o in h0],[o['B'][1][1] for o in h1]]);F=np.array([[complex(o['F_re'][0],o['F_im'][0]) for o in h0],[complex(o['F_re'][1],o['F_im'][1]) for o in h1]]);k=np.array([o['k'] for o in h0]);cg=np.array([o['cg'] for o in h0]);assert B.min()>0
 return f,w,A,B,F,k,cg

def spec(f,t,hs):
 trap=np.ones(len(f));trap[[0,-1]]=.5;s=.12/t
 def weights(mu):
  z=-.5*((f-mu)/s)**2; z-=z.max();q=np.exp(z)*trap;return q/q.sum()
 mu=brentq(lambda mu:weights(mu)@(f*f)-1/t**2,-.3,.8)
 q=weights(mu)*hs**2/16;assert abs(q.sum()-hs**2/16)<1e-10 and abs(q@(f*f)-hs**2/(16*t*t))<1e-10
 return q

def risk(s2,d2,L):
 # monotonic in variance for sigma <= L; use 1 otherwise; direction-independent pointwise bounds.
 s=np.sqrt(max(s2,0.));sd=np.sqrt(max(d2,0.))
 if s==0:return 0.
 if s>=L:return 1.
 return min(1.,2*ndtr(-L/s)+tau*sd/(np.pi*s)*np.exp(-.5*(L/s)**2))

def var_bound(a,b,S,w):
 e=np.maximum(abs(a+b)**2,abs(a-b)**2)
 return float(S@e),float(S@(e*w*w))

def clipping(mu,n):
 if mu<=0:return 0.
 z=n*rated/(2*mu)
 return mu*gammainc(n/2+1,z)+rated*gammaincc(n/2,z)

def annual(P):return (avail*np.sum(P*counts)/N-aux)*8760/1e6

def rounding(P):
 txt=(p/'noaa_reported_cells.txt').read_text().splitlines()[:10];lo=[];hi=[]
 for s in ' '.join(txt).split():
  if s=='-': l,h=0,0
  elif s=='*': l,h=1,int(np.ceil(N*.0005)-1)
  else: v=float(s);l=max(0,int(np.ceil(N*(v-.05)/100-1e-8)));h=int(np.floor(N*(v+.05)/100+1e-8))
  lo.append(l);hi.append(h)
 A=np.vstack([np.kron(np.eye(10),np.ones((1,15))),np.tile(np.eye(15),(1,10))]);rhs=np.r_[counts.sum(1),counts.sum(0)]
 r=linprog(P.ravel(),A_eq=A,b_eq=rhs,bounds=list(zip(lo,hi)),method='highs');s=linprog(-P.ravel(),A_eq=A,b_eq=rhs,bounds=list(zip(lo,hi)),method='highs');assert r.success and s.success
 return [(avail*r.fun/N-aux)*8760/1e6,(avail*-s.fun/N-aux)*8760/1e6]

def run(d,step,stroke,write=True):
 f,w,A,B,F,k,cg=arrays(d,step);U=np.zeros((len(bank),10,15));L=U.copy();P=U.copy();Risk=U.copy();Q=U.copy();Force=U.copy();Speed=U.copy();Upper=np.zeros((10,15));Flux=Upper.copy();
 for i in range(1,9):
  for j in range(1,6):
   S=spec(f,T[i],H[j]);Flux[i,j]=rho*g*(S@cg);Upper[i,j]=eta*np.sum(S*np.sum(abs(F)**2/(4*(B+D[:,None])),axis=0))
   for l,(_,x,c0,cp) in enumerate(bank):
    c=np.array([3*c0,1.5*cp]);Z=B+D[:,None]+c[:,None]-1j*(w*(M[:,None]+A)-K[:,None]/w);v=F/Z
    vvar=np.sum(abs(v)**2*S,axis=1);mech=c@vvar
    qs,qd=var_bound(1j*v[0]/w,1j*v[1]/w,S,w);fs,fd=var_bound(c0*v[0],cp*v[1],S,w);vs,vd=var_bound(v[0],v[1],S,w)
    r=min(1.,3*(risk(qs,qd,stroke)+risk(fs,fd,force)+risk(vs,vd,speed)))
    Risk[l,i,j]=r;Q[l,i,j]=np.sqrt(qs);Force[l,i,j]=np.sqrt(fs);Speed[l,i,j]=np.sqrt(vs)
    assert eta*mech<=Upper[i,j]+1e-5
    if r<=eps:
     P[l,i,j]=mech;L[l,i,j]=clipping(eta*mech,1);U[l,i,j]=clipping(eta*mech,3)
 score=np.sum(L*counts,axis=(1,2));ib=int(np.argmax(score));ih=int(heave[np.argmax(score[heave])]);ia=np.argmax(L,axis=0);ind=np.indices(ia.shape);sel=(ia,ind[0],ind[1]);adapt=L[sel];adaptU=U[sel];
 ans=dict(d=d,step=step,stroke_m=stroke,frequency_nodes=len(f),fixed_index=ib,heave_index=ih,fixed_bank=bank[ib].tolist(),heave_bank=bank[ih].tolist(),heave_lower_MWh=annual(L[ih]),heave_upper_MWh=annual(U[ih]),fixed_lower_MWh=annual(L[ib]),fixed_upper_MWh=annual(U[ib]),adaptive_lower_MWh=annual(adapt),adaptive_upper_MWh=annual(adaptU),adaptive_rounding_lower_model_MWh=rounding(adapt),adaptive_rounding_upper_model_MWh=rounding(adaptU),adaptive_gross_mech_MWh=float(np.sum(P[sel]*counts)/N*8760/1e6),fixed_gross_mech_MWh=float(np.sum(P[ib]*counts)/N*8760/1e6),adaptive_resource_fraction=float(np.sum(counts*(adapt>0))/N),fixed_resource_fraction=float(np.sum(counts*(L[ib]>0))/N),eligible_resource_fraction=float(np.sum(counts*(Flux>0))/N),max_active_risk=float(np.max(Risk[sel][adapt>0])) if np.any(adapt>0) else 0,relaxed_upper_MWh=annual(np.minimum(Upper,rated)),mean_incident_kW_per_m=float(np.sum(Flux*counts)/N/1000),mean_dump_upper_kW=float(np.sum((eta*P[sel]-adapt)*counts)/N/1000))
 if write and d==.15 and step==1 and stroke==2:
  with (p/'broadband_matrix_v4.csv').open('w') as out:
   wr=csv.writer(out);wr.writerow(['APD_s','Hs_m','reconstructed_count','selected_bank_index','station_heave_damping','station_differential_damping','gross_mechanical_W','export_lower_W','export_upper_W','risk_upper','stroke_rms_bound_m','force_rms_bound_N','speed_rms_bound_m_s','relaxed_mech_eta_upper_W','wave_flux_W_m','fixed_export_lower_W','heave_only_export_lower_W']);
   for i in range(1,9):
    for j in range(1,6):
     l=ia[i,j];wr.writerow([T[i],H[j],counts[i,j],l if adapt[i,j]>0 else -1,*bank[l,2:],P[l,i,j],adapt[i,j],adaptU[i,j],Risk[l,i,j],Q[l,i,j],Force[l,i,j],Speed[l,i,j],Upper[i,j],Flux[i,j],L[ib,i,j],L[ih,i,j]])
  fig,ax=plt.subplots(1,2,figsize=(7,3.4),layout='constrained');im=ax[0].imshow(adapt[1:9,1:6]/1e3,origin='lower',aspect='auto');ax[0].set_xticks(range(5),H[1:6]);ax[0].set_yticks(range(8),T[1:9]);ax[0].set(xlabel='Hs (m)',ylabel='APD (s)',title='Export lower bound (kW)');fig.colorbar(im,ax=ax[0]);labels=['Heave only','Fixed 3-mode','Sea-state bank'];lo=[ans['heave_lower_MWh'],ans['fixed_lower_MWh'],ans['adaptive_lower_MWh']];up=[ans['heave_upper_MWh'],ans['fixed_upper_MWh'],ans['adaptive_upper_MWh']];ax[1].bar(range(3),lo,yerr=[np.zeros(3),np.array(up)-lo],capsize=3);ax[1].set_xticks(range(3),labels,rotation=25,ha='right');ax[1].set_ylabel('Modeled net MWh/year');ax[1].set_title('Directional clipping bounds');fig.savefig(p/'broadband_v4.pdf');plt.close(fig)
 return ans

def storm():
 f,w,A,B,F,k,cg=arrays(.15,1);out=[]
 for t in [8.,10.,12.]:
  for hs in [6.,8.,10.]:
   S=spec(f,t,hs);s2,d2=var_bound(F[0]/3,2*F[1]/3,S,w);L=brentq(lambda L:3*risk(s2,d2,L)-eps,np.sqrt(s2),20*np.sqrt(s2));out.append(dict(APD_s=t,Hs_m=hs,parked_station_rms_upper_N=np.sqrt(s2),required_station_peak_N=L,ratio_to_500kN=L/force,linear_wave_slope_rms=float(np.sqrt(S@(k*k)))))
 return out

def array():
 # Independent isolated-heave far-field Gram approximation. No multiple scattering, no reactive array model.
 f,w,A,B,F,k,cg=arrays(.15,1);angles=np.arange(720)*2*np.pi/720;dirs=np.c_[np.cos(angles),np.sin(angles)];S=spec(f,8.,1.);weights=S*abs(F[0])**2/(4*B[0]);out=[]
 for side in [45.,60.,80.,100.,120.,138.89,150.,180.,200.]:
  for typ in ['square','line']:
   # Equal maximum extent (diagonal), equal unit count; footprints differ.
   xy=np.array([[0,0],[1,0],[0,1],[1,1]])*side/np.sqrt(2) if typ=='square' else np.c_[np.linspace(0,side,4),np.zeros(4)]
   dist=np.linalg.norm(xy[:,None,:]-xy[None,:,:],axis=-1);q=np.zeros(len(angles));min_eig=1.;max_avg=0.;max_cond=0.
   for kk,ww in zip(k,weights):
    G=j0(kk*dist);e=np.linalg.eigvalsh(G);min_eig=min(min_eig,e[0]);max_cond=max(max_cond,e[-1]/e[0]);b=np.exp(1j*kk*xy@dirs.T);gain=np.real(np.sum(b.conj()*np.linalg.solve(G,b),axis=0))/4;q+=ww*gain;max_avg=max(max_avg,abs(gain.mean()-1));
   q/=weights.sum();out.append(dict(layout=typ,max_extent_m=side,min_spacing_m=dist[dist>0].min(),min_gain=q.min(),mean_gain=q.mean(),max_gain=q.max(),min_eigenvalue=min_eig,max_condition=max_cond,mean_identity_error=max_avg))
 return out

if __name__=='__main__':
 results=[run(d,s,x) for d,s,x in [(.15,1,2.),(.30,1,2.),(.15,2,2.),(.15,1,.5),(.15,1,1.)]];st=storm();ar=array();
 for name,rows in [('parked_load_v4.csv',st),('array_bound_v4.csv',ar)]:
  with (p/name).open('w') as o:wr=csv.DictWriter(o,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
 obj={'broadband':results,'parked_linear_load':st,'array_far_field_relaxation':ar,'inputs':{'stroke_m':[.5,1.,2.],'speed_m_s':speed,'force_N':force,'risk_union':eps,'window_s':tau,'availability':avail,'efficiency':eta,'auxiliary_W':aux,'rating_W':rated,'internal_modal_damping_Ns_m':D.tolist(),'station_damping_bank':bank.tolist(),'frequency_band_Hz':[.05,.35],'spectrum_cv':.12},'hydro':{'solves':len(hyd),'max_flux_error':max(o['flux_relerr'] for o in hyd),'max_linear_residual':max(o['linear_residual'] for o in hyd),'max_fine_Haskind_error':max(abs(r-1) for o in hyd if o['d']==.15 for r in o['Haskind_ratio'])}}
 (p/'v4_results.json').write_text(json.dumps(obj,indent=2,default=lambda x:float(x)));print(json.dumps(obj['broadband'],indent=2,default=lambda x:float(x)))

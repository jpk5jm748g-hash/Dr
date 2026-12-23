"""Tensor-product 3D rock conduction: transverse polygon P1 FEM + axial FV.
Neumann axial ends, isothermal transverse outer boundary. No fluid CFD.
"""
import json,numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.fft import dct
import r10_plant as p
D=p.DATA

def assemble():
 z=np.load(D/'wall_32_120.npz');x=z['x'];tri=z['tri'];free=z['free'];xy=x[tri];a=xy[:,1]-xy[:,0];b=xy[:,2]-xy[:,0];area=np.abs(a[:,0]*b[:,1]-a[:,1]*b[:,0])/2
 grad=np.stack([xy[:,[1,2,0],1]-xy[:,[2,0,1],1],xy[:,[2,0,1],0]-xy[:,[1,2,0],0]],axis=-1)/(2*area[:,None,None]);kl=area[:,None,None]*2.7*np.einsum('tik,tjk->tij',grad,grad);K=coo_matrix((kl.ravel(),(np.repeat(tri,3,axis=1).ravel(),np.tile(tri,(1,3)).ravel())),shape=(len(x),len(x))).tocsc();M=np.bincount(tri.ravel(),weights=np.repeat(area/3,3),minlength=len(x));ed,cnt=np.unique(np.sort(np.concatenate([tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]]]),axis=1),axis=0,return_counts=True);bd=ed[cnt==1];B=np.zeros((len(x),4))
 for j,c in enumerate([[50,50],[150,50],[250,50],[350,50]]):
  be=bd[np.all(np.isclose(np.linalg.norm(x[bd]-c,axis=2),.15,rtol=0,atol=1e-8),axis=1)];assert len(be)==32;ll=np.linalg.norm(x[be[:,0]]-x[be[:,1]],axis=1)
  for k in [0,1]:np.add.at(B[:,j],be[:,k],ll/(2*ll.sum()))
 return K[free][:,free],M[free],B[free],z['G']

def kernels(nz):
 K,M,B,Gref=assemble();steps=120;dt=30*p.YEAR/steps;dz=p.L/nz;C=M*2.4e6/dt;U=dct(np.eye(nz),type=2,norm='ortho',axis=0);lam=4*np.sin(np.pi*np.arange(nz)/(2*nz))**2/dz**2;Gm=np.zeros((steps+1,nz,4,4));res=0.;ene=0.
 for j,L in enumerate(lam):
  Kz=K+diags(2.7*L*M);A=(Kz+diags(C)).tocsc();lu=splu(A);v=np.zeros_like(B)
  for i in range(steps):
   rhs=C[:,None]*v+B;u=lu.solve(rhs);res=max(res,np.max(abs(A@u-rhs)));ene=max(ene,np.max(abs(np.sum(C[:,None]*(u-v),axis=0)+np.sum(Kz@u,axis=0)-1)));Gm[i+1,j]=B.T@u;v=u
 assert np.max(abs(Gm[:,0]-Gref))<1e-9
 G=np.einsum('ja,tjkl,jb->takbl',U,Gm,U,optimize=True).reshape(steps+1,4*nz,4*nz);rec=np.max(abs(G-G.transpose(0,2,1)));assert res<1e-7 and ene<1e-6 and rec<1e-9
 # Independent axial slices, same geometry/time/axial resolution.
 G2=np.einsum('ab,tkl->takbl',np.eye(nz),Gref).reshape(steps+1,4*nz,4*nz)
 meta=dict(nz=nz,nodes_per_slice=len(M),total_rock_dofs=nz*len(M),steps=steps,max_modal_residual=float(res),max_modal_energy_error=float(ene),reciprocity_error=float(rec),zero_mode_reference_error=float(np.max(abs(Gm[:,0]-Gref))))
 return G,G2,Gm,meta

def run(G,nz,label):
 m=14.;ret=330.29359377207535;steps=len(G)-1;c=m*p.CP;dz=p.L/nz;r,dp,pw,*_=p.hydraulic(m,3);b=dz/(c/4);ra=b/-np.expm1(-b/r);S=np.kron(np.tril(np.ones((nz,nz)),-1),np.eye(4));dg=np.diff(G,axis=0);A=ra*np.eye(4*nz)+b*S+dg[0];inv=np.linalg.inv(A);q=np.zeros((steps,nz*4));rows=[];cc=p.cycles(30);atten=np.exp(-p.D/(10*c));dQ=c*(atten*(atten-atten*(inv@np.ones(nz*4)).sum()*dz/c)-1);err=0.
 for i in range(steps):
  past=np.einsum('ijk,ik->j',dg[1:i+1][::-1],q[:i]) if i else np.zeros(nz*4);rtn=ret;dn=p.vertical(rtn,m,10,.03,True);rhs=348.15-dn-past;q[i]=inv@rhs;heat=q[i].sum()*dz;hot=p.vertical(dn+heat/c,m,10,.03,False);H=c*(hot-rtn)
  if H>550000:
   rtn+=(550000-H)/dQ;dn=p.vertical(rtn,m,10,.03,True);rhs=348.15-dn-past;q[i]=inv@rhs;heat=q[i].sum()*dz;hot=p.vertical(dn+heat/c,m,10,.03,False);H=c*(hot-rtn);assert abs(H-550000)<1e-5
  err=max(err,np.max(abs(A@q[i]-rhs)));assert q[i].min()>0
  vals=[]
  for a in cc:
   rate=max(0.,min(H/a['qin'],np.min(c*(hot-5-a['bt'])/a['denom']),p.B['ORC_mass_target_kg_s'],30000/(.96*a['wt']),625000/a['qin'],700000/a['qout'])) if hot>=a['te']+8 else 0.
   gross=.96*a['wt']*rate;pump=rate*a['wp']/.94;cond=rate*a['qout'];trim=H-rate*a['qin'];fan=p.FAN*(cond+trim);net=gross-pump-pw-fan-p.FIX;reject=cond+trim+.04*rate*a['wt']+pump-rate*a['wp']+pw+fan+p.FIX;vals.append((net,H-net-reject,rate,a['te'],gross,cond+trim))
  net,ledger,rate,te,gross,reject=max(vals);assert abs(ledger)<.02
  rows.append(dict(case=label,nz=nz,year=(i+1)*30/steps,heat_surface_W=H,net_W=net,return_C=rtn-273.15,hot_C=hot-273.15,ORC_mass_kg_s=rate,evap_C=te-273.15,gross_W=gross,reject_W=reject,ledger_W=ledger))
 return dict(case=label,nz=nz,mean_surface_heat_kW=np.mean([x['heat_surface_W'] for x in rows])/1000,mean_net_kW=np.mean([x['net_W'] for x in rows])/1000,max_residual_K=err,max_ledger_W=max(abs(x['ledger_W']) for x in rows)),rows,q

def main():
 summaries=[];hist=[];meta=[]
 for nz in [8,16]:
  G,G2,Gm,a=kernels(nz);meta.append(a)
  for mode,K in [('independent',G2),('coupled3d',G)]:
   s,h,q=run(K,nz,mode);summaries.append(s);hist.extend(h);np.savez_compressed(D/f'r12_axial_{mode}_{nz}.npz',G=K,q=q);print(s,flush=True)
  np.savez_compressed(D/f'r12_axial_modes_{nz}.npz',Gmodal=Gm)
 p.writecsv('r12_axial3d_summary.csv',summaries);p.writecsv('r12_axial3d_history.csv',hist);(D/'r12_axial3d_meta.json').write_text(json.dumps(meta,indent=2))
if __name__=='__main__':main()

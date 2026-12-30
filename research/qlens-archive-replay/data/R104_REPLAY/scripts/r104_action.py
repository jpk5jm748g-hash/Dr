"""Direct charge-form Maxwell quadrature, R98 equations (5),(6),(10).
All observations and rules are archived; no sample is an interval enclosure.
Uses FFT for the scalar G and its radial derivative factor, then exact
angular shifts for sin/cos. Source arrays are actual spline evaluations.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,time,json,hashlib
import numpy as np
from scipy.fft import ifft
from numpy.polynomial.legendre import leggauss
from multiprocessing import get_context
BASE=Path(__file__).resolve().parents[2]; R94=BASE/'QLENS_R94_20261107'; OUT=BASE/'R104_REPLAY/results'
sys.path.insert(0,str(R94/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,K,A,L,BETA,DELTA,chi,dchi,make_operator
MODES=np.arange(14);PAR=np.array([-1,1,-1])[None,:,None]; KEY=('E_r','E_phi','E_z')

def load(path):
 with np.load(path) as d:return np.stack([d[k][12:] for k in KEY],axis=1)
def signed(pos):return np.concatenate([pos[12:0:-1]*np.array([-1,1,-1]).reshape((1,3)+(1,)*(pos.ndim-2)),pos],axis=0)
def save(path,p,pos,**kw):
 E=signed(pos.reshape(14,3,p.nr,p.nz));np.savez_compressed(path,m_orders=np.arange(-12,14),E_r=E[:,0],E_phi=E[:,1],E_z=E[:,2],radius_nodes_m=p.rn,z_nodes_m=p.zn,original_binary=np.array(False),global_eta_upper_certified=np.array(False),**kw)
def grid_eval(p,fields,r,z):
 B=p.basis(r,z);return np.einsum('scmn,jn->scmj',fields.reshape(len(fields),14,3,p.n).transpose(0,2,1,3),B,optimize=True).transpose(0,2,1,3)

def eval_pair(p,fields,r,z):
 f=fields.reshape(len(fields),14,3,p.n);b=p.basis(r,z);br=p.basis(r,z,dr=1);bz=p.basis(r,z,dz=1)
 e=f@b.T;er=f@br.T;ez=f@bz.T
 P=e*chi(r);rho=(dchi(r)+chi(r)/r)*e[:,:,0]+chi(r)*(er[:,:,0]+1j*MODES[None,:,None]*e[:,:,1]/r+ez[:,:,2])
 return P,rho

def nodes(edges,q):
 t,w=leggauss(q);return ((edges[1:,None]+edges[:-1,None])/2+np.diff(edges)[:,None]*t/2).ravel(),(np.diff(edges)[:,None]*w/2).ravel()

def vol_source(p,fields,q):
 r,wr=nodes(p.er,q);z,wz=nodes(p.ez,q);ar=p.rcard(r);az=p.zcard(z);dr=p.rcard(r,nu=1);dz=p.zcard(z,nu=1)
 def val(ar,az):return np.einsum('ai,fmcij,bj->fmcab',ar,fields,az,optimize=True)
 e=val(ar,az);er=val(dr,az);ez=val(ar,dz);cr=chi(r)[None,None,:,None]
 pol=e*cr[:,:,None,:,:];rho=(dchi(r)+chi(r)/r)[None,None,:,None]*e[:,:,0]+cr*(er[:,:,0]+1j*MODES[None,:,None,None]*e[:,:,1]/r[None,None,:,None]+ez[:,:,2]);w=(r*wr)[:,None]*wz[None,:]
 return (r,z,w,pol*w,rho*w,q)
def surface_source(p,fields,q):
 side=p.side_sources(q);end=p.end_sources(q);F=fields.reshape(len(fields),14,3,p.n)
 return [(side['r'],side['z'],(F[:,:,0]@side['PB'].T)*side['measure']), (end['r'],end['z'],(F[:,:,2]@end['PB'].T)*end['measure'])]

def static_potential(r,z,n=2048):
 t=(np.arange(n)+.5)*2*np.pi/n;c=np.cos(t);s=np.sin(t);rt=np.sqrt(A*A-r*r*s*s);d=-r*c+rt;dd=-c-r*s*s/rt;hp=L/2-z;hm=L/2+z
 def F(h):return d*d*np.arcsinh(h/d)+h*np.hypot(d,h)-h*h
 return np.mean(F(hp)+F(hm))/4,np.array([np.mean(d*dd*(np.arcsinh(hp/d)+np.arcsinh(hm/d)))/2,0.,np.mean(np.hypot(d,hm)-hm-np.hypot(d,hp)+hp)/2])

def kernels(ro,zo,r,z,n):
 angles=(np.arange(n)+.5)*2*np.pi/n; c=np.cos(angles);s=np.sin(angles)
 dx=ro-r[:,None]*c;dy=-r[:,None]*s;dz=(zo-z)[:,None];d=np.sqrt(dx*dx+dy*dy+dz*dz)
 g=np.exp(1j*K*d)/(4*np.pi*d);h=g*(1j*K*d-1)/d**2
 # Positive modes to 14 plus -1 from even symmetry
 phase=(2*np.pi*np.exp(1j*np.pi*np.arange(15)/n))[None,:]
 gg=(ifft(g,axis=1)[:,:15]*phase).T;hh=(ifft(h,axis=1)[:,:15]*phase).T
 def shifts(x):
  xp=x[1:15];xm=x[np.r_[1,np.arange(13)]];return (xp+xm)/2,(xp-xm)/(2j)
 gc,gs=shifts(gg);hc,hs=shifts(hh);hg=np.stack([ro*hh[:14]-r*hc,-r*hs,dz[:,0]*hh[:14]],axis=1)
 g0=1/(4*np.pi*d);h0=-g0/d**2;stat=np.array([g0.sum(axis=1), (h0*dx).sum(axis=1), (h0*dy).sum(axis=1), (h0*dz).sum(axis=1)])*(2*np.pi/n)
 return K*K*gg[:14],K*K*gc,K*K*gs,hg,stat

def block_action(ro,zo,v,phi,sub,px,rhox,ix=None):
 r,z,w,P,rho,q=v
 if ix is None: ir=np.arange(len(r));iz=np.arange(len(z))
 else:ir,iz=ix
 rr=np.repeat(r[ir],len(iz));zz=np.tile(z[iz],len(ir));ww=w[np.ix_(ir,iz)].ravel();pol=P[:,:,:,ir,:][...,iz].reshape(P.shape[0],14,3,-1);den=rho[:,:,ir,:][...,iz].reshape(P.shape[0],14,-1)
 ans=np.zeros((P.shape[0],14,3),complex);st=np.zeros(4)
 for j in range(0,len(rr),2048):
  i=slice(j,min(j+2048,len(rr)));kg,kgc,kgs,hg,s=kernels(ro,zo,rr[i],zz[i],phi)
  pp=pol[...,i];dd=den[...,i];ans[:,:,0]+=np.einsum('mp,fmp->fm',kgc,pp[:,:,0])-np.einsum('mp,fmp->fm',kgs,pp[:,:,1]);ans[:,:,1]+=np.einsum('mp,fmp->fm',kgs,pp[:,:,0])+np.einsum('mp,fmp->fm',kgc,pp[:,:,1]);ans[:,:,2]+=np.einsum('mp,fmp->fm',kg,pp[:,:,2]);ans+=np.einsum('mcp,fmp->fmc',hg,dd)
  if sub:st+=s@ww[i]
 if sub:ans-=K*K*st[0]*px+st[None,None,1:]*rhox[:,:,None]
 return ans

# Shared by fork workers. The stored source arrays are read only.
CTX={}
def worker(target):
 ro,zo,ri,zi=target;v,sv,phi,sphi,p,fields,sub,near,nearphi=CTX['args'];px,rhox=eval_pair(p,fields,np.array([ro]),np.array([zo]));px=px[...,0];rhox=rhox[...,0]
 y=block_action(ro,zo,v,phi,sub,px,rhox)
 if near is not None:
  q=v[-1];qh=near[-1];r0=max(ri-1,0);r1=min(ri+2,p.nr);z0=max(zi-1,0);z1=min(zi+2,p.nz)
  y-=block_action(ro,zo,v,phi,sub,px,rhox,(np.arange(r0*q,r1*q),np.arange(z0*q,z1*q)))
  y+=block_action(ro,zo,near,nearphi,sub,px,rhox,(np.arange(r0*qh,r1*qh),np.arange(z0*qh,z1*qh)))
 if sub:
  u,grad=static_potential(ro,zo);y+=K*K*u*px+grad[None,None,:]*rhox[:,:,None]
 for r,z,src in sv:
  # Surface charge -grad G(P dot n), using full volume kernel angular derivative.
  _,_,_,hg,_=kernels(ro,zo,r,z,sphi);y-=np.einsum('mcp,fmp->fmc',hg,src)
 return y

def action(p,fields,r,z,q,phi,sq=None,sphi=None,sub=False,local=None,workers=3):
 fields=np.asarray(fields).reshape(-1,14,3,p.nr,p.nz);sq=sq or q;sphi=sphi or phi;v=vol_source(p,fields,q);sv=surface_source(p,fields,sq)
 near=vol_source(p,fields,local[0]) if local else None;nearphi=local[1] if local else None
 CTX['args']=(v,sv,phi,sphi,p,fields,sub,near,nearphi)
 ri=np.clip(np.searchsorted(p.er,r,side='right')-1,0,p.nr-1);zi=np.clip(np.searchsorted(p.ez,z,side='right')-1,0,p.nz-1)
 t=time.monotonic();args=list(zip(r,z,ri,zi));
 if workers>1:
  with get_context('fork').Pool(workers) as pool: y=np.stack(list(pool.imap(worker,args,chunksize=1)),axis=-1)
 else:y=np.stack([worker(a) for a in args],axis=-1)
 CTX.clear();print('action',len(r),q,phi,sq,sphi,'sub',sub,'local',local,'fields',len(fields),'sec',time.monotonic()-t,flush=True)
 return y

def fields_at(p,fields,r,z):return fields.reshape(-1,14,3,p.n)@p.basis(r,z).T

def incident(p,r,z):return np.stack([p.incident(int(m),r,z).T for m in MODES])
def rms(d,r,vol=None):
 wt=(BETA/DELTA)*(r/A)**2*(1 if vol is None else vol);f=np.r_[1,2*np.ones(12),1];return float(np.sqrt(np.sum(f[:,None]*np.sum(abs(d)**2,axis=1)*wt)/wt.sum()))
def mix(f0,f1,d0,d1,wt):
 dif=d1-d0;alpha=-np.sum(dif.conj()*d0*wt,axis=(1,2))/np.sum(abs(dif)**2*wt,axis=(1,2));return f0+alpha[:,None,None,None]*(f1-f0),alpha

#!/usr/bin/env python3
"""Executed loss-weighted overdetermined discrete residual minimization of R67 modes.
Not interval-validated continuum certification. Uses the same physical outgoing
Maxwell integral with explicit volume/divergence and three surface charges.
"""
import argparse,time,json
import numpy as np
from scipy.linalg import lstsq
from pathlib import Path
from r67_vector_26_modes import Problem,gl,make_operator,chi,BETA,DELTA,A,C,sample_residual
ROOT=Path(__file__).resolve().parent

def quadrature_samples(p,n):
 x,w=gl(n); rr=[];zz=[];vol=[]
 for ix in range(p.n):
  for i in range(n):
   for j in range(n):
    rv=p.rlo[ix]+(p.rhi[ix]-p.rlo[ix])*x[i]
    zv=p.zlo[ix]+(p.zhi[ix]-p.zlo[ix])*x[j]
    rr.append(rv);zz.append(zv)
    vol.append(2*np.pi*rv*(p.rhi[ix]-p.rlo[ix])*(p.zhi[ix]-p.zlo[ix])*w[i]*w[j])
 return np.array(rr),np.array(zz),np.array(vol)

def main():
 a=argparse.ArgumentParser()
 a.add_argument('--source-q',type=int,default=6)
 a.add_argument('--source-phi',type=int,default=192)
 a.add_argument('--fit-samples',type=int,default=2)
 a.add_argument('--check-source-q',type=int,default=6)
 a.add_argument('--check-source-phi',type=int,default=224)
 a.add_argument('--check-samples',type=int,default=3)
 a.add_argument('--skip-check',action='store_true')
 args=a.parse_args();tic=time.time();p=Problem(); n=p.n
 ms=np.arange(14); rr,zz,vol=quadrature_samples(p,args.fit_samples); ns=len(rr)
 B=p.basis(rr,zz); bs=np.zeros((3*ns,3*n),complex)
 for k in range(3):bs[k*ns:(k+1)*ns,k*n:(k+1)*n]=B
 sqrtw=np.sqrt((BETA/DELTA)*(rr/A)**2*vol/C)
 sw=np.tile(sqrtw,3)
 print('building overdetermined Maxwell least squares matrix',ns,'points',flush=True)
 V=make_operator(p,rr,zz,q=args.source_q,phi=args.source_phi,modes=ms,log_every=80)
 src=np.load(ROOT/'R67_ALL_NONNEGATIVE_MODES_SOLUTION.npz')
 u=np.zeros((14,3,n),complex); rows=[]
 for j,m in enumerate(ms):
  Mmat=(bs-V[j])*sw[:,None]
  f=p.incident(int(m),rr,zz).T.reshape(-1)*sw
  sold=np.stack((src['E_r'][j],src['E_phi'][j],src['E_z'][j])).reshape(3*n)
  initial=float(np.linalg.norm(Mmat@sold-f))
  new,_,rank,_=lstsq(Mmat,f,lapack_driver='gelsy',check_finite=True)
  result=float(np.linalg.norm(Mmat@new-f))
  # explicit sample residual, no interval enclosure
  u[j]=new.reshape(3,n)
  rows.append({'mode':int(m),'initial_sample_l2':initial,'optimized_sample_l2':result,'coeff_l2':float(np.linalg.norm(new)),'numerical_rank':int(rank)})
  print('m',m,'initial',initial,'optimized',result,flush=True)
 np.savez_compressed(ROOT/'R67_LEAST_SQUARES_ALL_MODES_SOLVED.npz',m_nonnegative=ms, E_r=u[:,0],E_phi=u[:,1],E_z=u[:,2],r_nodes=p.rn,z_nodes=p.zn,notes=np.array('Numerical overdetermined residual minimizer, NOT a rigorous continuum enclosure'))
 out={'method':'loss weighted 2D 3-component outgoing Maxwell residual least squares at Gauss points on original cylinder',
      'modes_0_to_13':True,'negative_13_by_exact_reflection':True,
      'points_fit':int(ns),'source_quad':args.source_q,'azimuth_trapezoid':args.source_phi,
      'unknowns_per_mode':3*n,'per_mode':rows,
      'full_27_mode_initial_sample_weighted_l2':float(np.sqrt(rows[0]['initial_sample_l2']**2+2*sum(r['initial_sample_l2']**2 for r in rows[1:]))),
      'full_27_mode_optimized_sample_weighted_l2':float(np.sqrt(rows[0]['optimized_sample_l2']**2+2*sum(r['optimized_sample_l2']**2 for r in rows[1:]))),
      'continuum_interval_verified':False}
 if not args.skip_check:
  print('held-out quadrature diagnostic',flush=True)
  # function uses Gauss n in both coordinates on each cell. Not used to optimize.
  out['heldout']=sample_residual(p,ms,u,q=args.check_source_q,phi=args.check_source_phi,nodes=args.check_samples)
 out['runtime_s']=time.time()-tic
 (ROOT/'R67_LEAST_SQUARES_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()

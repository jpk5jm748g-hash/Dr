#!/usr/bin/env python3
"""R101 independent numerical R95-style execution, NOT original R95 coefficients.

Input: preserved original R94 20x16 two-witness source. We interpolate that
saved source onto a 12x8 grid, assemble the inherited full Maxwell quadrature,
and actually evaluate a degree-5500 Chebyshev polynomial in the discrete
Hermitian operator Bh Bh*. This is NOT evaluation of the continuous B B*.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,hashlib,json,time
import numpy as np
from scipy.linalg import eigh,solve
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent/'QLENS_R94_20261107'
sys.path.insert(0,str(ROOT/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,chi,A,L,BETA,DELTA
SRC=ROOT/'QLENS_R94_EXECUTED_TWO_WITNESS_26MODE_ARRAY.npz'
OUT=HERE/'R101_R95_STYLE_CHEB_26MODE_12x8_NONORIGINAL.npz'
AUDIT=HERE/'R101_R95_STYLE_CHEB_AUDIT.json'
N=5500

def logcosh(x):
    return np.logaddexp(x,-x)-np.log(2.)

def main():
    tic=time.monotonic(); input=np.load(SRC,allow_pickle=False)
    hi=Problem(20,16);lo=Problem(12,8)
    assert np.array_equal(input['radius_nodes_m'],hi.rn)
    assert np.array_equal(input['z_nodes_m'],hi.zn)
    lift=hi.basis(lo.r,lo.z)
    E0=np.stack([np.stack([(lift@input[k][m+12].ravel()).reshape(lo.nr,lo.nz)
                                  for k in ('E_r','E_phi','E_z')]) for m in range(14)])
    modes=np.arange(14)
    print('ASSEMBLE 12x8 discrete Maxwell operator q3 phi64',flush=True)
    V=make_operator(lo,lo.r,lo.z,q=3,phi=64,modes=modes,log_every=0)
    vol=2*np.pi*lo.r*(lo.rhi-lo.rlo)*(lo.zhi-lo.zlo)
    sqrtW=np.sqrt((BETA/DELTA)*(lo.r/A)**2)
    S=np.sqrt(vol)
    sh=np.tile(S,3);wd=np.tile(sqrtW,3);cd=np.tile(chi(lo.r),3)
    pos=np.empty((14,3,lo.n),complex)
    residuals=[];discrep=[];eigen_intervals=[]
    for m in modes:
        mat=np.eye(3*lo.n,dtype=complex)-V[m]
        inc=lo.incident(int(m),lo.r,lo.z).T.reshape(-1)
        old=E0[m].reshape(3*lo.n)
        qb=sh*cd/wd
        b=1j*(sh*wd)[:,None]*mat*(1/qb)[None,:]
        c=1j*sh*wd*inc
        q0=qb*old
        d=c-b@q0
        H=b@b.conj().T
        vals,U=eigh(H,check_finite=False)
        assert np.isfinite(vals).all() and np.min(vals)>0
        alpha=0.8*float(np.min(vals));beta=1.2*float(np.max(vals))
        t=(beta+alpha-2*vals)/(beta-alpha)
        assert float(np.max(np.abs(t)))<=1+1e-12
        psi=np.clip(t,-1.,1.)
        logDen=logcosh(N*np.arccosh((beta+alpha)/(beta-alpha)))
        p=np.cos(N*np.arccos(psi))*np.exp(-logDen)
        uq=U.conj().T@d
        dq=b.conj().T@(U@(((1-p)/vals)*uq))
        qnew=q0+dq
        field=qnew/qb
        disc=np.linalg.norm(mat@field-inc)/np.linalg.norm(inc)
        exact=solve(mat,inc,assume_a='gen',check_finite=True)
        err=np.linalg.norm(field-exact)/max(np.linalg.norm(exact),1e-30)
        residuals.append(float(disc));discrep.append(float(err));
        eigen_intervals.append([alpha,beta])
        pos[m]=field.reshape(3,lo.n)
        print(f'm={m:02} residual={disc:.3e} vs_direct={err:.3e}',flush=True)
    allE=np.empty((26,3,lo.nr,lo.nz),complex)
    for j,m in enumerate(range(-12,14)):
        allE[j]=pos[m].reshape(3,lo.nr,lo.nz) if m>=0 else pos[-m].reshape(3,lo.nr,lo.nz)*np.array([-1,1,-1])[:,None,None]
    np.savez_compressed(OUT,m_orders=np.arange(-12,14),E_r=allE[:,0],E_phi=allE[:,1],E_z=allE[:,2],
        radius_nodes_m=lo.rn,z_nodes_m=lo.zn,quadrature_q=np.array(3),angular_points=np.array(64),
        polynomial_degree=np.array(N),R94_original_source_sha256=np.array(hashlib.sha256(SRC.read_bytes()).hexdigest()),
        reexecution_provenance=np.array('R101 newly executed 12x8 R95-style discrete Chebyshev; NOT original R95; NOT continuous Maxwell B'),
        original_R95_array=np.array(False),certified_continuum_maxwell_upper=np.array(False))
    result={'operation':'R101 R95-style 26-mode numerical discrete Chebyshev n=5500','original_R95':False,
        'source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'output_sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
        'number_modes':26,'number_independent_blocks':14,'grid':[12,8],'quadrature':[3,64],
        'spectral_intervals_from_unverified_floating_eigenvalues':eigen_intervals,
        'max_discrete_relative_residual':max(residuals),'max_relative_direct_solve_difference':max(discrep),
        'all_finite':bool(np.isfinite(allE).all()),'executed_continuous_B_polynomial':False,
        'certified_global_eta_w_upper':False,'seconds':time.monotonic()-tic}
    AUDIT.write_text(json.dumps(result,indent=2)+'\n')
    assert all(np.isfinite(v) for v in residuals+discrep)
    print('PASS numerical field saved',OUT,'total seconds',result['seconds'],flush=True)
if __name__=='__main__': main()

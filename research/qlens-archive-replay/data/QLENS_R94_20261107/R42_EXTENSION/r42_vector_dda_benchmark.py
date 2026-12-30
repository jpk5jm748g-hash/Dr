#!/usr/bin/env python3
"""R42: full 3-component ELECTROMAGNETIC finite-grid DDA (FFT convolution).
True free-space outgoing dyadic Green is used between cells. Self-cell handled by
Clausius-Mossotti + radiative reaction APPROXIMATION. No continuous Maxwell a
posteriori bound, no certified 29 independent modal solutions, no measured fields.
Only reproducible numerical surrogate to assess multiple scattering vs Born.
"""
import json,math,sys,time
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import gmres,LinearOperator
ROOT=Path(__file__).resolve().parent
C0=299792458.; FREQ=30e9; K0=2*np.pi*FREQ/C0; A=.025; LEN=.010
BETA=.5; DELTA=.03; KT=.30*K0;KZ=np.sqrt(K0*K0-KT*KT)

def solve(h=0.0033333,rtol=1e-7):
    t=time.perf_counter()
    nx=2*int(np.ceil(A/h));ny=nx;nz=2*int(np.ceil(LEN/(2*h)))
    # Actual spacing is kept at h; computational bounding box slightly expands past exact cylinder.
    xx=(np.arange(nx)-(nx-1)/2)*h;yy=(np.arange(ny)-(ny-1)/2)*h;zz=(np.arange(nz)-(nz-1)/2)*h
    X,Y,Z=np.meshgrid(xx,yy,zz,indexing='ij')
    rr=np.sqrt(X*X+Y*Y);mask=(rr<A)&(np.abs(Z)<LEN/2)
    chi=np.where(mask,-BETA*(rr/A)**2/(1+1j*DELTA),0.+0j)
    # DDA point-dipole discretization: dipole polarizability with spherical self-cell
    # static depolarization and radiative-reaction correction. This is not an exact
    # voxel self integral for the actual cubical cells.
    base=chi/(1+chi/3)
    aeff=base/(1-1j*K0**3*h**3/(6*np.pi)*base)
    Ein=np.zeros((nx,ny,nz,3),complex)
    Ein[...,1]=np.exp(1j*(KT*X+KZ*Z))
    # Exact homogeneous outgoing dipole Green at nonzero separation, times k^2 h^3.
    pad=(2*nx,2*ny,2*nz)
    di=np.arange(-(nx-1),nx);dj=np.arange(-(ny-1),ny);dk=np.arange(-(nz-1),nz)
    DX,DY,DZ=np.meshgrid(di*h,dj*h,dk*h,indexing='ij')
    R=np.sqrt(DX*DX+DY*DY+DZ*DZ);valid=R>0
    R_safe=np.where(valid,R,1)
    kR=K0*R_safe
    g=np.exp(1j*kR)/(4*np.pi*R_safe)*K0*K0*h**3
    ca=1+1j/kR-1/(kR*kR)
    cb=-1-3j/kR+3/(kR*kR)
    U=[DX/R_safe,DY/R_safe,DZ/R_safe]
    sel=np.ix_(np.mod(di,2*nx),np.mod(dj,2*ny),np.mod(dk,2*nz))
    KG=np.zeros((3,3)+pad,dtype=complex)
    for a in range(3):
        for b in range(3):
            raw=g*((ca if a==b else 0)+cb*U[a]*U[b]);raw[~valid]=0
            KG[(a,b)+sel]=raw
    Kfft=np.fft.fftn(KG,axes=(-3,-2,-1))
    idx=np.flatnonzero(mask.ravel());n=idx.size
    eff=aeff.ravel()[idx]
    rhs=(eff[:,None]*Ein.reshape(-1,3)[idx]).reshape(-1)
    def convol(x):
        full=np.zeros((nx*ny*nz,3),complex);full[idx]=x.reshape(n,3)
        block=np.zeros((3,)+pad,complex)
        block[:,0:nx,0:ny,0:nz]=full.reshape(nx,ny,nz,3).transpose(3,0,1,2)
        F=np.fft.fftn(block,axes=(-3,-2,-1))
        W=np.einsum('ijxyz,jxyz->ixyz',Kfft,F,optimize=True)
        ret=np.fft.ifftn(W,axes=(-3,-2,-1))[:,0:nx,0:ny,0:nz]
        return ret.transpose(1,2,3,0).reshape(-1,3)[idx]
    def mv(v):
        return (v.reshape(n,3)-eff[:,None]*convol(v)).reshape(-1)
    operator=LinearOperator((3*n,3*n),matvec=mv,dtype=complex)
    its=[]
    sol,info=gmres(operator,rhs,rtol=rtol,atol=0.,restart=30,maxiter=30,callback=lambda z:its.append(float(z)),callback_type='pr_norm')
    alg_res=float(np.linalg.norm(mv(sol)-rhs)/np.linalg.norm(rhs))
    q=sol.reshape(n,3)
    # Approximate radiated far-field vector amplitude (exact free-space propagation of point dipoles).
    points=np.vstack([X.ravel()[idx],Y.ravel()[idx],Z.ravel()[idx]]).T
    s=np.array([KT/K0,0,KZ/K0]);s=s/np.linalg.norm(s)
    trans=np.eye(3)-np.outer(s,s)
    phase=np.exp(-1j*K0*(points@s))
    coeff=(K0*K0*h**3)/(4*np.pi)
    far=coeff*trans@(np.sum(q*phase[:,None],axis=0))
    born=coeff*trans@(np.sum(rhs.reshape(n,3)*phase[:,None],axis=0))
    # Evaluate outgoing field at one detector outside 3D cylinder using vector dipole dyadic.
    rd=np.array([.012,0,.025])
    dv=rd[None,:]-points
    dist=np.linalg.norm(dv,axis=1);kr=K0*dist
    ga=1+1j/kr-1/(kr*kr);gb=-1-3j/kr+3/(kr*kr)
    outward=np.exp(1j*kr)/(4*np.pi*dist)*K0*K0*h**3
    dot=np.sum(q*dv/dist[:,None],axis=1)
    near=np.sum(outward[:,None]*(ga[:,None]*q+gb[:,None]*(dv/dist[:,None])*dot[:,None]),axis=0)
    out={
      'tag':'FULL_3COMPONENT_DISCRETE_DDA_NOT_CONTINUOUS_MAXWELL_CERTIFICATE',
      'model': '3D discrete dipoles; exact exterior outgoing dyadic between dipoles; spherical self cell approximation; single oblique plane-wave source',
      'h_m':h,'cells_xyz':[nx,ny,nz], 'included_material_cells':int(n),
      'approx_relative_linear_residual':alg_res,'gmres_info':int(info),'gmres_iterations':len(its),
      'gmres_last_preconditioned_residual':(its[-1] if its else None),'wall_seconds':time.perf_counter()-t,
      'first_born_far_forward_xyz_V':[ [v.real,v.imag] for v in born ],
      'multi_scattered_far_forward_xyz_V':[ [v.real,v.imag] for v in far ],
      'full_multiscattering_minus_first_born_far_norm_V':float(np.linalg.norm(far-born)),
      'scattered_E_at_detector_xyz_Vperm':[ [v.real,v.imag] for v in near ],
      'detector_location_m':rd.tolist(),
      'limit':'No exact cubical self-term, no voxel quadrature enclosure, no continuum residual or certified angular mode decomposition. This is a coarse full-vector finite DDA benchmark, not all 29 independent outgoing solutions.'}
    return out

if __name__=='__main__':
    outs=[]
    for h in [0.00333333333333,0.0025,0.002]:
        print('starting',h,flush=True)
        x=solve(h);outs.append(x)
        print('done',x['included_material_cells'],'gmres',x['gmres_iterations'],x['gmres_info'],'res',x['approx_relative_linear_residual'],'sec',x['wall_seconds'],flush=True)
        print('forward',x['multi_scattered_far_forward_xyz_V'],'born diff',x['full_multiscattering_minus_first_born_far_norm_V'],flush=True)
    (ROOT/'R42_VECTOR_DDA_BENCHMARK.json').write_text(json.dumps(outs,indent=2)+'\n')

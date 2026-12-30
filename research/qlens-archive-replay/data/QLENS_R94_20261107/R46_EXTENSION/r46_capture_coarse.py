#!/usr/bin/env python3
"""Recompute R43 full-vector DDA with:
  * exact analytic graded-cylinder cell-averaged contrast,
  * exact center-collocation Maxwell cube Green integrals for neighbor stencils,
  * exact constant-voxel far-field form factor.
These do NOT certify continuous Maxwell solutions; all results are finite-dimensional surrogates.
"""
from pathlib import Path
import sys
sys.path.insert(0,"/mnt/data/qlens_r44_work")
sys.path.insert(0,str(Path(__file__).resolve().parent.parent / "R44_EXTENSION"))
import math,json,time
import numpy as np
from scipy.sparse.linalg import gmres,LinearOperator
from scipy.special import jv,roots_legendre
ROOT=Path(__file__).resolve().parent
def cubical_self(h,n=64):
    """R43 distributionally exact cube self formula; Gaussian face quadrature."""
    a=h/2
    z,w=roots_legendre(n)
    y=(z+1)*a/2; wy=w*a/2
    yy,zz=np.meshgrid(y,y,indexing='ij'); ww=wy[:,None]*wy[None,:]
    r=np.sqrt(a*a+yy*yy+zz*zz)
    t=K0*r
    F=(np.exp(1j*t)*(1-1j*t)-1)/(K0*K0)
    J=24*a*np.sum(ww*F/r**3)
    return -1/3 + K0*K0*J/(6*np.pi)
from r44_voxel_geometry import xy_moment_square
from r44_offdiagonal_kernel import direct_volume
C0=299792458.; FREQ=30e9; K0=2*np.pi*FREQ/C0; A=.025; LEN=.010
BETA=.5; DELTA=.03; KT=.30*K0;KZ=np.sqrt(K0*K0-KT*KT)

def solve(h=.0025,rtol=1e-7, all_modes=False, near_radius=1):
    t0=time.perf_counter()
    nx=2*int(np.ceil(A/h));ny=nx;nz=2*int(np.ceil(LEN/(2*h)))
    xx=(np.arange(nx)-(nx-1)/2)*h;yy=(np.arange(ny)-(ny-1)/2)*h;zz=(np.arange(nz)-(nz-1)/2)*h
    X,Y,Z=np.meshgrid(xx,yy,zz,indexing='ij')
    # exact cell-average susceptibility for the analytic cylinder
    chi=np.zeros((nx,ny,nz),complex)
    for i,x in enumerate(xx):
        for j,y in enumerate(yy):
            m,_=xy_moment_square(x-h/2,x+h/2,y-h/2,y+h/2)
            if m>0:
                for iz,z in enumerate(zz):
                    t=max(0.,min(z+h/2,LEN/2)-max(z-h/2,-LEN/2))
                    chi[i,j,iz]=-BETA*m*t/(A*A*h**3*(1+1j*DELTA))
    mask=(abs(chi)>1e-17)
    S=cubical_self(h)
    aeff=chi/(1-chi*S)
    Ein=np.zeros((nx,ny,nz,3),complex)
    Ein[...,1]=np.exp(1j*(KT*X+KZ*Z))
    pad=(2*nx,2*ny,2*nz)
    di=np.arange(-(nx-1),nx);dj=np.arange(-(ny-1),ny);dk=np.arange(-(nz-1),nz)
    DX,DY,DZ=np.meshgrid(di*h,dj*h,dk*h,indexing='ij')
    RR=np.sqrt(DX*DX+DY*DY+DZ*DZ);valid=RR>0
    R_safe=np.where(valid,RR,1)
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
    # Intercell exact cube integral for offsets in a finite stencil, no singular x-inside-cell.
    # "exact" means exact volume integral formula; values evaluated numerically by Gauss.
    count_stencil=0
    for dx in range(-near_radius,near_radius+1):
      for dy in range(-near_radius,near_radius+1):
       for dz in range(-near_radius,near_radius+1):
        if (dx,dy,dz)==(0,0,0):continue
        if abs(dx)>=nx or abs(dy)>=ny or abs(dz)>=nz:continue
        tensor=direct_volume(np.array([dx,dy,dz])*h,h,n=28)
        ii=dx%(2*nx);jj=dy%(2*ny);kk=dz%(2*nz)
        KG[:,:,ii,jj,kk]=tensor
        count_stencil+=1
    Kfft=np.fft.fftn(KG,axes=(-3,-2,-1))
    idx=np.flatnonzero(mask.ravel());n=idx.size
    eff=aeff.ravel()[idx]
    rhs=(eff[:,None]*Ein.reshape(-1,3)[idx]).reshape(-1)
    def conv(vec):
        full=np.zeros((nx*ny*nz,3),complex);full[idx]=vec.reshape(n,3)
        block=np.zeros((3,)+pad,complex)
        block[:,0:nx,0:ny,0:nz]=full.reshape(nx,ny,nz,3).transpose(3,0,1,2)
        W=np.einsum('ijxyz,jxyz->ixyz',Kfft,np.fft.fftn(block,axes=(-3,-2,-1)),optimize=True)
        ret=np.fft.ifftn(W,axes=(-3,-2,-1))[:,0:nx,0:ny,0:nz]
        return ret.transpose(1,2,3,0).reshape(-1,3)[idx]
    def mv(v):return (v.reshape(n,3)-eff[:,None]*conv(v)).reshape(-1)
    op=LinearOperator((3*n,3*n),matvec=mv,dtype=complex)
    q,info=gmres(op,rhs,rtol=rtol,atol=0.,restart=30,maxiter=30)
    rnorm=float(np.linalg.norm(mv(q)-rhs)/np.linalg.norm(rhs))
    q=q.reshape(n,3)
    points=np.vstack([X.ravel()[idx],Y.ravel()[idx],Z.ravel()[idx]]).T
    # R46 strictly new output: preserve polarization degrees of freedom
    if np.isclose(h,.0025):
        chi_material=chi.ravel()[idx]
        inc_material=Ein.reshape(-1,3)[idx]
        W=q/chi_material[:,None]-inc_material
        np.savez_compressed(ROOT/'R46_COARSE_PHYSICAL_LIFT_INPUT.npz',
            cell_centers_m=points,
            cell_averaged_chi=chi_material,
            polarization_q=q,
            incident_E_at_centers=inc_material,
            scattered_E_coefficient=W,
            h_m=h, frequency_Hz=FREQ,
            note='R44 solved cell-centered P and E. Not a continuum residual certificate.')
    s=np.array([KT/K0,0,KZ/K0]);s=s/np.linalg.norm(s)
    trans=np.eye(3)-np.outer(s,s)
    phase=np.exp(-1j*K0*(points@s))
    coeff=K0*K0*h**3/(4*np.pi)
    point_far=coeff*trans@(np.sum(q*phase[:,None],axis=0))
    # Exact far-field of each constant polarization cube, by separability of Fourier transform.
    form=float(np.prod(np.sinc(K0*s*h/(2*np.pi))))
    far=point_far*form
    exact_born_forward= -K0*K0*BETA*A*A*LEN/(8*(1+1j*DELTA))
    point_born=coeff*trans@(np.sum(rhs.reshape(n,3)*phase[:,None],axis=0))
    out={'kind':'R44_DISCRETE_FULL_VECTOR_APPROX_NOT_CONTINUUM_CERTIFIED',
         'h_mm':h*1000,'n_material_voxels_including_partial':int(n),
         'n_exact_intercell_offsets':int(count_stencil),'intercell_neighborhood_radius':int(near_radius),
         'shape_mode':'exact analytic cylinder cell-averaged chi; uniform voxel polarization model',
         'near_kernel':'exact cubical center-collocation dyadic smooth volume quadrature',
         'other_kernel':'center point dyadic approximate',
         'self_kernel':'cube exact center self integral, smooth numerical quadrature',
         'far_kernel':'exact Fourier transform of constant cube polarization',
         'relative_algebraic_residual':rnorm,'gmres_info':int(info),
         'full_plane_wave_point_far_y_real_imag':[float(point_far[1].real),float(point_far[1].imag)],
         'full_plane_wave_cube_far_y_real_imag':[float(far[1].real),float(far[1].imag)],
         'cube_far_factor':form,'self_only_no_intercell_y_real_imag':[float(point_born[1].real),float(point_born[1].imag)],
         'continuum_exact_first_born_y_real_imag':[float(exact_born_forward.real),float(exact_born_forward.imag)],
         'wall_seconds':time.perf_counter()-t0}
    if all_modes:
        phi=np.arctan2(Y,X);rad=np.sqrt(X*X+Y*Y)
        cphi=np.cos(phi);sphi=np.sin(phi);zn=np.exp(1j*KZ*Z)
        recon=np.zeros(3,complex)
        modes=[]
        for m in range(-14,15):
            jm=jv(m-1,KT*rad);jp=jv(m+1,KT*rad)
            er=(1j**(m-1))/(2j)*(jm+jp)
            ep=(1j**(m-1))/2*(jm-jp)
            spin=np.exp(1j*m*phi)*zn
            einm=np.zeros_like(Ein)
            einm[...,0]=spin*(er*cphi-ep*sphi)
            einm[...,1]=spin*(er*sphi+ep*cphi)
            bm=(eff[:,None]*einm.reshape(-1,3)[idx]).reshape(-1)
            qm,infom=gmres(op,bm,rtol=rtol,atol=0.,restart=30,maxiter=30)
            rm=float(np.linalg.norm(mv(qm)-bm)/max(np.linalg.norm(bm),1e-300))
            qm=qm.reshape(n,3)
            fvec=coeff*form*trans@(np.sum(qm*phase[:,None],axis=0))
            recon+=fvec
            modes.append({'m':m,'gmres_info':int(infom),'relative_algebraic_residual':rm,
                          'cube_far_y_real_imag':[float(fvec[1].real),float(fvec[1].imag)]})
        out['29_modal_results']=modes
        out['29_modal_sum_far_y_real_imag']=[float(recon[1].real),float(recon[1].imag)]
        out['29_modal_sum_minus_plane_wave_far_norm_V']=float(np.linalg.norm(recon-far))
        out['wall_seconds_all_modes']=time.perf_counter()-t0
    return out

if __name__=='__main__':
    r=solve(h=.0025,rtol=1e-9,all_modes=False,near_radius=1)
    (ROOT/'R46_CAPTURED_COARSE_FAR.json').write_text(json.dumps(r,indent=2)+'\n')
    print('R46 saved',r['n_material_voxels_including_partial'],'complex 3-vector polarization cells', 'residual',r['relative_algebraic_residual'])

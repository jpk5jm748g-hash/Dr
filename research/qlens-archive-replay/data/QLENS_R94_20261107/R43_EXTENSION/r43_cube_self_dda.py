#!/usr/bin/env python3
"""R42: full 3-component ELECTROMAGNETIC finite-grid DDA (FFT convolution).
True free-space outgoing dyadic Green is used between cells. Self-cell handled by
Clausius-Mossotti + radiative reaction APPROXIMATION. No continuous Maxwell a
posteriori bound, no certified 29 independent modal solutions, no measured fields.
Only reproducible numerical surrogate to assess multiple scattering vs Born.
"""
import json,math,sys,time
from scipy.special import roots_legendre
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import gmres,LinearOperator
from scipy.special import jv
ROOT=Path(__file__).resolve().parent
C0=299792458.; FREQ=30e9; K0=2*np.pi*FREQ/C0; A=.025; LEN=.010
BETA=.5; DELTA=.03; KT=.30*K0;KZ=np.sqrt(K0*K0-KT*KT)

def cubical_self(h,n=64):
    """Finite cubical-cell diagonal dyadic self interaction; smooth 2D face quadrature.

    The expression is exact mathematically; the Gauss quadrature is numerical
    (not an enclosure/interval certificate).  Assumes constant cell polarization.
    """
    a=h/2
    z,w=roots_legendre(n)
    y=(z+1)*a/2; wy=w*a/2
    yy,zz=np.meshgrid(y,y,indexing='ij'); ww=wy[:,None]*wy[None,:]
    r=np.sqrt(a*a+yy*yy+zz*zz)
    t=K0*r
    F=(np.exp(1j*t)*(1-1j*t)-1)/(K0*K0)
    J=24*a*np.sum(ww*F/r**3)
    return -1/3 + K0*K0*J/(6*np.pi)

def solve(h=0.0033333,rtol=1e-7, all_modes=False, self_model='cube'):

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
    if self_model == 'cube':
        S=cubical_self(h)
        aeff=chi/(1-chi*S)
    elif self_model == 'r42':
        S=-1/3+1j*K0**3*h**3/(6*np.pi)
        base=chi/(1+chi/3)
        aeff=base/(1-1j*K0**3*h**3/(6*np.pi)*base)
    else: raise ValueError('self_model must be cube or r42')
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
      'self_model':self_model,'self_coefficient':[float(S.real),float(S.imag)],'h_m':h,'cells_xyz':[nx,ny,nz], 'included_material_cells':int(n),
      'approx_relative_linear_residual':alg_res,'gmres_info':int(info),'gmres_iterations':len(its),
      'gmres_last_preconditioned_residual':(its[-1] if its else None),'wall_seconds':time.perf_counter()-t,
      'first_born_far_forward_xyz_V':[ [v.real,v.imag] for v in born ],
      'multi_scattered_far_forward_xyz_V':[ [v.real,v.imag] for v in far ],
      'full_multiscattering_minus_first_born_far_norm_V':float(np.linalg.norm(far-born)),
      'scattered_E_at_detector_xyz_Vperm':[ [v.real,v.imag] for v in near ],
      'detector_location_m':rd.tolist(),
      'limit':'No exact cubical self-term, no voxel quadrature enclosure, no continuum residual or certified angular mode decomposition. This is a coarse full-vector finite DDA benchmark, not all 29 independent outgoing solutions.'}
    if all_modes:
        # Each vector cylindrical angular harmonic is a separate oblique-wave Maxwell
        # incident solution. The FFT DDA discretization is Cartesian and is NOT
        # rotation-equivariant at finite h: only the CONTINUUM operator commutes.
        phi=np.arctan2(Y,X)
        rad=np.sqrt(X*X+Y*Y)
        cphi=np.cos(phi);sphi=np.sin(phi)
        zn=np.exp(1j*KZ*Z)
        full_reconstructed=np.zeros(3,complex)
        modal=[]
        for m in range(-14,15):
            jm=jv(m-1,KT*rad);jp=jv(m+1,KT*rad)
            er=(1j**(m-1))/(2j)*(jm+jp)
            ep=(1j**(m-1))/2*(jm-jp)
            spin=np.exp(1j*m*phi)*zn
            einm=np.zeros_like(Ein)
            einm[...,0]=spin*(er*cphi-ep*sphi)
            einm[...,1]=spin*(er*sphi+ep*cphi)
            # z component is zero for each angular projection of the y-linear incidence.
            bm=(eff[:,None]*einm.reshape(-1,3)[idx]).reshape(-1)
            qm,infom=gmres(operator,bm,rtol=rtol,atol=0.,restart=30,maxiter=30)
            rnorm=float(np.linalg.norm(mv(qm)-bm)/max(np.linalg.norm(bm),1e-300))
            qm=qm.reshape(n,3)
            fvec=coeff*trans@(np.sum(qm*phase[:,None],axis=0))
            full_reconstructed+=fvec
            modal.append({'m':m,'iterative_info':int(infom),'relative_algebraic_residual':rnorm,
                          'forward_far_y_real':float(fvec[1].real),'forward_far_y_imag':float(fvec[1].imag),
                          'far_amplitude_vector_norm_V':float(np.linalg.norm(fvec))})
        out['29_discrete_vector_modal_handoffs']={
            'n_modal_solutions':len(modal),'modal_output':modal,
            'sum_far_reconstructed_xyz_V':[[float(v.real),float(v.imag)] for v in full_reconstructed],
            'full_plane_wave_far_xyz_V':[[float(v.real),float(v.imag)] for v in far],
            'angular_truncation_plus_solver_discrete_far_difference_V':float(np.linalg.norm(full_reconstructed-far)),
            'maximum_modal_relative_algebraic_residual':max(y['relative_algebraic_residual'] for y in modal),
            'continuum_certification':'NOT CLOSED: all 29 DISCRETE vector dipole responses obtained; no exact self-cell dyadic integral and no continuum VIE residual interval bounds'}
        out['wall_seconds_with_modal_solutions']=time.perf_counter()-t
    return out

if __name__=='__main__':
    outs=[]
    for h in [0.0025,0.00125,0.000625,0.0005]:
        print('R43 corrected cube self h=',h,flush=True)
        r=solve(h,all_modes=False,self_model='cube')
        outs.append(r)
        print('done',h,r['included_material_cells'],r['approx_relative_linear_residual'],r['multi_scattered_far_forward_xyz_V'],flush=True)
    (ROOT/'R43_CUBE_SELF_DDA_NUMERIC.json').write_text(json.dumps(outs,indent=2)+'\n')

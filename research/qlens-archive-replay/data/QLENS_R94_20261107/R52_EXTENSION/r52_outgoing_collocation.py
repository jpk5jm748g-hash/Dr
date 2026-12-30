#!/usr/bin/env python3
"""R52 exact-voxel-integral outgoing Maxwell *collocation* solve.

This is a self-consistent finite-dimensional point-collocation model for the
R51 material samples, NOT a certified continuum Maxwell solution. Every
inter-cell kernel is a full cube integral (Gauss quadrature); the cubical
self tensor uses the R43 distributional identity. No periodic Green operator
or ad hoc finite scattering-domain boundary is used for this solver.
"""
from pathlib import Path
import json, sys,time
import numpy as np
from scipy.special import roots_legendre
from scipy.sparse.linalg import LinearOperator,gmres

START=time.time()
OUT=Path(__file__).parent
ROOT=(OUT.parent/'R51_EXTENSION') if (OUT.parent/'R51_EXTENSION').exists() else (OUT/'QLENS_R51_20261101'/'R51_EXTENSION')
z=np.load(ROOT/'R51_T3_FULLCURL_SOLUTION.npz')
CHI0=z['chi']; EIN0=z['incident_sample']; WPER=z['W_periodic_scattered']; h=.0025
k=2*np.pi*30e9/299792458.
indices=np.argwhere(abs(CHI0)>0)
imin=indices.min(axis=0); imax=indices.max(axis=0)+1
CHI=CHI0[imin[0]:imax[0],imin[1]:imax[1],imin[2]:imax[2]]
EIN=EIN0[imin[0]:imax[0],imin[1]:imax[1],imin[2]:imax[2]]
WP=WPER[imin[0]:imax[0],imin[1]:imax[1],imin[2]:imax[2]]
shape=CHI.shape;nx,ny,nz=shape
mask=np.abs(CHI)>0
idx=np.flatnonzero(mask.ravel());nn=len(idx)
chi_mask=CHI.ravel()[idx]; Ein_mask=EIN.reshape(-1,3)[idx]; Wper_mask=WP.reshape(-1,3)[idx]
NPper=chi_mask[:,None]*(Ein_mask+Wper_mask)
axes=[(np.arange(n)-n/2+.5)*h for n in CHI0.shape]
points_global=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1)
points=points_global[imin[0]:imax[0],imin[1]:imax[1],imin[2]:imax[2]].reshape(-1,3)[idx]

# Global defaults: n=8,11 quadrature; scalar S cube high precision.
def cube_self(n=96):
    aa=h/2
    x,w=roots_legendre(n)
    y=(x+1)*aa/2; wy=w*aa/2
    Y,Z=np.meshgrid(y,y,indexing='ij'); wyw=wy[:,None]*wy[None,:]
    r=np.sqrt(aa*aa+Y*Y+Z*Z);t=k*r
    F=(np.exp(1j*t)*(1-1j*t)-1)/(k*k)
    Js=24*aa*np.sum(wyw*F/r**3)
    return -1/3 + k*k*Js/(6*np.pi)

def volume_tensors_positive(nquad):
    q,w=roots_legendre(nquad)
    t=q*h/2; wt=w*h/2
    xx,yy,zz=np.meshgrid(t,t,t,indexing='ij')
    off=np.stack([xx.ravel(),yy.ravel(),zz.ravel()],axis=-1)
    weights=np.prod(np.stack(np.meshgrid(wt,wt,wt,indexing='ij'),axis=-1).reshape(-1,3),axis=1)
    dx,dy,dz=np.meshgrid(np.arange(nx),np.arange(ny),np.arange(nz),indexing='ij')
    positive=np.stack([dx.ravel(),dy.ravel(),dz.ravel()],axis=-1)
    vals=np.empty((len(positive),3,3),dtype=complex)
    for start in range(0,len(positive),64):
        ids=np.arange(start,min(len(positive),start+64))
        r0=positive[ids].astype(float)*h
        dr=r0[:,None,:]-off[None,:,:]
        rr=np.linalg.norm(dr,axis=2)
        # self needs distributional treatment; direct formula singular at r=0
        rr_safe=np.maximum(rr,1.e-14)
        unit=dr/rr_safe[:,:,None]
        kr=k*rr_safe
        ga=k*k*np.exp(1j*kr)/(4*np.pi*rr_safe)
        a=1+1j/kr-1/kr**2
        b=-1-3j/kr+3/kr**2
        gwt=weights[None,:]*ga
        Kmat=np.einsum('bq,bq->b',gwt,a)[:,None,None]*np.eye(3)[None,:,:]
        Kmat+=np.einsum('bq,bq,bqi,bqj->bij',gwt,b,unit,unit,optimize=True)
        vals[ids]=Kmat
    vals[0]=cube_self()*np.eye(3)
    return positive, vals

def create_kernel(nquad):
    positive,vals=volume_tensors_positive(nquad)
    dims=(2*nx,2*ny,2*nz)
    KG=np.zeros((3,3)+dims,dtype=complex)
    for (x,y,z),mat in zip(positive,vals):
        for sx in ((1,-1) if x else (1,)):
            for sy in ((1,-1) if y else (1,)):
                for sz in ((1,-1) if z else (1,)):
                    signs=np.array([sx,sy,sz])
                    ijk=((sx*x)%dims[0],(sy*y)%dims[1],(sz*z)%dims[2])
                    KG[:,:,*ijk]=signs[:,None]*mat*signs[None,:]
    KG_fft=np.fft.fftn(KG,axes=(-3,-2,-1))
    return KG_fft

def make_operator(Kfft):
    dims=Kfft.shape[-3:]
    def conv(p):
        field=np.zeros((nx*ny*nz,3),dtype=complex);field[idx]=p.reshape(-1,3)
        blk=np.zeros((3,)+dims,dtype=complex)
        blk[:,:nx,:ny,:nz]=field.reshape(nx,ny,nz,3).transpose(3,0,1,2)
        fv=np.fft.fftn(blk,axes=(-3,-2,-1))
        W=np.fft.ifftn(np.einsum('ijxyz,jxyz->ixyz',Kfft,fv,optimize=True),axes=(-3,-2,-1))
        return W[:,:nx,:ny,:nz].transpose(1,2,3,0).reshape(-1,3)[idx]
    def matvec(q):
        p=q.reshape(nn,3)
        return (p-chi_mask[:,None]*conv(p)).ravel()
    return conv,matvec

def farfield(s,p):
    s=np.array(s,float); s=s/np.linalg.norm(s)
    trans=np.eye(3)-np.outer(s,s)
    phase=np.exp(-1j*k*(points@s))
    form=np.prod(np.sinc(k*s*h/(2*np.pi)))
    return k*k/(4*np.pi)*h**3*form*(trans@np.sum(p*phase[:,None],axis=0))

def run(nquad,rtol=2e-11):
    t0=time.time()
    FFTK=create_kernel(nquad)
    print('QUAD',nquad,'kernel built secs',time.time()-t0,flush=True)
    conv,mv=make_operator(FFTK)
    rhs=(chi_mask[:,None]*Ein_mask).ravel()
    hist=[]
    def callback(resid): hist.append(float(resid))
    op=LinearOperator((3*nn,3*nn),matvec=mv,dtype=complex)
    q,info=gmres(op,rhs,rtol=rtol,atol=0,restart=40,maxiter=30,callback=callback,callback_type='pr_norm')
    q=q.reshape(nn,3)
    absres=np.linalg.norm(mv(q.ravel())-rhs)
    relres=absres/np.linalg.norm(rhs)
    induced_residual_periodic=np.linalg.norm(mv(NPper.ravel())-rhs)/np.linalg.norm(rhs)
    d=np.linalg.norm(q-NPper)/np.linalg.norm(NPper)
    s=[.3,0,np.sqrt(1-.3**2)]
    f=farfield(s,q); fp=farfield(s,NPper)
    vals={
        'quadrature_order':nquad,'GMRES_status':int(info),'GMRES_iter':len(hist),
        'relative_discrete_linear_residual':float(relres),
        'absolute_discrete_linear_residual_norm':float(absres),
        'relative_R51_periodic_polarization_discrete_outgoing_residual':float(induced_residual_periodic),
        'relative_polarization_difference_R51_periodic_to_open_collocation':float(d),
        'open_far_y_V':[float(f[1].real),float(f[1].imag)],
        'periodic_source_far_y_V':[float(fp[1].real),float(fp[1].imag)],
        'open_far_vector_V_real_imag':[f.real.tolist(),f.imag.tolist()],
        'relative_far_field_difference_R51_source':float(np.linalg.norm(f-fp)/np.linalg.norm(fp)),
        'max_polarization_abs':float(np.max(np.linalg.norm(q,axis=1))),
        'time_s':float(time.time()-t0),
        'sampled_voxels':int(nn), 'fft_convolution_shape':FFTK.shape[-3:]
    }
    np.savez_compressed(OUT/f'R52_OPEN_COLLOCATION_Q{nquad}.npz',polarization=q,chi=chi_mask,points=points,source_periodic=NPper)
    print('RESULT',json.dumps(vals,indent=2),flush=True)
    return vals

if __name__=='__main__':
    print('grid local shape',shape,'masked',nn,'k',k,'points min/max',points.min(axis=0),points.max(axis=0),flush=True)
    orders=[int(x) for x in sys.argv[1:]] if len(sys.argv)>1 else [8,12]
    results=[run(n) for n in orders]
    (OUT/'R52_OPEN_COLLOCATION_AUDIT.json').write_text(json.dumps({'description':'Exact cubical voxel integral point-collocation free-space outgoing Maxwell dyadic. Quadrature approximate; continuum solution not certified.','material_source':'R51 sampled 1264 voxel graded plasma chi and incident field','results':results},indent=2))

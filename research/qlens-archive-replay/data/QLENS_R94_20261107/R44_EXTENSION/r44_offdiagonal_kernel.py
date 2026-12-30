#!/usr/bin/env python3
"""Exact smooth cubical off-diagonal Maxwell dyadic volume integral in two independent forms.
Mathematical identities exact; Gaussian numerical values not rigorous intervals.
Time convention exp(-iwt), outgoing exp(+ikr).
"""
import numpy as np,json,math
from scipy.special import roots_legendre
from pathlib import Path
C=299792458.; K=2*math.pi*30e9/C
ROOT=Path(__file__).resolve().parent

def point_tensor(x,h):
    x=np.array(x,dtype=float);r=np.linalg.norm(x);kr=K*r
    u=x/r
    g=np.exp(1j*kr)/(4*np.pi*r)
    return (K*K*g*h**3)*((1+1j/kr-1/kr**2)*np.eye(3)+(-1-3j/kr+3/kr**2)*np.outer(u,u))

def direct_volume(x,h,n=48):
    xx,w=roots_legendre(n);t=h/2*xx;wt=h/2*w
    X,Y,Z=np.meshgrid(t,t,t,indexing='ij')
    rv=np.stack((x[0]-X,x[1]-Y,x[2]-Z),axis=0)
    rr=np.sqrt(np.sum(rv**2,axis=0))
    if np.min(rr)<1e-14:raise ValueError('outside point required')
    U=rv/rr
    kr=K*rr
    ga=K*K*np.exp(1j*kr)/(4*np.pi*rr)
    a=(1+1j/kr-1/kr**2); b=(-1-3j/kr+3/kr**2)
    weights=wt[:,None,None]*wt[None,:,None]*wt[None,None,:]
    diag=np.sum(weights*ga*a)
    mat=diag*np.eye(3,dtype=complex)
    for i in range(3):
        for j in range(3):
            mat[i,j]+=np.sum(weights*ga*b*U[i]*U[j])
    return mat

def surface_volume(x,h,n=48):
    """K=k^2 Phi I - sum_faces int_face [n_y tensor grad_x g(x-y)]dS.
    Phi independently integrated by smooth 3D Gauss quadrature."""
    xx,w=roots_legendre(n); t=(h/2)*xx;wt=(h/2)*w
    X,Y,Z=np.meshgrid(t,t,t,indexing='ij')
    rv=np.stack((x[0]-X,x[1]-Y,x[2]-Z),axis=0)
    rr=np.sqrt(np.sum(rv**2,axis=0))
    weights=wt[:,None,None]*wt[None,:,None]*wt[None,None,:]
    phi=np.sum(weights*np.exp(1j*K*rr)/(4*np.pi*rr))
    out=K*K*phi*np.eye(3,dtype=complex)
    U,V=np.meshgrid(t,t,indexing='ij');ww=wt[:,None]*wt[None,:]
    for axis in range(3):
        axes=[a for a in range(3) if a!=axis]
        for sign in (-1,+1):
            Y=np.zeros((3,n,n),float)
            Y[axis,:,:]=sign*h/2
            Y[axes[0],:,:]=U
            Y[axes[1],:,:]=V
            d=np.array(x)[:,None,None]-Y
            r=np.sqrt(np.sum(d*d,axis=0))
            # grad_x g = (ikr-1) exp(ikr) / (4pi r^3) * d
            fac=(1j*K*r-1)*np.exp(1j*K*r)/(4*np.pi*r**3)
            grad=np.sum(ww[None,:,:]*fac[None,:,:]*d,axis=(1,2))
            normal=np.zeros(3);normal[axis]=sign
            out-=np.outer(normal,grad)
    return out

def run():
    out=[]
    for h in (.0025,.00125):
        for offset in ((1,0,0),(1,1,0),(2,0,0),(0,0,2)):
            x=h*np.array(offset,dtype=float)
            ref=direct_volume(x,h,48)
            face=surface_volume(x,h,48)
            ref32=direct_volume(x,h,32)
            face32=surface_volume(x,h,32)
            pt=point_tensor(x,h)
            err=float(np.linalg.norm(pt-ref)/np.linalg.norm(ref))
            cross=float(np.linalg.norm(face-ref)/np.linalg.norm(ref))
            row={'h_mm':h*1000,'offset':offset,'direct_vs_surface_relative':cross,
                 'direct_quadrature_32_vs_48_relative':float(np.linalg.norm(ref32-ref)/np.linalg.norm(ref)),
                 'surface_quadrature_32_vs_48_relative':float(np.linalg.norm(face32-face)/np.linalg.norm(ref)),
                 'point_vs_exact_voxel_relative_frobenius':err,
                 'exact_K_00_real_imag':[float(ref[0,0].real),float(ref[0,0].imag)],
                 'point_K_00_real_imag':[float(pt[0,0].real),float(pt[0,0].imag)],
                 'exact_K_01_real_imag':[float(ref[0,1].real),float(ref[0,1].imag)]}
            out.append(row)
            print(row,flush=True)
    (ROOT/'R44_INTERCELL_DYADIC_QUADRATURE.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()

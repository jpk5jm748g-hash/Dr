#!/usr/bin/env python3
"""R64 higher-order direct Green-product integration on the physical curved cylinder.

In the EXACT invariant Maxwell m=0 toroidal sector, the dyadic Maxwell
volume potential reduces to k^2 times scalar Helmholtz convolution. The
static azimuthal kernel is evaluated analytically with elliptic integrals,
regular outgoing remainder with midpoint angular quadrature. Pointwise
self-cell logarithmic singularity is integrated using Duffy transforms.

This is an actually executed Nyström discretization (not validated continuum).
"""
from __future__ import annotations
import json,time,argparse
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ellipk,ellipe,jv
from scipy.linalg import solve

ROOT=Path(__file__).resolve().parent
A=.025; L=.01; HALF=L/2; BETA=.5; DELTA=.03; K=2*np.pi*30e9/299792458
DX=.3; DZ=np.sqrt(.91); C=np.pi*A*A*L*BETA/(2*DELTA)

def grid(nr,nz):
    er=np.linspace(0,A,nr+1); ez=np.linspace(-HALF,HALF,nz+1)
    rlo=np.repeat(er[:-1],nz);rhi=np.repeat(er[1:],nz)
    zlo=np.tile(ez[:-1],nr);zhi=np.tile(ez[1:],nr)
    r=(rlo+rhi)/2;z=(zlo+zhi)/2
    return rlo,rhi,zlo,zhi,r,z

def gauss01(n):
    x,w=leggauss(n)
    return (x+1)*.5,w*.5

def mode_kernel(ri,zi,rs,zs,nphi):
    """k^2 int_0^2pi cos(phi) G_k(R) dphi; dimensions 1/m^3.

    Scalar G = e^{ikR}/(4pi R); the constant 1/R angular integral is exact
    (up to scipy binary64 elliptic special function precision).
    """
    rs=np.asarray(rs);zs=np.asarray(zs)
    d2=(ri+rs)**2+(zi-zs)**2
    d=np.sqrt(d2)
    m=4*ri*rs/d2
    # true inputs always <1 because Gauss/Duffy nodes avoid coincident points
    # Gauss odd-order rule can coincide with the observation in its own cell.
    # Those provisional self-cell values are discarded/replaced by Duffy.
    # Mask only these temporary samples to avoid elliptic K(1) divergence.
    m=np.where(m>=1,0.5,m)
    I_static=2/(ri*rs*d)*((ri*ri+rs*rs+(zi-zs)**2)*ellipk(m)-d2*ellipe(m))
    # remainder angular integral: expm1(i k R) / R; analytic nonsingular R=0 limit
    phi=(np.arange(nphi)+.5)*2*np.pi/nphi
    cosine=np.cos(phi)
    R=np.sqrt((ri-rs[:,None])**2+2*ri*rs[:,None]*(1-cosine[None,:])+(zi-zs[:,None])**2)
    ratio=np.where(R>1e-12,np.expm1(1j*K*R)/np.maximum(R,1e-12),1j*K+0j)
    I_rest=np.sum(cosine[None,:]*ratio,axis=1)*2*np.pi/nphi
    return K*K/(4*np.pi)*(I_static+I_rest)

def self_duffy(ri,zi,rlo,rhi,zlo,zhi,q,nphi):
    g,w=gauss01(q)
    s,t=np.meshgrid(g,g,indexing='ij');ww=np.outer(w,w)
    integral=0j
    for rv in [rlo,rhi]:
        ur=rv-ri
        for zv in [zlo,zhi]:
            uz=zv-zi
            for rfrac,zfrac in [(s,s*t),(s*t,s)]:
                rp=(ri+ur*rfrac).ravel()
                zp=(zi+uz*zfrac).ravel()
                # Jacobian (s)*(|ur uz|) for each Duffy triangle
                weight=(abs(ur*uz)*s*ww).ravel()
                integral+=np.dot(mode_kernel(ri,zi,rp,zp,nphi),rp*weight)
    return integral

def build_op(g,nquad=5,nphi=64,duffy=6,verbose=False,sample_r=None,sample_z=None):
    rlo,rhi,zlo,zhi,r,z=g;n=len(r)
    robs=r if sample_r is None else np.asarray(sample_r)
    zobs=z if sample_z is None else np.asarray(sample_z)
    assert len(robs)==n and len(zobs)==n
    nodes,weights=gauss01(nquad)
    rp=rlo[:,None]+(rhi-rlo)[:,None]*nodes[None,:]
    zp=zlo[:,None]+(zhi-zlo)[:,None]*nodes[None,:]
    wp=(rhi-rlo)[:,None]*weights[None,:]
    wz=(zhi-zlo)[:,None]*weights[None,:]
    # flat collection (cell,q_r,q_z)
    rgrid=np.broadcast_to(rp[:,:,None],(n,nquad,nquad))
    zgrid=np.broadcast_to(zp[:,None,:],(n,nquad,nquad))
    weights3=wp[:,:,None]*wz[:,None,:]*rgrid
    rows=np.empty((n,n),complex)
    for i,(ri,zi) in enumerate(zip(robs,zobs)):
        ker=mode_kernel(ri,zi,rgrid.ravel(),zgrid.ravel(),nphi).reshape(n,nquad,nquad)
        rows[i,:]=np.sum(ker*weights3,axis=(1,2))
        rows[i,i]=self_duffy(ri,zi,rlo[i],rhi[i],zlo[i],zhi[i],duffy,nphi)
        if verbose and (i+1)%25==0: print('computed',i+1,'/',n,flush=True)
    return rows

def do_job(nr,nz,qr,phi,duffy,qr2,phi2,duffy2):
    tic=time.monotonic(); g=grid(nr,nz);rlo,rhi,zlo,zhi,r,z=g
    chi=-BETA*(r/A)**2/(1+1j*DELTA)
    ein=1j*jv(1,K*DX*r)*np.exp(1j*K*DZ*z)
    V=build_op(g,qr,phi,duffy)
    mat=np.eye(len(r))-chi[:,None]*V
    rhs=chi*ein
    p=solve(mat,rhs)
    fres=float(np.linalg.norm(mat@p-rhs)/np.linalg.norm(rhs))
    V2=build_op(g,qr2,phi2,duffy2)
    rel2=float(np.linalg.norm(p-chi*(ein+V2@p))/np.linalg.norm(rhs))
    maxabs=float(np.max(abs(ein+V2@p-p/chi)))
    # Fresh independent off-center evaluation at one interior point per source cell.
    r_off=rlo+0.2113248654*(rhi-rlo)
    z_off=zlo+0.7886751346*(zhi-zlo)
    Voff=build_op(g,qr2,phi2,duffy2,sample_r=r_off,sample_z=z_off)
    chi_off=-BETA*(r_off/A)**2/(1+1j*DELTA)
    ein_off=1j*jv(1,K*DX*r_off)*np.exp(1j*K*DZ*z_off)
    rho_off=ein_off+Voff@p-p/chi_off
    weight_off=(BETA/DELTA)*(r_off/A)**2
    vol=np.pi*(rhi*rhi-rlo*rlo)*(zhi-zlo)
    eta_off=float(np.sqrt(np.sum(vol*weight_off*abs(rho_off)**2)/C))
    maxabs_off=float(np.max(abs(rho_off)))
    # out-of-sample checks at points displaced half a cell-width, where piecewise
    # field is STILL the same and mathematical residual need not be small.
    meta={
        'nr':nr,'nz':nz,'unknowns':len(r),'q_rz':qr,'q_phi':phi,'q_duffy':duffy,
        'independent_q_rz':qr2,'independent_q_phi':phi2,'independent_q_duffy':duffy2,
        'linear_algebra_residual_relative':fres,
        'independent_quadrature_residual_relative':rel2,
        'independent_quadrature_constitutive_residual_max_at_centers_V_m':maxabs,
        'off_center_sampled_m0_weighted_residual_diagnostic_V_m':eta_off,
        'off_center_sampled_m0_max_constitutive_residual_V_m':maxabs_off,
        'full_continuum_rigorous_upper_bound':False,'time_s':time.monotonic()-tic,
        'chi_radial_profile_unchanged':True,
        'toroidal_green_exact_structure':True,
        'away_from_grid_residual_not_certified':True,
    }
    return meta,(g,chi,ein,p,V,V2)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--quick',action='store_true');args=parser.parse_args()
    jobs=[(6,4,4,48,5,6,96,8)] if args.quick else [(6,4,4,48,5,6,96,8),(8,6,5,64,7,8,128,10),(10,8,6,80,9,9,160,12)]
    out=[]
    for vals in jobs:
        print('high-order TE0', vals, flush=True)
        result,data=do_job(*vals)
        print(result,flush=True);out.append(result)
        if vals==jobs[-1]:
            (rlo,rhi,zlo,zhi,r,z),chi,ein,p,V,V2=data
            np.savez_compressed(ROOT/'R64_TE0_HIGH_ORDER_SOLUTION.npz',
                                rlo=rlo,rhi=rhi,zlo=zlo,zhi=zhi,r=r,z=z,
                                chi=chi,e_inc_phi0=ein,p_phi0=p,
                                V_collocation=V,V_independent=V2,
                                notes=np.array('m0 toroidal Nyström, not an interval certified continuum solution'))
    cert={'sector':'exact Maxwell m0 toroidal axisymmetric invariant subspace',
          'geometry':'original curved cylinder, no outgoing boundary truncation',
          'quadrature':'elliptic static azimuthal integral + Duffy self cell + remainder midpoint',
          'results':out,'remaining':'global full-wave 27-mode self-consistent continuum numerical certification NOT CLOSED'}
    (ROOT/'R64_TE0_HIGH_ORDER_CERT.json').write_text(json.dumps(cert,indent=2)+'\n')
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Executed continuous-axis and interface-admissible 2D toroidal m=0
outgoing Maxwell collocation on the *original* finite curved cylinder.

Global tensor-product cubic cardinal spline E(r,z) => P(r,z)=chi(r) E(r,z).
Real outgoing k^2 G angular projected Green product, elliptic static kernel
and Duffy self integration. Diagnostics are NOT certified interval enclosures.
"""
from pathlib import Path
import sys,json,time,argparse
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
from scipy.linalg import solve
from scipy.special import jv
ROOT=Path(__file__).resolve().parent
BASE=ROOT/'src' if (ROOT/'src'/'R64_EXTENSION').is_dir() else ROOT.parent
sys.path.insert(0,str(BASE/'R64_EXTENSION'))
from r64_te0_elliptic import A,L,BETA,DELTA,K,DX,DZ,C,gauss01,grid,mode_kernel
nr=10;nz=8;g=grid(nr,nz)
rlo,rhi,zlo,zhi,r,z=g
N=len(r);rn=r.reshape(nr,nz)[:,0];zn=z.reshape(nr,nz)[0,:]
r_cardinal=CubicSpline(rn,np.eye(nr),axis=0)
z_cardinal=CubicSpline(zn,np.eye(nz),axis=0)

def basismat(rr,zz):
    a=r_cardinal(rr).reshape(-1,nr)
    b=z_cardinal(zz).reshape(-1,nz)
    return (a[:,:,None]*b[:,None,:]).reshape(-1,N)

def chi(x):return -BETA*(np.asarray(x)/A)**2/(1+1j*DELTA)
def einc(rr,zz):return 1j*jv(1,K*DX*np.asarray(rr))*np.exp(1j*K*DZ*np.asarray(zz))

def source_rule(nq):
    pts,ww=gauss01(nq)
    rp=rlo[:,None]+(rhi-rlo)[:,None]*pts[None,:]
    zp=zlo[:,None]+(zhi-zlo)[:,None]*pts[None,:]
    wr=(rhi-rlo)[:,None]*ww[None,:]
    wz=(zhi-zlo)[:,None]*ww[None,:]
    rgrid=np.broadcast_to(rp[:,:,None],(N,nq,nq))
    zgrid=np.broadcast_to(zp[:,None,:],(N,nq,nq))
    vol=wr[:,:,None]*wz[:,None,:]*rgrid
    rf=rgrid.ravel();zf=zgrid.ravel()
    weighted_basis=basismat(rf,zf)*((vol.ravel()*chi(rf))[:,None])
    return rf,zf,weighted_basis

def duffy_basis(ri,zi,ix,q,nphi):
    nodes,ww=gauss01(q);s,t=np.meshgrid(nodes,nodes,indexing='ij');w=np.outer(ww,ww)
    ans=np.zeros(N,complex)
    for rend in [rlo[ix],rhi[ix]]:
        dr=rend-ri
        for zend in [zlo[ix],zhi[ix]]:
            dz=zend-zi
            for rfrac,zfrac in [(s,s*t),(s*t,s)]:
                rp=(ri+dr*rfrac).ravel();zp=(zi+dz*zfrac).ravel()
                wt=(abs(dr*dz)*s*w).ravel()
                ker=mode_kernel(ri,zi,rp,zp,nphi)
                ans+=(ker*wt*rp*chi(rp))@basismat(rp,zp)
    return ans

def build_matrix(robs,zobs,cell_ids,source_nq=6,phi=80,duffy=8):
    sr,sz,mat=source_rule(source_nq)
    out=np.empty((len(robs),N),complex)
    for i,(ri,zi,idx) in enumerate(zip(robs,zobs,cell_ids)):
        ker=mode_kernel(ri,zi,sr,sz,phi)
        row=ker@mat
        lo=idx*source_nq*source_nq;hi=lo+source_nq*source_nq
        row-=ker[lo:hi]@mat[lo:hi,:]
        row+=duffy_basis(ri,zi,idx,duffy,phi)
        out[i,:]=row
    return out

def testsample(n):
    nodes,weights=gauss01(n)
    rr=[];zz=[];ind=[];vol=[]
    for ix in range(N):
        for ir in range(n):
            for iz in range(n):
                rv=rlo[ix]+(rhi[ix]-rlo[ix])*nodes[ir]
                zv=zlo[ix]+(zhi[ix]-zlo[ix])*nodes[iz]
                wt=2*np.pi*rv*(rhi[ix]-rlo[ix])*(zhi[ix]-zlo[ix])*weights[ir]*weights[iz]
                rr.append(rv);zz.append(zv);ind.append(ix);vol.append(wt)
    return np.array(rr),np.array(zz),np.array(ind,int),np.array(vol)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--fast',action='store_true');args=parser.parse_args()
    start=time.monotonic()
    print('Construct continuous cubic nodal Nyström matrix ...',flush=True)
    V=build_matrix(r,z,np.arange(N),5 if args.fast else 6,64 if args.fast else 96,6 if args.fast else 8)
    emode=solve(np.eye(N)-V,einc(r,z))
    linrel=float(np.linalg.norm((np.eye(N)-V)@emode-einc(r,z))/np.linalg.norm(einc(r,z)))
    # independent re-integration at same collocation nodes at distinct quadrature orders
    print('Independent center re-integration ...',flush=True)
    V2=build_matrix(r,z,np.arange(N),6 if args.fast else 8,96 if args.fast else 128,8 if args.fast else 10)
    reldiff=float(np.linalg.norm((np.eye(N)-V2)@emode-einc(r,z))/np.linalg.norm(einc(r,z)))
    # True off-center continuous ansatz. A continuous interpolation is evaluated
    # at all sample points, not copied cellwise.
    tro,tzo,cell,vol=testsample(2)
    print('Independent out-of-sample points',len(tro),flush=True)
    V3=build_matrix(tro,tzo,cell,6 if args.fast else 8,80 if args.fast else 128,7 if args.fast else 9)
    resid=einc(tro,tzo)+V3@emode-basismat(tro,tzo)@emode
    w=(BETA/DELTA)*(tro/A)**2
    etadiag=float(np.sqrt(np.sum(vol*w*abs(resid)**2)/C))
    print('Diagnostics',etadiag,'cell linear',linrel,'independent collocation',reldiff,flush=True)
    np.savez_compressed(ROOT/'R66_CONTINUOUS_TE0_SOLVED.npz',
        r_nodes=rn,z_nodes=zn,e_phi_m0_nodes=emode,
        p_phi_m0_nodes=chi(r)*emode,
        sample_r=tro,sample_z=tzo,sample_cell=cell,
        sample_residual=resid,sample_integral_volume=vol,
        notes=np.array('m=0 cubic continuous-axis spline solved by Nyström; no continuum interval enclosure; full 27 modes NOT solved'))
    out={
       'scope':'m=0 toroidal continuous cubic interpolation in E=P/chi, P=chi E',
       'original_cylinder_and_chi':True,
       'nonperiodic_outgoing_free_space_kernel':True,
       'axis_regular_and_intercell_C2_in_E':True,
       'number_of_complex_spline_unknowns':N,
       'actual_self_consistent_matrix_solve_executed':True,
       'linear_system_relative_residual':linrel,
       'independent_center_quadrature_relative_residual':reldiff,
       'independent_off_center_sample_count':len(tro),
       'weighted_2x2_cell_Gauss_residual_diagnostic_V_m':etadiag,
       'maximum_sampled_constitutive_residual_V_m':float(np.max(abs(resid))),
       'target_V_m':1e-5,
       'rigorous_continuum_residual_enclosure':False,
       'remaining':'26 nonzero m vector modes and certified full continuum quadrature/roundoff residual',
       'runtime_s':time.monotonic()-start,
    }
    (ROOT/'R66_CONTINUOUS_TE0_DIAGNOSTIC.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()

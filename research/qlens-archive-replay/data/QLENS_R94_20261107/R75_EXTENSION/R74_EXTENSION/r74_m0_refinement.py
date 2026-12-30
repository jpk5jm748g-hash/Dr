#!/usr/bin/env python3
"""Q-LENS R74 independent TE0 solver, exact Maxwell invariant subspace.
Rounding quadrature only; NO strict continuum certification.
Original beta, delta, 30 GHz, outgoing exp(+ikR), finite graded cylinder.
Uses exact Fourier representation, azimuthal trapezoid for smooth/weakly-singular
kernel and tensor Gauss volume cells; solve overdetermined weighted residual.
"""
import os, time, json, argparse
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy.special import jv
from scipy.linalg import lstsq
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import leggauss
A=.025; L=.01; BETA=.5; DELTA=.03
K=2*np.pi*30e9/299792458
C=np.pi*A*A*L*BETA/(2*DELTA)
DX=.3; DZ=np.sqrt(.91)

def gauss(n):
    u,w=leggauss(n); return (u+1)/2,w/2
class Basis:
    def __init__(self,nr,nz):
        self.nr=nr;self.nz=nz;self.n=nr*nz
        self.er=np.linspace(0,A,nr+1);self.ez=np.linspace(-L/2,L/2,nz+1)
        self.rl=np.repeat(self.er[:-1],nz);self.rh=np.repeat(self.er[1:],nz)
        self.zl=np.tile(self.ez[:-1],nr);self.zh=np.tile(self.ez[1:],nr)
        self.rn=(self.er[1:]+self.er[:-1])/2;self.zn=(self.ez[1:]+self.ez[:-1])/2
        self.sr=CubicSpline(self.rn,np.eye(nr),axis=0)
        self.sz=CubicSpline(self.zn,np.eye(nz),axis=0)
    def evaluate(self,r,z):
        rr=self.sr(r).reshape(-1,self.nr);zz=self.sz(z).reshape(-1,self.nz)
        return (rr[:,:,None]*zz[:,None,:]).reshape(-1,self.n)

class AxisRegularSpectralBasis(Basis):
    """Exact axis regularity E_phi(r,z) = (r/a) F(r^2,z), F polynomial in normalized variables.
    Compared to Piecewise CubicSpline same number unknowns, physical axis condition enforced.
    """
    def evaluate(self,r,z):
        from numpy.polynomial.chebyshev import chebvander
        xr=2*(np.asarray(r)/A)**2-1
        xz=2*np.asarray(z)/L
        pr=chebvander(xr,self.nr-1)*(np.asarray(r)/A)[:,None]
        pz=chebvander(xz,self.nz-1)
        return (pr[:,:,None]*pz[:,None,:]).reshape(-1,self.n)
    def samples(self,n):
        x,w=gauss(n)
        r=(self.rl[:,None]+(self.rh-self.rl)[:,None]*x).reshape(self.n,n)
        z=(self.zl[:,None]+(self.zh-self.zl)[:,None]*x).reshape(self.n,n)
        rr=np.broadcast_to(r[:,:,None],(self.n,n,n)).ravel()
        zz=np.broadcast_to(z[:,None,:],(self.n,n,n)).ravel()
        cellvol=(self.rh-self.rl)[:,None,None]*(self.zh-self.zl)[:,None,None]*w[None,:,None]*w[None,None,:]
        measure=np.broadcast_to(cellvol,(self.n,n,n)).ravel()*rr
        return rr,zz,measure

def inc(r,z): return 1j*jv(1,DX*K*r)*np.exp(1j*K*DZ*z)
def chi(r):return -.5/(1+.03j)*(r/A)**2

def apply_green(r0,z0,rs,zs,msrc,nphi=96,block=192):
    """Scalar azimuthal m=0 physical Maxwell volume operator.
    Return (k^2/2Nphi) * sum cos(theta)*exp(ikR)/R times r'dr'dz' source.
    Angular midpoint trapezoid is NOT validated.
    """
    angles=2*np.pi*(np.arange(nphi)+.5)/nphi
    c=np.cos(angles)
    ret=np.empty(len(r0),np.complex128)
    for j in range(len(r0)):
        acc=0j
        for i in range(0,len(rs),block):
            rr=rs[i:i+block]
            rad=np.sqrt((r0[j]-rr[:,None]*c[None,:])**2 + (rr[:,None]*np.sin(angles)[None,:])**2 + (z0[j]-zs[i:i+block,None])**2)
            ker=np.sum(c[None,:]*np.exp(1j*K*rad)/rad,axis=1)
            acc+=ker@msrc[i:i+block]
        ret[j]=K*K/(2*nphi)*acc
    return ret

def make_matrix(basis, nobs=2, nsrc=4, nphi=96):
    tr=time.time();r,z,vol=basis.samples(nobs)
    sr,sz,srcvol=basis.samples(nsrc)
    B=basis.evaluate(r,z)
    Bs=basis.evaluate(sr,sz)
    W=srcvol*chi(sr)
    srcw=Bs*W[:,None]
    angles=2*np.pi*(np.arange(nphi)+.5)/nphi
    c=np.cos(angles);s=np.sin(angles)
    V=np.empty((len(r),basis.n),complex)
    # Potential integration uses exact angular Fourier decomposition, numerical quadrature only.
    for j,(rr,zz) in enumerate(zip(r,z)):
        accum=np.zeros(basis.n,np.complex128)
        for i in range(0,len(sr),192):
            rpr=sr[i:i+192,None]
            rad=np.sqrt(rr*rr+rpr*rpr-2*rr*rpr*c[None,:]+(zz-sz[i:i+192,None])**2)
            # None of the target/source combinations in tested q choices is singular at midpoint angles.
            ag=np.sum(c[None,:]*np.exp(1j*K*rad)/rad,axis=1)
            accum+=ag@srcw[i:i+192]
        V[j]=K*K/(2*nphi)*accum
        if (j+1)%max(1,len(r)//4)==0:print('kernel',j+1,'/',len(r),'sec',round(time.time()-tr,2),flush=True)
    wt=np.sqrt((BETA/DELTA)*(r/A)**2*2*np.pi*vol/C)
    return B,V,inc(r,z),wt,(r,z)

def run(nr,nz,fit,src,phi,check,checksrc,checkphi,mode,fit_only=False):
    t=time.time();b=AxisRegularSpectralBasis(nr,nz) if mode=="spectral" else Basis(nr,nz)
    F,V,rhs,wt,obs=make_matrix(b,fit,src,phi)
    Aop=(F-V)*wt[:,None]
    bvec=rhs*wt
    coeff,_,rank,sing=lstsq(Aop,bvec,lapack_driver='gelsy')
    residual=np.linalg.norm(Aop@coeff-bvec)
    print('FIT',nr,nz,'unknown',b.n,'N',len(bvec),'mode',mode,'eta',residual,'rank',rank,'sec',time.time()-t,flush=True)
    if fit_only:
        hold=None; ncheck=0
    else:
        F2,V2,rhs2,wt2,_=make_matrix(b,check,checksrc,checkphi)
        hold=np.linalg.norm(((F2-V2)@coeff-rhs2)*wt2);ncheck=len(rhs2)
        print('HOLDOUT',nr,nz,'unknown',b.n,'N',ncheck,'eta',hold,'sec',time.time()-t,flush=True)
    ret={'model':'exact invariant TE m=0 Maxwell scalar, chi(r) graded; outgoing 3D Green','nr':nr,'nz':nz,'complex_unknowns':b.n,
         'fit':{'samples_per_cell':fit,'source_Gauss_per_cell':src,'angular_midpoint_N':phi,'residual_V_m':float(residual),'points':len(bvec),'rank':int(rank)},
         'check':{'samples_per_cell':check,'source_Gauss_per_cell':checksrc,'angular_midpoint_N':checkphi,'residual_V_m':(float(hold) if hold is not None else None),'points':ncheck},
         'field_basis':mode,'rigorous_continuum_interval_upper_bound':False,'total_time_s':round(time.time()-t,3)}
    from pathlib import Path
    root=Path(__file__).resolve().parent
    (root/f'R74_TE0_{mode}_{nr}x{nz}_QUADRATURE_DIAGNOSTIC.json').write_text(json.dumps(ret,indent=2)+'\n')
    np.savez_compressed(root/f'R74_TE0_{nr}x{nz}_SOLUTION.npz',E_phi=coeff.reshape(nr,nz),r_nodes=b.rn,z_nodes=b.zn,notes='unvalidated quadrature-based physical TE0 only; NOT full 27 modes')
    return ret
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--nr',type=int,default=10);parser.add_argument('--nz',type=int,default=8)
    parser.add_argument('--fit',type=int,default=2);parser.add_argument('--src',type=int,default=4)
    parser.add_argument('--phi',type=int,default=96);parser.add_argument('--check',type=int,default=3)
    parser.add_argument('--spectral',action='store_true');parser.add_argument('--fit-only',action='store_true');parser.add_argument('--checksrc',type=int,default=5);parser.add_argument('--checkphi',type=int,default=128)
    args=parser.parse_args();run(args.nr,args.nz,args.fit,args.src,args.phi,args.check,args.checksrc,args.checkphi,'spectral' if args.spectral else 'spline',args.fit_only)

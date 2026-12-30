#!/usr/bin/env python3
"""Q-LENS R36 reproducible verification (2026-11-01 KST).
Scientific scope: finite-box 2.5D m=0 TE/TM *Maxwell variational* benchmarks,
not measured hardware or certified radiating scattering of arbitrary polarizations.
Also angular plane-wave harmonic truncation bounds and analytic identities.
"""
import argparse, json, math, time
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.special import jv
import mpmath as mp
ROOT=Path(__file__).resolve().parent
C0=299792458.0
FREQ=30e9
K0=2*np.pi*FREQ/C0
A=0.025
L=0.010
BETA=0.5
DELTA=0.03
KPERP=0.30*K0
KZ=np.sqrt(K0*K0-KPERP*KPERP)

# The exterior annular imaginary permittivity is a NUMERICAL sponge only.
def permittivity(r,z,beta=BETA,delta=DELTA,R=.07,Z=.05):
    sr=max(0.,(r-(R-.018))/.018)
    sz=max(0.,(abs(z)-(Z-.015))/.015)
    sponge = 1j*.75*(sr**3+sz**3)
    if r<A and abs(z)<L/2:
        return 1.-(beta*(r/A)**2)/(1.+1j*delta) +sponge
    return 1.+sponge

# Local Q1 shape and shape gradients on rectangular reference cell.
QPTS=(-1./np.sqrt(3),1./np.sqrt(3))
def q1(xi,eta,dr,dz):
    N=np.array([ (1-xi)*(1-eta), (1+xi)*(1-eta), (1-xi)*(1+eta), (1+xi)*(1+eta) ])*.25
    Nr=np.array([-(1-eta), (1-eta),-(1+eta),(1+eta)])*.5/dr
    Nz=np.array([-(1-xi),-(1+xi), (1-xi),(1+xi)])*.5/dz
    return N,Nr,Nz

def assemble_and_solve(h,kind,beta=BETA,delta=DELTA,R=.07,Z=.05):
    t0=time.time()
    nr=int(round(R/h));nz=int(round(2*Z/h));dr=R/nr;dz=2*Z/nz
    rr=np.linspace(0,R,nr+1);zz=np.linspace(-Z,Z,nz+1)
    def index(i,j):return j*(nr+1)+i
    NN=(nr+1)*(nz+1)
    isboundary=np.zeros(NN,dtype=bool)
    for j in range(nz+1):
        for i in range(nr+1):
            if i==nr or j==0 or j==nz:isboundary[index(i,j)]=True
    # Axis r=0 is a natural regular boundary for v=h/r or u=E_phi/r.
    interior=np.flatnonzero(~isboundary);bdry=np.flatnonzero(isboundary)
    rows=[];cols=[];d0=[];d1=[]
    qdata=[(xi,eta,*q1(xi,eta,dr,dz)) for xi in QPTS for eta in QPTS]
    for j in range(nz):
        z0=zz[j]
        for i in range(nr):
            r0=rr[i]
            inds=[index(i,j),index(i+1,j),index(i,j+1),index(i+1,j+1)]
            local0=np.zeros((4,4),complex);local1=np.zeros((4,4),complex)
            for xi,eta,N,Nr,Nz in qdata:
                r=r0+dr*(xi+1)/2
                z=z0+dz*(eta+1)/2
                eps0=permittivity(r,z,beta=0.,delta=delta,R=R,Z=Z)
                eps1=permittivity(r,z,beta=beta,delta=delta,R=R,Z=Z)
                wr=dr*dz/4
                if kind=='TE':
                    base=(np.outer(Nr,Nr)+np.outer(Nz,Nz))*r**3
                    mass=np.outer(N,N)*K0*K0*r**3
                    local0+=wr*(base-eps0*mass)
                    local1+=wr*(base-eps1*mass)
                elif kind=='TM':
                    U=2*N+r*Nr
                    grad=np.outer(U,U)*r+np.outer(Nz,Nz)*r**3
                    mass=np.outer(N,N)*K0*K0*r**3
                    local0+=wr*(grad/eps0-mass)
                    local1+=wr*(grad/eps1-mass)
                else: raise ValueError(kind)
            for a in range(4):
                for b in range(4):
                    rows.append(inds[a]);cols.append(inds[b]);d0.append(local0[a,b]);d1.append(local1[a,b])
    A0=sparse.coo_matrix((np.array(d0),(rows,cols)),shape=(NN,NN)).tocsr()
    A1=sparse.coo_matrix((np.array(d1),(rows,cols)),shape=(NN,NN)).tocsr()
    # boundary field: free-space cylindrical Bessel mode; interior background
    # is solved for same sponge + prescribed boundary for an exact discrete reference.
    xv=np.zeros(NN,complex)
    for idx in bdry:
        i=idx%(nr+1);j=idx//(nr+1)
        r=rr[i];z=zz[j]
        xv[idx]=(KPERP/2 if r==0 else jv(1,KPERP*r)/r)*np.exp(1j*KZ*z)
    out={};ref=None
    for tag,mat in [('background',A0),('plasma',A1)]:
        matii=mat[interior,:][:,interior]
        rhs=-mat[interior,:][:,bdry]@xv[bdry]
        xs=spsolve(matii,rhs)
        v=xv.copy();v[interior]=xs
        res=np.linalg.norm(mat[interior,:]@v)/max(np.linalg.norm(mat[interior,:][:,interior]@v[interior]),1e-200)
        out[tag]=v
        out[tag+'_relative_matrix_residual']=float(res)
    # r=10mm, z=25mm. Bilinear interpolation.
    def interp(v,r=.010,z=.025):
        ri=int(np.searchsorted(rr,r)-1);ri=max(0,min(nr-1,ri))
        zj=int(np.searchsorted(zz,z)-1);zj=max(0,min(nz-1,zj))
        a=(r-rr[ri])/dr;b=(z-zz[zj])/dz
        ids=[index(ri,zj),index(ri+1,zj),index(ri,zj+1),index(ri+1,zj+1)]
        return (1-a)*(1-b)*v[ids[0]]+a*(1-b)*v[ids[1]]+(1-a)*b*v[ids[2]]+a*b*v[ids[3]]
    ratio=interp(out['plasma'])/interp(out['background'])
    # Negative Im epsilon inverse due to loss is the correct passive TM property.
    shell=permittivity(.02,0.,beta=beta,delta=delta,R=R,Z=Z)
    assert shell.imag >= 0
    assert (1./shell).imag <=0
    result=dict(polarization=kind,mesh_target_m=h,dr=dr,dz=dz,n_unknowns=NN,
            relative_amplitude=float(abs(ratio)),relative_phase_rad=float(np.angle(ratio)),
            background_discrete_residual=out['background_relative_matrix_residual'],
            plasma_discrete_residual=out['plasma_relative_matrix_residual'],
            wall='finite-box Dirichlet with artificial lossy sponge (NOT exact open radiation)',
            geometry_m=dict(radius=A,length=L,box_r=R,box_half_z=Z),
            elapsed_s=time.time()-t0)
    return result

def angular_certificate():
    mp.mp.dps=90
    x=2*mp.pi*mp.mpf(str(FREQ))*mp.mpf(str(A))/mp.mpf('299792458')
    def b(n):return (x/2)**n/mp.factorial(n)*mp.exp(x*x/(4*(n+1)))
    R={}
    for M in [30,40,45,50,55,60]:
        scalar=2*sum((b(n) for n in range(M+1,M+250)),mp.mpf('0'))
        vector=4*sum((b(n-1)+b(n+1) for n in range(M+1,M+250)),mp.mpf('0'))
        # Closed, nontruncated analytic majorants: b_(n+1)/b_n <= x/[2(n+1)].
        sc_rig=2*b(M+1)/(1-x/(2*(M+2)))
        ve_rig=4*(b(M)/(1-x/(2*(M+1))) + b(M+2)/(1-x/(2*(M+3))))
        assert sc_rig >=scalar and ve_rig >=vector
        R[str(M)]=dict(scalar_uniform_bound=mp.nstr(sc_rig,17),vector_uniform_bound=mp.nstr(ve_rig,17), direct_sum_check=mp.nstr(vector,17))
    # Bessel series ratio bound ensures beyond n=250 terms can be rigorously bounded.
    return dict(k0a=mp.nstr(x,35),M_bounds=R,
        basis='unit-amplitude transverse Cartesian plane wave; absolute Cartesian-field components',
        bound='4*sum_{m=M+1}^infty (b_{m-1}(xmax)+b_{m+1}(xmax)), b_n=(x/2)^n exp[x^2/(4(n+1))]/n!')

def vacuum_identity_certificate():
    mp.mp.dps=70
    k0=2*mp.pi*mp.mpf('30000000000')/mp.mpf('299792458');kt=mp.mpf('0.30')*k0;kz=mp.sqrt(k0*k0-kt*kt)
    points=[mp.mpf('.003'),mp.mpf('.010'),mp.mpf('.021')]
    rel=[]
    for r in points:
        j1=mp.besselj(1,kt*r)
        # J1''(x)+(1/x)J1'(x)-J1/x^2 = -J1(x)
        deriv1=(mp.besselj(0,kt*r)-mp.besselj(2,kt*r))/2
        deriv2=(mp.besselj(-1,kt*r)-2*j1+mp.besselj(3,kt*r))/4
        lhs=kt*kt*deriv2+kt*deriv1/r-j1/r**2 + (k0*k0-kz*kz)*j1
        rel.append(mp.nstr(abs(lhs),20))
    return {'r_points_m':[.003,.010,.021],'vacuum_TE_and_TM_radial_ODE_absolute_residual':rel,
            'units':'input J1 amplitude normalized; numerical mp eval'}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--meshes',default='0.002,0.00125,0.001')
    args=ap.parse_args()
    results=dict(metadata=dict(date_KST='2026-11-01',claim='finite-box TM and TE m=0 benchmarks; no 3D full-vector device solution'),angular=angular_certificate(),vacuum=vacuum_identity_certificate(),runs=[])
    for h in [float(e) for e in args.meshes.split(',')]:
        for kind in ['TE','TM']:
            print('run',h,kind,flush=True)
            r=assemble_and_solve(h,kind)
            results['runs'].append(r)
            print('  phase',r['relative_phase_rad'],'amp',r['relative_amplitude'],'residual',r['plasma_discrete_residual'],'elapsed',r['elapsed_s'],flush=True)
    p=ROOT/'R36_NUMERICAL_CERTIFICATE.json'
    p.write_text(json.dumps(results,indent=2,ensure_ascii=False))
    print('saved',p,flush=True)

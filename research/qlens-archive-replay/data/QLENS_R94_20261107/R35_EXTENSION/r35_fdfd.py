#!/usr/bin/env python3
"""R35 axisymmetric full-vector TE-phi Maxwell finite-cylinder scattering benchmark.
Finite-volume in (r,z) for E_phi=r*u using transformed 5D-radial equation.
Exterior outgoing radiation approximated with explicit complex-stretch absorbing layer.
Not a fabricated lens, nor certification of other polarization channels.
"""
import sys,json,time,math
import numpy as np
from scipy import sparse,special
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse.linalg import spsolve
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
C0=299792458.

def run(dr=0.00050,dz=0.00050,outer_r=0.080,outer_z=0.060,pml=0.020,beta=0.5, nu_ratio=0.03, emit=False):
    t0=time.perf_counter()
    hz=30e9; k0=2*math.pi*hz/C0; a=.025; length=.010
    nr=int(round(outer_r/dr)); nz=int(round(2*outer_z/dz))
    dr=outer_r/nr; dz=2*outer_z/nz
    r=(np.arange(nr)+.5)*dr; z=(np.arange(nz)+.5)*dz-outer_z
    rf=np.arange(nr+1)*dr; zf=np.arange(nz+1)*dz-outer_z
    inner_r=outer_r-pml; inner_z=outer_z-pml
    # s=1+i sigma(x), with integrated profile exactly for quadratic ramp
    def stretch_r(x):
        w=np.maximum(x-inner_r,0)/pml
        return 1+1j*2.5*w*w
    def comp_r(x):
        d=np.maximum(x-inner_r,0)
        return x+1j*2.5*d**3/(3*pml**2)
    def stretch_z(x):
        w=np.maximum(np.abs(x)-inner_z,0)/pml
        return 1+1j*2.5*w*w
    sr=stretch_r(r); srf=stretch_r(rf)
    rtilde=comp_r(r); rtface=comp_r(rf)
    sz=stretch_z(z); szf=stretch_z(zf)
    wr=(rtface[1:]**4-rtface[:-1]**4)/4; fr=rtface**3/srf
    # diagonal/source potential
    # FV physical-source cell-averaged contrast, exact r^2 radial average and z overlap.
    rad_left=np.maximum(r-dr/2,0);rad_right=r+dr/2
    part_upper=np.minimum(rad_right,a)
    part_len=np.maximum(part_upper-rad_left,0)
    radial_avg=np.zeros_like(r)
    mask_rad=part_len>0
    # Exact average of r^2 over the radial interval (weighted by r^3 for transformed u PDE)
    radial_avg[mask_rad]=beta/a**2 * (2/3)*(part_upper[mask_rad]**6-rad_left[mask_rad]**6)/(part_upper[mask_rad]**4-rad_left[mask_rad]**4)
    zlo=z-dz/2;zhi=z+dz/2
    zfrac=np.maximum(0,np.minimum(zhi,length/2)-np.maximum(zlo,-length/2))/dz
    nfrac=radial_avg[:,None]*zfrac[None,:]
    chi= -nfrac/(1+1j*nu_ratio)
    kt=.30*k0; kz=math.sqrt(k0*k0-kt*kt)
    # An exact vacuum solution of the *physical discrete* FV operator.
    # This avoids driving the total field with a background truncation defect.
    w=np.zeros(nr,dtype=float);w[0]=1/a
    pf=np.arange(nr+1,dtype=float)*dr
    pw=(pf[1:]**4-pf[:-1]**4)/4
    for ii in range(nr-1):
        aplus=pf[ii+1]**3/(pw[ii]*dr)
        aminus=(pf[ii]**3/(pw[ii]*dr)) if ii>0 else 0.
        prev=w[ii-1] if ii>0 else 0.
        w[ii+1]=w[ii] + (-kt**2*w[ii]-aminus*(prev-w[ii]))/aplus
    qdisc=(2/dz)*math.asin(.5*dz*kz)
    ux=w[:,None]*np.exp(1j*qdisc*z[None,:])
    x=np.arange(nr*nz).reshape(nr,nz)
    rows=[];cols=[];vals=[]
    rhs=(-k0**2*chi*ux).astype(complex)
    # boundary Dirichlet scattered field 0 in absorbing-layer outer edge.
    for i in range(nr):
        for j in range(nz):
            idx=int(x[i,j]); diag=k0*k0*(1+chi[i,j])
            # radial FV radial coeff fr/(sr * wr * dr^2)
            if i+1 < nr:
                cc=fr[i+1]/(wr[i]*dr)
                rows.append(idx);cols.append(int(x[i+1,j]));vals.append(cc)
                diag-=cc
            else:
                # assume outer neighbor u=0, locate face r=R
                cc=fr[i+1]/(wr[i]*dr)
                diag-=cc
            if i-1 >=0:
                cc=fr[i]/(wr[i]*dr)
                rows.append(idx);cols.append(int(x[i-1,j]));vals.append(cc)
                diag-=cc
            # zero radial flux at axis, r=0 for u.
            if j+1 < nz:
                cc=1/(sz[j]*szf[j+1]*dz*dz)
                rows.append(idx);cols.append(int(x[i,j+1]));vals.append(cc)
                diag-=cc
            else:
                diag-=1/(sz[j]*szf[j+1]*dz*dz)
            if j-1 >=0:
                cc=1/(sz[j]*szf[j]*dz*dz)
                rows.append(idx);cols.append(int(x[i,j-1]));vals.append(cc)
                diag-=cc
            else:
                diag-=1/(sz[j]*szf[j]*dz*dz)
            rows.append(idx);cols.append(idx);vals.append(diag)
    A=sparse.coo_matrix((np.asarray(vals,dtype=complex),(rows,cols)),shape=(nr*nz,nr*nz)).tocsr()
    sol=spsolve(A,rhs.ravel()).reshape(nr,nz)
    u=ux+sol
    residual=np.linalg.norm(A.dot(sol.ravel())-rhs.ravel())/max(np.linalg.norm(rhs.ravel()),1e-30)
    # Physical TE field: E_phi =r*u
    ephi=r[:,None]*u; einc=r[:,None]*ux
    # Transverse intensity over near and far measurement planes, physically r weight.
    j0=int(np.argmin(np.abs(z-(+0.025))))
    j1=int(np.argmin(np.abs(z-(+0.035))))
    mask=(r>=.002)&(r<=.020)
    i0=np.argmin(np.abs(r-.010))
    read=RegularGridInterpolator((r,z),ephi,bounds_error=True)
    readinc=RegularGridInterpolator((r,z),einc,bounds_error=True)
    ev=complex(read((.010,.025)));iv=complex(readinc((.010,.025)))
    amp_ratio=float(abs(ev/iv))
    einc_z=RegularGridInterpolator((z,),einc.T,bounds_error=True)(np.array([[.025]]))[0]
    eout_z=RegularGridInterpolator((z,),ephi.T,bounds_error=True)(np.array([[.025]]))[0]
    inc_power=np.trapezoid(abs(einc_z[mask])**2*r[mask],r[mask]);
    out_power=np.trapezoid(abs(eout_z[mask])**2*r[mask],r[mask])
    # physical power absorption, cannot calibrate absolute without amplitude of fields
    eps0=8.8541878128e-12; omega=2*np.pi*hz
    core=(r[:,None]<a)&(np.abs(z[None,:])<length/2)
    abs_power=float(np.sum((omega*eps0/2)*np.imag(chi)*abs(ephi)**2*2*np.pi*r[:,None]*dr*dz*core))
    # RF S_z from central finite difference derivative inside no PML, physical outward flux
    dEz=np.gradient(ephi,dz,axis=1,edge_order=2)
    mu0=4*np.pi*1e-7
    Hzr= -(dEz)/(1j*omega*mu0)
    Sz=-.5*np.real(ephi*np.conj(Hzr))
    integral_up=float(np.sum(Sz[(r<.06),j1]*2*np.pi*r[r<.06]*dr))
    # Independent integral Poynting ledger on a vacuum surface outside the cylinder.
    dR_rE=np.gradient(r[:,None]*ephi,dr,axis=0,edge_order=2)
    Hz= (dR_rE/r[:,None])/(1j*omega*mu0)
    Sr=+.5*np.real(ephi*np.conj(Hz))
    ir=int(np.argmin(abs(r-0.044)))
    itop=int(np.argmin(abs(z-.028)))
    ibot=int(np.argmin(abs(z+.028)))
    top_flux=float(np.trapezoid(Sz[:ir+1,itop]*2*np.pi*r[:ir+1],r[:ir+1]))
    bot_flux=-float(np.trapezoid(Sz[:ir+1,ibot]*2*np.pi*r[:ir+1],r[:ir+1]))
    side_flux=float(np.trapezoid(Sr[ir,ibot:itop+1]*2*np.pi*r[ir],z[ibot:itop+1]))
    pout=top_flux+bot_flux+side_flux
    ledger=dict(top_W=top_flux,bottom_W=bot_flux,side_W=side_flux,net_out_W=pout,absorbed_W=abs_power,relative_flux_deficit=float(abs(pout+abs_power)/max(abs(abs_power),1e-25)))
    # Exact finite-volume energy flux across the enclosing *cell faces*.
    # First principles: Im(u* L u)=0 inside the physical vacuum box + Drude lens.
    # This avoids the O(h^2) difference introduced by estimating face derivatives.
    iu=ir; jl=ibot; jr=itop
    u_top=u[:iu+1,jr]; u_up=u[:iu+1,jr+1]
    u_bot=u[:iu+1,jl]; u_dn=u[:iu+1,jl-1]
    u_side=u[iu,jl:jr+1]; u_outer=u[iu+1,jl:jr+1]
    vec_top=float(np.imag(np.sum(np.conj(u_top)*u_up*(rf[1:iu+2]**4-rf[:iu+1]**4)/(4*dz))))
    vec_bot=float(np.imag(np.sum(np.conj(u_bot)*u_dn*(rf[1:iu+2]**4-rf[:iu+1]**4)/(4*dz))))
    vec_side=float(np.imag(np.sum(np.conj(u_side)*u_outer*rf[iu+1]**3*dz/dr)))
    fac=np.pi/(omega*mu0)
    qdisc=float(fac*k0*k0*np.sum(np.imag(chi[:iu+1,jl:jr+1])*abs(u[:iu+1,jl:jr+1])**2*((rf[1:iu+2]**4-rf[:iu+1]**4)/4)[:,None]*dz))
    poutdisc=fac*(vec_top+vec_bot+vec_side)
    ledger['discrete_cellface_flux_W']=float(poutdisc)
    ledger['discrete_cell_absorption_W']=float(qdisc)
    ledger['discrete_absolute_balance_error_W']=float(abs(poutdisc+qdisc))
    ledger['discrete_ledger_relative_error']=float(abs(poutdisc+qdisc)/qdisc) if qdisc>1e-15 else None
    ledger['interior_discrete_total_PDE_residual']=float(np.linalg.norm((A.dot(u.ravel())).reshape(nr,nz)[:iu+1,jl:jr+1])/max(np.linalg.norm(u[:iu+1,jl:jr+1])*k0*k0,1e-30))
    result=dict(nr=nr,nz=nz,dr=dr,dz=dz,beta=beta,collision_ratio=nu_ratio,normal_eq_relative_residual=float(residual),sampling_r_mm=float(r[i0]*1e3),sampling_z_mm=float(z[j0]*1e3),sample_amp_ratio=float(amp_ratio),sample_phase_shift_rad=float(np.angle(ev/iv)),annular_intensity_ratio=float(out_power/inc_power),absorption_W_at_specified_Escale=abs_power,upstream_flux_W_at_specified_Escale=integral_up,time_seconds=time.perf_counter()-t0,geometry=dict(radius_m=a,length_m=length,outer_r_m=outer_r,outer_halfz_m=outer_z,pml_m=pml,frequency_Hz=hz,incident_kt_k0=0.30))
    result["physical_poynting_ledger"]=ledger
    result["linear_system_relative_residual"]=result["normal_eq_relative_residual"]
    if emit:
        fig, ax=plt.subplots(figsize=(8.8,4.3))
        maskr=r<=.05; maskz=np.abs(z)<=.044
        array=np.abs(ephi[np.ix_(maskr,maskz)])**2
        im=ax.imshow(array,aspect='auto',origin='lower',extent=(z[maskz][0]*1e3,z[maskz][-1]*1e3,r[maskr][0]*1e3,r[maskr][-1]*1e3),interpolation='bilinear')
        ax.add_patch(plt.Rectangle((-length/2*1e3,0),length*1e3,a*1e3,fill=False,edgecolor='white',lw=1.5,linestyle='--'))
        ax.set_xlabel('Axial coordinate z (mm)');ax.set_ylabel('Cylindrical radius r (mm)')
        ax.set_title('Finite graded cylinder — computed TE azimuthal Maxwell intensity (RF 30 GHz)')
        fig.colorbar(im,ax=ax,label=r'|E$_\phi$|$^2$ (synthetic V$^2$/m$^2$)');fig.tight_layout()
        fig.savefig(ROOT/'figures/R35_FDFD_TE_FIELD.png',dpi=180);plt.close(fig)
        fig,ax=plt.subplots(figsize=(7.4,4.0));ax.plot(r[maskr]*1e3,abs(einc[maskr,j0])**2,label='Incident field')
        ax.plot(r[maskr]*1e3,abs(ephi[maskr,j0])**2,label='Computed field with finite plasma cylinder')
        ax.set(xlabel='Radius r (mm)',ylabel='Azimuthal intensity, arbitrary calibrated amplitude',title=f'Output plane z={z[j0]*1e3:.1f} mm (TE, frequency 30 GHz)')
        ax.legend();ax.grid(alpha=.25);fig.tight_layout()
        fig.savefig(ROOT/'figures/R35_FDFD_TE_CROSS_SECTION.png',dpi=180);plt.close(fig)
    return result
if __name__=='__main__':
    dr=float(sys.argv[1]) if len(sys.argv)>1 else .0006
    dz=float(sys.argv[2]) if len(sys.argv)>2 else .0006
    ans=run(dr=dr,dz=dz,emit=True)
    print(json.dumps(ans,indent=2))
    (ROOT/'data/R35_FDFD_SINGLE.json').write_text(json.dumps(ans,indent=2))

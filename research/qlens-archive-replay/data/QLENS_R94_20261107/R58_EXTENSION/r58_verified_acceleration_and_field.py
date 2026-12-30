#!/usr/bin/env python3
"""R58: exact-rational Chebyshev continuum index + executed Q20 outgoing-voxel numerical field.

The exact continuum Chebyshev polynomial is DEFINED, not numerically evaluated.
The executed field is the 1264-cell Q20 outgoing Maxwell collocation model,
and is NOT a rigorous 3D continuum enclosure.
"""
from __future__ import annotations
import json, hashlib, sys, time, csv
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import LinearOperator,gmres
from scipy.constants import c, mu_0
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
INPUT=(ROOT.parent/'R52_EXTENSION') if (ROOT.parent/'R52_EXTENSION'/'r52_outgoing_collocation.py').exists() else Path('/mnt/data/qlens_r56_work/R52_EXTENSION')
sys.path.insert(0,str(INPUT))
import r52_outgoing_collocation as r52

def cheb_exact():
    M=3600
    x,y=M-1,M+1
    n=21971
    assert 200000*pow(x,n)<pow(y,n)
    assert 200000*pow(x,n-1)>=pow(y,n-1)
    q=Fraction(x,y)
    n_far=22083
    kupper=Fraction('629.01'); a=Fraction('0.025'); L=Fraction('0.010'); beta=Fraction('0.5'); delta=Fraction('0.03')
    far_coefficient_upper=kupper*kupper*a*a*L*beta/(8*delta)
    assert 2*far_coefficient_upper*pow(x,n_far)*10_000_000 < Fraction(485,1)*pow(y,n_far)
    return {
        'algorithm':'exact-operator Chebyshev polynomial on H=B B*, B=-i A of R57',
        'spectrum_H_lower':1,'spectrum_H_upper':M*M,
        'iteration_count_for_2q^n_lt_1e-5':n,
        'exact_integer_certificate':'200000*(3599**21971) < (3601**21971) and 200000*(3599**21970) >= (3601**21970)',
        'certified_eta_upper_V_per_m':2*float(q)**n,
        'additional_exact_operator_degree_for_far_field_lt_4p85e-5_V':n_far,
        'far_field_error_bound_V_at_22083':2*float(q)**n_far*float(far_coefficient_upper),
        'previous_R57_Richardson_iteration_count':300_000_000,
        'ratio_previous_to_new_iteration_count':300_000_000/n,
        'continuum_operator_numerically_evaluated':False,
        'applies_to':'R57 exact 30 GHz passive-cylinder continuum scattering with exact B,B* applications'
    }

def direct_solve():
    z=np.load(INPUT/'R52_OPEN_COLLOCATION_Q20.npz')
    assert z['polarization'].shape==(1264,3)
    t=time.monotonic()
    kernel=r52.create_kernel(20)
    conv,mv=r52.make_operator(kernel)
    rhs=(r52.chi_mask[:,None]*r52.Ein_mask).ravel()
    A=LinearOperator((rhs.size,rhs.size),matvec=mv,dtype=complex)
    iters=[]
    output, info=gmres(A,rhs,rtol=1e-13,atol=0,restart=80,maxiter=10,
                      callback=lambda v:iters.append(float(v)),callback_type='pr_norm')
    original=z['polarization'].ravel()
    rel=np.linalg.norm(mv(output)-rhs)/np.linalg.norm(rhs)
    rel_original=np.linalg.norm(mv(original)-rhs)/np.linalg.norm(rhs)
    p=output.reshape(-1,3)
    chk=np.linalg.norm(output-original)/np.linalg.norm(original)
    np.savez_compressed(ROOT/'R58_EXECUTED_OUTGOING_Q20_FIELD.npz',
                        polarization=p,points=r52.points,chi=r52.chi_mask,
                        incident=r52.Ein_mask, voxel_size_m=np.array(.0025),
                        angular_frequency_rad_s=np.array(2*np.pi*30e9))
    out={'source':'R52 sampled 1264-cell cylindrical plasma, Q20 exact-cube-integral quadrature collocation',
         'number_complex_field_unknowns':int(output.size),
         'GMRES_exit_code':int(info),'GMRES_iterations':int(len(iters)),
         'GMRES_target_relative_tolerance':1e-13,
         'fresh_discrete_algebraic_relative_residual':float(rel),
         'original_R52_discrete_algebraic_relative_residual':float(rel_original),
         'relative_change_R58_to_R52':float(chk),
         'physical_radiation_boundary':'outgoing dyadic Green function used in the discretization',
         'numerical_calculation_seconds':time.monotonic()-t,
         'continuum_residual_certified':False,
         'shape_array':list(p.shape)}
    return out,p

def farfield_directions(s,p,pts,h=.0025):
    """Open-space outgoing electric far field of piecewise constant voxel polarizations."""
    k=2*np.pi*30e9/c
    factor=k*k*h**3/(4*np.pi)
    Eout=np.empty((len(s),3),np.complex128)
    for i in range(0,len(s),160):
        sel=s[i:i+160]
        coeff=np.exp(-1j*k*(sel@pts.T))@p
        coeff-=sel*np.sum(sel*coeff,axis=1)[:,None]
        cubefactor=np.prod(np.sinc(k*h*sel/(2*np.pi)),axis=1)
        Eout[i:i+160]=factor*cubefactor[:,None]*coeff
    return Eout

def farfield_data(p):
    k=2*np.pi*30e9/c
    Z=mu_0*c
    pts=r52.points
    # Independent Gaussian polar quadrature orders. Samples are numerical, not rigorous interval bounds.
    quadratures=[]
    for nmu,nphi in [(24,48),(40,80),(64,128),(96,192)]:
        mu,w=leggauss(nmu);phi=2*np.pi*np.arange(nphi)/nphi
        MU,PHI=np.meshgrid(mu,phi,indexing='ij')
        S=np.stack([np.sqrt(1-MU*MU)*np.cos(PHI),np.sqrt(1-MU*MU)*np.sin(PHI),MU],axis=-1).reshape(-1,3)
        E=farfield_directions(S,p,pts)
        power_density=np.sum(np.abs(E)**2,axis=1)/(2*Z)
        power=float(np.sum(power_density.reshape(nmu,nphi)*w[:,None])*2*np.pi/nphi)
        quadratures.append({'gauss_mu_nodes':nmu,'azimuthal_nodes':nphi,'total_radiated_power_W':power,
                            'max_differential_power_W_per_sr':float(np.max(power_density))})
        if (nmu,nphi)==(64,128):
            transversality_max=float(np.max(np.abs(np.sum(E*S,axis=1))))
            assert transversality_max<1e-13
            np.savez_compressed(ROOT/'R58_ANGULAR_OUTGOING_FIELD.npz',
                directions=S,far_field_electric_complex_V=E,
                differential_radiated_power_W_per_sr=power_density,
                mu_nodes=mu,azimuthal_angles_rad=phi,
                quadrature_weights_mu=w)
            fig,ax=plt.subplots(figsize=(10.0,4.7))
            show=power_density.reshape(nmu,nphi)
            im=ax.imshow(show,extent=[0,360,np.degrees(np.arccos(mu[-1])),np.degrees(np.arccos(mu[0]))],
                         origin='upper',aspect='auto')
            ax.set_xlabel('Azimuth angle (deg)')
            ax.set_ylabel('Polar angle from +z (deg)')
            ax.set_title('R58 numerical far-field energy map - 30 GHz, outgoing Q20 model\nSIMULATION ONLY - not an observed Glauber-energy image')
            cbar=fig.colorbar(im,ax=ax)
            cbar.set_label('dP/dOmega (W/sr)')
            fig.tight_layout()
            fig.savefig(ROOT/'R58_OUTGOING_ENERGY_MAP.png',dpi=150)
            plt.close(fig)
    # Reference angular directions, compute once directly; same physical source
    angles=[('optical_axis', [0,0,1]),('incoming_direction',[.3,0,np.sqrt(.91)]),
            ('25_degree_xz',[np.sin(np.deg2rad(25)),0,np.cos(np.deg2rad(25))]),
            ('45_degree_xz',[np.sqrt(.5),0,np.sqrt(.5)]),
            ('60_degree_xz',[np.sqrt(3)/2,0,.5])]
    s=np.array([x[1] for x in angles]);e=farfield_directions(s,p,pts)
    named=[]
    for (name,_),v in zip(angles,e):
        named.append({'name':name,'electric_farfield_vector_complex_V':[[float(x.real),float(x.imag)] for x in v],
                      'dP_dOmega_W_per_sr':float(np.vdot(v,v).real/(2*Z))})
    return {'num_angular_quadrature_checks':len(quadratures),
            'angular_quadrature_table':quadratures,
            'highest_two_quadrature_absolute_difference_W':abs(quadratures[-1]['total_radiated_power_W']-quadratures[-2]['total_radiated_power_W']),
            'named_direction_samples':named,
            'angular_field_source':'fresh R58 full-vector Q20 outgoing 1264-voxel Maxwell collocation solution',
            'farfield_E_dot_direction_max_abs_V':transversality_max,
            'not_a_continuum_error_certificate':True,
            'not_an_experimental_measurement':True}

def main():
    tic=time.monotonic()
    cert=cheb_exact()
    discrete,P=direct_solve()
    field=farfield_data(P)
    report={'R58_exact_continuum_chebyshev_index_certificate':cert,
            'R58_executed_discrete_maxwell_field':discrete,
            'R58_executed_angular_farfield':field,
            'wall_clock_s':time.monotonic()-tic,
            'final_status':'EXACT-OPERATOR CHEBYSHEV CONVERGENCE CLOSED; DISCRETE FIELD EXECUTED; CONTINUUM FIELD NUMERIC ENCLOSURE NOT CLOSED'}
    (ROOT/'R58_VERIFICATION_CERTIFICATE.json').write_text(json.dumps(report,indent=2)+'\n')
    with open(ROOT/'R58_FARFIELD_SAMPLES.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['direction','Ex_re_V','Ex_im_V','Ey_re_V','Ey_im_V','Ez_re_V','Ez_im_V','dP_dOmega_W_per_sr'])
        for d in field['named_direction_samples']:
            v=d['electric_farfield_vector_complex_V']
            w.writerow([d['name'],*sum(v,[]),d['dP_dOmega_W_per_sr']])
    print(json.dumps({'chebyshev':cert,'discrete':discrete,
                      'power_quad':field['angular_quadrature_table'],
                      'key_samples':field['named_direction_samples'],
                      'time_seconds':report['wall_clock_s']},indent=2))

if __name__=='__main__':main()

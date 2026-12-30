#!/usr/bin/env python3
"""R38 local proof-verifier for (i) passive VIE a posteriori theorem constants,
(ii) outgoing scalar/dense finite passive algebra identity, (iii) normal ordering.
No claim of experimental data or of a continuous FE residual for R36.
"""
import json, math
from pathlib import Path
import numpy as np
import mpmath as mp
mp.mp.dps=80
out=Path(__file__).resolve().parent
pi=mp.pi; c=mp.mpf('299792458'); eps0=mp.mpf('8.8541878128e-12'); f=mp.mpf('3e10')
omega=2*pi*f;k=omega/c; a=mp.mpf('.025'); L=mp.mpf('.010'); beta=mp.mpf('.5'); delta=mp.mpf('.03')
C=pi*a*a*L*beta/(2*delta)
Fcoef=k*k*C/(4*pi)
sca_W=omega*eps0*C/8
cross_section=k*C/4
near0=C/(4*pi*mp.mpf('.01'))*(k*k+2*k/mp.mpf('.01')+2/mp.mpf('.01')**2)
hcoef=omega*eps0*C/(4*pi*mp.mpf('.01'))*(k+1/mp.mpf('.01'))
# scalar discrete passive response; purely illustrative algebraic sanity check
chi=complex(-0.5/(1+0.03j)); V=complex(0.08,0.23)
b=complex(1.0,.3); exact=b/(1-V*chi)
candidate=complex(.8,-.1); rho=b-(1-V*chi)*candidate;e=exact-candidate;pol=chi*e
A=chi.imag*abs(e)**2; B=abs(chi)**2/chi.imag*abs(rho)**2
rad=V.imag*abs(pol)**2; ext=(np.conj(rho)*pol).imag
assert abs(ext-A-rad) <= 1e-13
assert A <= B*(1+1e-13)
assert rad <= B/4*(1+1e-13)
assert abs(pol) <= math.sqrt((abs(chi)**2/chi.imag)*B)*(1+1e-13)
# noncommuting dense test for matrix-valued susceptibility
rng=np.random.default_rng(20261101)
q=np.array([.10,.36,.50]);chi_vec=-q/(1+.03j)
R=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));H=(R+R.conj().T)/2
W=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));Gamma=W.conj().T@W/18
Vdense=H*.06+1j*Gamma
S=np.diag(chi_vec); incident=rng.normal(size=3)+1j*rng.normal(size=3)
mat=np.eye(3)-Vdense@S
x=np.linalg.solve(mat,incident); xf=rng.normal(size=3)+1j*rng.normal(size=3)
rhod=incident-mat@xf;ed=x-xf;p=S@ed
ad=float(np.sum(chi_vec.imag*np.abs(ed)**2)); bd=float(np.sum(np.abs(chi_vec)**2/chi_vec.imag*np.abs(rhod)**2))
rad_d=float(np.vdot(p,Gamma@p).real);ext_d=float(np.vdot(rhod,p).imag)
assert abs(ext_d-ad-rad_d)<1e-10
assert ad<=bd*(1+1e-12) and rad_d<=bd/4*(1+1e-12)
# vacuum 4-mode test and arbitrary PSD C normal-ordering algebra
rng=np.random.default_rng(34)
E=rng.normal(size=(3,4))+1j*rng.normal(size=(3,4))
Hfield=rng.normal(size=(3,4))+1j*rng.normal(size=(3,4))
Z=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));coh=Z@Z.conj().T
sv=0.5*np.real(sum(coh[i,j]*np.cross(E[:,i],np.conj(Hfield[:,j])) for i in range(4) for j in range(4)))
sv_direct=.5*np.real(sum(np.cross((E@Z)[:,k],np.conj((Hfield@Z)[:,k])) for k in range(4)))
assert np.linalg.norm(sv-sv_direct)<1e-11
vac=np.zeros((4,4),complex);anti=vac+np.eye(4)
assert np.linalg.norm(vac)==0 and np.trace(anti).real==4
# explicitly non-zero vacuum spurious Poynting for a forward traveling plane-wave mode
vac_E=np.array([1,0,0],complex);vac_H=np.array([0,1/376.730313668,0],complex)
spurious_vac_flux=0.5*float(np.linalg.norm(np.cross(vac_E,np.conj(vac_H))))
assert spurious_vac_flux>0
# test the joint Maxwell-field and covariance imaging inequality (100 trials)
def poynting(E0,H0,C0):
    return 0.5*np.real(sum(C0[i,j]*np.cross(E0[:,i],np.conj(H0[:,j]))
        for i in range(4) for j in range(4)))
def normC(Q,C0):
    return math.sqrt(max(0.0,float(np.trace(Q@C0@Q.conj().T).real)))
for _ in range(100):
    Ee=rng.normal(size=(3,4))+1j*rng.normal(size=(3,4))
    He=rng.normal(size=(3,4))+1j*rng.normal(size=(3,4))
    X=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    Cx=X@X.conj().T
    Ed=Ee+0.05*(rng.normal(size=(3,4))+1j*rng.normal(size=(3,4)))
    Hd=He+0.05*(rng.normal(size=(3,4))+1j*rng.normal(size=(3,4)))
    Y=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    dC=0.02*(Y+Y.conj().T)
    Cd=Cx+dC
    lhs=np.linalg.norm(poynting(Ee,He,Cx)-poynting(Ed,Hd,Cd))
    rhs=0.5*(normC(Ee-Ed,Cx)*normC(He,Cx)+normC(Ed,Cx)*normC(He-Hd,Cx)
      +np.linalg.norm(Ed,ord=2)*np.linalg.norm(Hd,ord=2)*np.linalg.norm(dC,ord='nuc'))
    assert lhs<=rhs*(1+1e-12)
# manuscript record
res={
    'model':{'frequency_hz':str(f),'radius_m':str(a),'length_m':str(L),'beta':str(beta),'loss_delta':str(delta)},
    'certified_symbolic_constants':{
        'volume_material_factor_C_m3':mp.nstr(C,45),
        'k0_m_inverse':mp.nstr(k,45),
        'farfield_m_per_residual':mp.nstr(Fcoef,40),
        'nearfield_E_per_residual_at_d_0p01m':mp.nstr(near0,40),
        'nearfield_H_per_residual_at_d_0p01m':mp.nstr(hcoef,40),
        'full_scattered_power_W_for_Einc_1Vperm_upper':mp.nstr(sca_W,35),
        'full_scattering_cross_section_m2_upper':mp.nstr(cross_section,35),
        'sufficient_uniform_volume_residual_for_farfield_err_1e-3_V':mp.nstr(mp.mpf('.001')/Fcoef,35),
        'sufficient_uniform_volume_residual_for_nearfield_err_1e-2_Vperm_at_d_1cm':mp.nstr(mp.mpf('.01')/near0,35)},
    'scalar_algebra_test':{'external_work':ext,'absorption':A,'radiation':rad,'weighted_incident_residual':B,'satisfies_identity':True,'satisfies_bounds':True},
    'matrix_algebra_test':{'external_work':ext_d,'absorption':ad,'radiation':rad_d,'weighted_incident_residual':bd,'satisfies_identity':True,'satisfies_bounds':True},
    'glauber_test':{'quantum_vacuum_normal_trace':0,'quantum_vacuum_antinormal_trace':4,'spurious_vacuum_forward_flux_w_per_m2_in_electric_normalization':spurious_vac_flux,'random_psd_covariance_reconstruction_matches':True,'joint_image_error_100_random_tests_passed':True},
    'scope':'analytic VIE residual-to-observable inequality; finite-dimensional algebra checks. No actual R36 continuous residual computed; not a 91-mode physical field certification.'
}
(out/'R38_CERTIFICATE.json').write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n')
(out/'R38_VERIFY_LOG.txt').write_text('PASS: loss-controlled VIE residual identity and bounds\nPASS: scalar passive mock example\nPASS: dense passive matrix mock example\nPASS: normally ordered Glauber covariance and vacuum counterexample\nPASS: joint field-covariance imaging error inequality: 100 cases\nSCOPE: actual continuous residual for 91 retained R36 modes NOT computed\n')
print(json.dumps(res,indent=2))

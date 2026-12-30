#!/usr/bin/env python3
"""R102 3D E,H,D,B,P,S phasor reconstruction from the newly executed 26-mode
cubic-spline field. H comes from the analytic cylindrical curl E/(i omega mu0),
not a separately solved magnetic field. D, B and SI polarization are Maxwell
constitutive identities. Maxwell residual remains nonzero and uncertified above.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import hashlib,json,sys,time
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=Path(os.environ.get('QLENS_R102_ROOT',HERE.parent.parent))/'QLENS_R94_20261107'
DATA_DIR=Path(os.environ.get('QLENS_R102_RESULTS',HERE.parent/'results'))
sys.path.insert(0,str(ROOT/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,chi,K,A,L
SRC=DATA_DIR/'R102_NINE_SOURCE_REDUCED_BASIS_26MODE_20x16_NONORIGINAL.npz'
OUT=DATA_DIR/'R102_R98_STYLE_3D_E_H_D_B_P_S_NONORIGINAL.npz'
AUDIT=DATA_DIR/'R102_3D_PHYSICAL_FIELD_AUDIT.json'
MU0=1.25663706212e-6 # CODATA approximation; numerical physical interface
C0=299792458.0
EPS0=1/(MU0*C0*C0)
OMEGA=2*np.pi*30_000_000_000

def main():
    tic=time.monotonic()
    p=Problem(20,16);data=np.load(SRC,allow_pickle=False)
    assert np.array_equal(p.rn,data['radius_nodes_m'])
    assert np.array_equal(p.zn,data['z_nodes_m'])
    cardinal=np.load(ROOT/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz',allow_pickle=False)
    assert np.array_equal(cardinal['rcard_c'],p.rcard.c)
    assert np.array_equal(cardinal['zcard_c'],p.zcard.c)
    n=20*16;ms=data['m_orders'];phi=(np.arange(64)+0.5)*2*np.pi/64
    P=np.exp(1j*ms[:,None]*phi[None,:])
    Br=p.basis(p.r,p.z,dr=1);Bz=p.basis(p.r,p.z,dz=1)
    vals=np.stack([data[key] for key in ('E_r','E_phi','E_z')],axis=1)
    dr=np.einsum('uv,mcv->mcu',Br,vals.reshape(26,3,n),optimize=True).reshape(26,3,20,16)
    dz=np.einsum('uv,mcv->mcu',Bz,vals.reshape(26,3,n),optimize=True).reshape(26,3,20,16)
    radius=p.rn[None,:,None]
    modes=ms[:,None,None]
    curl_r=1j*modes*vals[:,2]/radius-dz[:,1]
    curl_phi=dz[:,0]-dr[:,2]
    curl_z=dr[:,1]+vals[:,1]/radius-1j*modes*vals[:,0]/radius
    modal_curl=np.stack([curl_r,curl_phi,curl_z],axis=1)
    E=np.einsum('mcij,mk->ikjc',vals,P,optimize=True)
    CURL=np.einsum('mcij,mk->ikjc',modal_curl,P,optimize=True)
    H=CURL/(1j*OMEGA*MU0)
    R=p.rn[:,None,None,None]
    CHI=chi(R)
    D=EPS0*(1+CHI)*E
    B=MU0*H
    P_SI=EPS0*CHI*E
    # Source variable for the outgoing Maxwell integral is chi*E (V/m),
    # whereas actual SI polarization is epsilon_0 chi E (C/m^2).
    SOURCE_FIELD=CHI*E
    Ec=E;Hc=np.conj(H)
    S=0.5*np.real(np.stack((Ec[...,1]*Hc[...,2]-Ec[...,2]*Hc[...,1],
                            Ec[...,2]*Hc[...,0]-Ec[...,0]*Hc[...,2],
                            Ec[...,0]*Hc[...,1]-Ec[...,1]*Hc[...,0]),axis=-1))
    # Internal exact constitutive identities to floating arithmetic.
    d_err=float(np.max(abs(D-EPS0*E-P_SI)))
    b_err=float(np.max(abs(B-MU0*H)))
    h_err=float(np.max(abs(CURL-1j*OMEGA*MU0*H)))
    assert all(np.isfinite(x).all() for x in (E,H,D,B,P_SI,S))
    assert max(d_err,b_err,h_err)<1e-10
    np.savez_compressed(OUT,m_orders=ms,radius_m=p.rn,phi_radians=phi,z_m=p.zn,
      E_cyl_V_per_m=E,H_cyl_A_per_m=H,D_cyl_C_per_m2=D,B_cyl_T=B,
      polarization_SI_C_per_m2=P_SI,chi_E_source_V_per_m=SOURCE_FIELD,
      Poynting_cyl_W_per_m2=S,f_Hz=np.array(30e9),
      mu0_SI_approx=np.array(MU0),epsilon0_SI_approx=np.array(EPS0),
      original_R98=np.array(False),global_eta_w_upper_certified=np.array(False),
      provenance=np.array('R102 independent reconstructed field from R94/PDF sources, not R98 original arrays'))
    report={'provenance':'new R102 field, original R98 missing','source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),
      'output_sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
      '26mode_3D_grid':[20,64,16],'max_abs_E_V_per_m':float(np.max(np.linalg.norm(E,axis=-1))),
      'max_abs_H_A_per_m':float(np.max(np.linalg.norm(H,axis=-1))),
      'max_abs_B_T':float(np.max(np.linalg.norm(B,axis=-1))),
      'max_abs_D_C_m2':float(np.max(np.linalg.norm(D,axis=-1))),
      'max_abs_S_W_m2':float(np.max(np.linalg.norm(S,axis=-1))),
      'max_constitutive_D_identity_error_C_m2':d_err,
      'max_constitutive_B_identity_error_T':b_err,
      'max_definition_of_H_curl_error_V_m2':h_err,
      'sigma_Maxwell_eta_w_global_upper_certified':False,
      'time_seconds':time.monotonic()-tic}
    AUDIT.write_text(json.dumps(report,indent=2)+'\n')
    print('PASS R102 3D fields',report,flush=True)
if __name__=='__main__':main()

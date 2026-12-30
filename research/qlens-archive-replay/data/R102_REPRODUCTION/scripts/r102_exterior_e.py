#!/usr/bin/env python3
"""R102 numerically evaluated outside-cylinder outgoing electric field.
Uses inherited Maxwell volume/side/end charge quadrature and an independent
higher-order quadrature comparison; differences are diagnostics not certified.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,hashlib,json,time
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=Path(os.environ.get('QLENS_R102_ROOT',HERE.parent.parent))/'QLENS_R94_20261107'
DATA_DIR=Path(os.environ.get('QLENS_R102_RESULTS',HERE.parent/'results'))
sys.path.insert(0,str(ROOT/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator
SRC=DATA_DIR/'R102_NINE_SOURCE_REDUCED_BASIS_26MODE_20x16_NONORIGINAL.npz'
OUT=DATA_DIR/'R102_R98_STYLE_EXTERIOR_3D_E_NONORIGINAL.npz'
AUDIT=DATA_DIR/'R102_EXTERIOR_AUDIT.json'

def build(p,inp,ro,zo,q,phi):
    op=make_operator(p,ro,zo,q=q,phi=phi,modes=np.arange(14),log_every=0)
    scattered=np.empty((14,3,len(ro)),complex)
    incident=np.empty_like(scattered)
    for m in range(14):
        v=np.concatenate([inp[field][12+m].ravel() for field in ('E_r','E_phi','E_z')])
        scattered[m]=(op[m]@v).reshape(3,len(ro))
        incident[m]=p.incident(m,ro,zo).T
    return scattered,incident

def signed_positive(modes):
    v=np.empty((26,)+modes.shape[1:],complex)
    for j,m in enumerate(range(-12,14)):
        v[j]=modes[m] if m>=0 else modes[-m]*np.array([-1,1,-1])[:,None]
    return v

def render(v,ph):
    v=v.reshape(26,3,2,16)
    e=np.exp(1j*np.arange(-12,14)[:,None]*ph[None,:])
    return np.einsum('mcij,mk->ikjc',v,e,optimize=True)

def main():
    tic=time.monotonic();p=Problem(20,16);f=np.load(SRC,allow_pickle=False)
    rnodes=np.array([0.0275,0.0325]);ro=np.repeat(rnodes,16);zo=np.tile(p.zn,2)
    out4,inc=build(p,f,ro,zo,4,96)
    out5,inc5=build(p,f,ro,zo,5,128)
    difference=float(np.max(abs(out5-out4)))
    assert np.max(abs(inc-inc5))<1e-14
    ph=(np.arange(64)+0.5)*2*np.pi/64
    scat=render(signed_positive(out5),ph)
    inci=render(signed_positive(inc5),ph)
    total=scat+inci
    np.savez_compressed(OUT,radius_m=rnodes,phi_radians=ph,z_m=p.zn,
      E_scattered_cyl_V_per_m=scat,E_incident_cyl_V_per_m=inci,E_total_cyl_V_per_m=total,
      source_sha256=np.array(hashlib.sha256(SRC.read_bytes()).hexdigest()),
      outgoing_maxwell_volume_side_end_contributions=np.array(True),
      original_R98=np.array(False),global_Maxwell_eta_upper_certified=np.array(False))
    report={'file':OUT.name,'output_sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
      'original_R98_exterior':False,'shape':[2,64,16,3],'radii_m':rnodes.tolist(),
      'max_abs_scattered_V_m':float(np.max(np.linalg.norm(scat,axis=-1))),
      'max_abs_total_V_m':float(np.max(np.linalg.norm(total,axis=-1))),
      'max_complex_modal_q4phi96_vs_q5phi128':difference,
      'comparison_is_not_an_interval_error_bound':True,'global_eta_w_upper_certified':False,
      'seconds':time.monotonic()-tic}
    AUDIT.write_text(json.dumps(report,indent=2)+'\n')
    print('PASS numeric exterior 26-mode field',report,flush=True)
if __name__=='__main__':main()

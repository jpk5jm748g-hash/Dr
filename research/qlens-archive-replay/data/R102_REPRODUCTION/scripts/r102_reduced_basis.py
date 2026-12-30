#!/usr/bin/env python3
"""R101 re-executed full-vector finite-cylinder Maxwell reduced-basis search.
All 26 signed modes, eight physically computed field sources, 55 training and
45 disjoint holdout locations; original R98 data is unavailable. This is not
any lost R100 NPZ and output residuals are sample diagnostics, not upper bounds.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,time,json,hashlib
import numpy as np
from scipy.linalg import svd
HERE=Path(__file__).resolve().parent
BASE=Path(os.environ.get('QLENS_R102_ROOT',HERE.parent.parent))
ROOT=BASE/'QLENS_R94_20261107'
REBUILT=BASE/'REBUILT_NONORIGINAL'
DATA_DIR=Path(os.environ.get('QLENS_R102_RESULTS',HERE.parent/'results'))
sys.path.insert(0,str(ROOT/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,A,BETA,DELTA
OUT=DATA_DIR/'R102_NINE_SOURCE_REDUCED_BASIS_26MODE_20x16_NONORIGINAL.npz'
REPORT=DATA_DIR/'R102_NINE_SOURCE_REDUCED_BASIS_AUDIT.json'
SOURCE_SPEC=[
 ('R93 original','R93_REFINED_26MODE_20x16_SPATIAL_CANDIDATE.npz',20,16,None),
 ('R94 one-witness','QLENS_R94_EXECUTED_26MODE_WEAK_DEFLECTION.npz',20,16,None),
 ('R94 two-witness','QLENS_R94_EXECUTED_TWO_WITNESS_26MODE_ARRAY.npz',20,16,None),
 ('R93 grid correction','R93_EXECUTED_26MODE_GRID_DEFECT_CORRECTION.npz',20,16,'corrected'),
 ('R91 original','R91_EXTENSION/R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz',16,12,None),
 ('R86 colocation','R86_EXTENSION/R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz',12,10,None),
 ('R100-like rebuilt','REBUILT_NONORIGINAL/R100_LIKE_WEAK_26MODE_FROM_R94_NONORIGINAL.npz',20,16,None),
 ('R95-style R101','R101_REEXECUTION/R101_R95_STYLE_CHEB_26MODE_12x8_NONORIGINAL.npz',12,8,None),
 ('R102 R95 regenerated native 20x16','R102_RESULTS/R102_R95_5500_DISCRETE_CHEB_26MODE_20x16_RECREATED.npz',20,16,None),
]
FIELDS=('E_r','E_phi','E_z')

def load_sources(dest):
    fields=[];records=[]
    for name,rel,nr,nz,typ in SOURCE_SPEC:
        file=(DATA_DIR/rel.split('/',1)[1] if rel.startswith('R102_RESULTS/') else
              BASE/rel if rel.startswith(('REBUILT_NONORIGINAL/','R101_REEXECUTION/')) else ROOT/rel)
        p=Problem(nr,nz)
        with np.load(file,allow_pickle=False) as d:
            assert np.array_equal(d['m_orders'],np.arange(-12,14)),name
            basis=p.basis(dest.r,dest.z) if (nr,nz)!=(dest.nr,dest.nz) else np.eye(dest.n)
            if typ=='corrected': keys=('corrected_E_r','corrected_E_phi','corrected_E_z')
            else: keys=FIELDS
            mode=np.stack([(np.asarray(d[key]).reshape(26,nr*nz)@basis.T).reshape(26,dest.nr,dest.nz) for key in keys],axis=1)
            assert np.isfinite(mode).all()
            assert all(np.array_equal(mode[12-s], np.array([-1,1,-1])[:,None,None]*mode[12+s])
                        for s in range(1,13) if (nr,nz)==(dest.nr,dest.nz))
            fields.append(mode)
            records.append({'name':name,'source':str(file.relative_to(BASE)) if file.is_relative_to(BASE) else str(file.name),
                'original_R100':False, 'sha256':hashlib.sha256(file.read_bytes()).hexdigest(),
                'interpolation':(nr,nz)!=(dest.nr,dest.nz)})
    return np.asarray(fields),records

def rms(defects,rr,which):
    # defect (14,3,n), physical whole-angular modal weights [1,2,...,2,1]
    ww=(BETA/DELTA)*(rr/A)**2
    factors=np.array([1]+[2]*12+[1])
    amp=np.sum(np.abs(defects[:,:,which])**2,axis=1)
    return float(np.sqrt(np.sum(factors[:,None]*amp*ww[which][None,:])/(np.sum(ww[which]))))

def main():
    tic=time.monotonic(); dest=Problem(20,16)
    src,srcinfo=load_sources(dest)
    ns=src.shape[0]
    assert ns==9
    rng=np.random.default_rng(20261123)
    rr=A*np.sqrt(rng.uniform(0.0001,0.9999,size=100))
    zz=(rng.random(100)-0.5)*dest.ez[-1]*2 # uniform axial points in [-L/2,+L/2]
    assert np.max(abs(zz))<0.005
    rrfit,zzfit=rr[:55],zz[:55]
    print('independent 100-point Maxwell operator q4 phi96; 55 train, 45 holdout',flush=True)
    V=make_operator(dest,rr,zz,q=4,phi=96,modes=np.arange(14),log_every=20)
    Bs=dest.basis(rr,zz)
    resid=np.empty((14,ns,3,len(rr)),complex)
    inc=np.empty((14,3,len(rr)),complex)
    fitcoefs=np.empty((14,ns),complex)
    modalTrain=[];modalHold=[]
    for m in range(14):
        inc[m]=dest.incident(m,rr,zz).T
        vE=src[:,m+12].reshape(ns,3*dest.n).T
        visible=np.concatenate([(Bs@src[:,m+12,j].reshape(ns,dest.n).T).T for j in range(3)],axis=1).T
        # Vh acts on each basis source on the same off-grid samples.
        scattered=V[m]@vE
        # per-field residual Einc + VchiE - E; fitted linear combo of (V-I) columns.
        A_mat=(scattered-visible)
        resid[m]=A_mat.T.reshape(ns,3,len(rr))
        vt=A_mat.reshape(3,len(rr),ns)[:,:55,:].reshape(3*55,ns)
        bb=-inc[m,:,:55].reshape(-1)
        u,s,vh=svd(vt,full_matrices=False,check_finite=False)
        lam=0.06*s[0]
        c=vh.conj().T@((s/(s*s+lam*lam))*(u.conj().T@bb))
        fitcoefs[m]=c
        trained=inc[m]+(A_mat@c).reshape(3,len(rr))
        if m in [0,2,5,8,12,13]:print('mode',m,'train ||r||',np.linalg.norm(trained[:,:55]),'hold ||r||',np.linalg.norm(trained[:,55:]),flush=True)
        modalTrain.append(float(np.linalg.norm(trained[:,:55])))
        modalHold.append(float(np.linalg.norm(trained[:,55:])))
    # New field from actual complex linear combinations of each of the 14 positive blocks.
    pos=np.stack([
        np.tensordot(fitcoefs[m],src[:,m+12],axes=(0,0)) for m in range(14)])
    E=np.empty((26,3,dest.nr,dest.nz),complex)
    for ix,m in enumerate(range(-12,14)):
        E[ix]=pos[m] if m>=0 else pos[-m]*np.array([-1,1,-1])[:,None,None]
    assert np.isfinite(E).all()
    np.savez_compressed(OUT,m_orders=np.arange(-12,14),E_r=E[:,0],E_phi=E[:,1],E_z=E[:,2],
      radius_nodes_m=dest.rn,z_nodes_m=dest.zn,positive_modal_reduced_coefficients=fitcoefs,
      original_R100_array=np.array(False),certified_continuum_maxwell_upper=np.array(False),
      source_names=np.array([q['name'] for q in srcinfo]),fixed_seed=np.array(20261123),
      train_points=np.array(55),holdout_points=np.array(45),quad=np.array(4),angular_points=np.array(96))
    def defects_for(i):
        return inc+resid[:,i,:,:]
    chosen=inc+np.einsum('mk,mkjn->mjn',fitcoefs,resid,optimize=True)
    baselines={}
    for k,info in enumerate(srcinfo):
        dd=defects_for(k);baselines[info['name']]={'training':rms(dd,rr,np.arange(55)),
                                                    'holdout':rms(dd,rr,np.arange(55,100))}
    chosenScores={'training':rms(chosen,rr,np.arange(55)),'holdout':rms(chosen,rr,np.arange(55,100))}
    # Exact same numerical kernel: direct evaluation at disjoint 8 points, unlike linear combination.
    rr2=rr[55:63];zz2=zz[55:63]
    V2=make_operator(dest,rr2,zz2,q=5,phi=128,modes=np.arange(14),log_every=0)
    Br=dest.basis(rr2,zz2)
    consistency=[];q2=[]
    for m in range(14):
        nn=np.stack([Br@pos[m,j].ravel() for j in range(3)])
        rhs=dest.incident(m,rr2,zz2).T
        direct=rhs+(V2[m]@pos[m].reshape(3*dest.n)).reshape(3,-1)-nn
        pieces=[]
        for kk in range(ns):
            source=src[kk,m+12].reshape(3*dest.n)
            val=rhs+(V2[m]@source).reshape(3,-1)-np.stack([Br@src[kk,m+12,j].ravel() for j in range(3)])
            pieces.append(val-rhs)
        combined=rhs+np.tensordot(fitcoefs[m],np.asarray(pieces),axes=(0,0))
        consistency.append(float(np.max(abs(direct-combined))))
    rec={'provenance':'New R102 independent NINE-source R94/PDF-based recomputation; not any lost R100 NPZ',
        'input_sources':srcinfo,'positive_modes':14,'signed_modes':26,'train_count':55,
        'heldout_count':45,'random_seed':20261123,'quad_at_train_and_holdout':[4,96],
        'alternative_quad_at_8_independent_points':[5,128],
        'original_R100_numerical_values_reproduced':False,'floating_relative_integration_error_certified':False,
        'whole_domain_eta_upper_certified':False,'observed':chosenScores,'source_baselines':baselines,
        'max_numerical_linearity_error_at_independent_points':max(consistency),
        'output_sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),'seconds':time.monotonic()-tic}
    REPORT.write_text(json.dumps(rec,indent=2)+'\n')
    print('PASS',chosenScores,'independent reapplication diff',max(consistency),'sec',rec['seconds'],flush=True)
if __name__=='__main__':main()

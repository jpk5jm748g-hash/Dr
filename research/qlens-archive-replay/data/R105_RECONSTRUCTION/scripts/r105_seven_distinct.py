"""Reconstruct a seven-distinct-source fit; reuse hashed R104 actions, execute new source and independent checks. No tuning to published metrics."""
from pathlib import Path
import sys,json,hashlib
BASE=Path(__file__).resolve().parents[2];sys.path.insert(0,str(BASE/'R104_REPLAY/scripts'))
from r104_action import *
from scipy.linalg import svd
O=BASE/'R105_RECONSTRUCTION/results';p=Problem(20,16)
meta=json.loads((OUT/'R104_R100_SEVEN_SOURCE_REPLAY.json').read_text());oldpaths=[BASE/x['path'] for x in meta['sources']]
for x,f in zip(meta['sources'],oldpaths):assert hashlib.sha256(f.read_bytes()).hexdigest()==x['sha256']
with np.load(oldpaths[1]) as d:assert np.array_equal(load(oldpaths[0]),np.stack([d['corrected_'+k][12:] for k in KEY],axis=1))
paths=[oldpaths[i] for i in [0,2,3,4,5]]+[OUT/'R104_R98_HIGH_PICARD.npz',oldpaths[6]]
fields=np.stack([load(a) for a in paths]);hashes=[hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest() for x in fields];assert len(set(hashes))==7
with np.load(OUT/'R104_R100_100POINT_SEVEN_SOURCE.npz') as old:
 r,z=old['r'],old['z'];a=old['positive_source_action'];e=old['positive_source_fields'];assert np.array_equal(a[0],a[1]) and np.array_equal(e[0],e[1]);newa=action(p,fields[5:6],r,z,6,128,12,192)[0];v=np.concatenate([a[[0,2,3,4,5]],newa[None],a[6:7]])
ev=fields_at(p,fields,r,z);dif=v-ev;inc=incident(p,r,z);old=inc+dif[-1];rows=[];out={'r':r,'z':z,'source_fields':ev,'source_actions':v,'incident':inc,'train_mask':np.arange(100)<55};weight=(BETA/DELTA)*(r/A)**2
for rule in ['unweighted','weighted']:
 pos=[];res=[];coef=[]
 for m in MODES:
  G=dif[:,m,:,:55].reshape(7,-1).T;b=-inc[m,:,:55].ravel();w=np.tile(np.sqrt(weight[:55]),3) if rule=='weighted' else np.ones(len(b))
  u,s,vh=svd(G*w[:,None],full_matrices=False);c=vh.conj().T@((s/(s*s+(.06*s[0])**2))*(u.conj().T@(b*w)))
  coef.append(c);pos.append(np.tensordot(c,fields[:,m],axes=1));res.append(inc[m]+np.tensordot(c,dif[:,m],axes=1))
 pos=np.array(pos);res=np.array(res);coef=np.array(coef);fp=O/f'R105_R100_SEVEN_DISTINCT_{rule.upper()}.npz';save(fp,p,pos,coefficients=coef,source_names=np.array([x.name for x in paths]));vv=action(p,pos[None],r[55:63],z[55:63],6,128,12,192)[0];dd=inc[:,:,55:63]+vv-fields_at(p,pos[None],r[55:63],z[55:63])[0];err=float(np.max(abs(dd-res[:,:,55:63])));assert err<1e-10
 f=np.r_[1,2*np.ones(12),1];scores=[];physical=[]
 for d in [old,res]:
  scores.append([rms(d[:,:,:55],r[:55]),rms(d[:,:,55:],r[55:])]);physical.append([float(np.sqrt(np.sum(f[:,None]*np.sum(abs(d[:,:,j])**2,axis=1)*weight[j])/(len(weight[j])*BETA/(2*DELTA)))) for j in [slice(0,55),slice(55,100)]])
 rows.append({'rule':rule,'field':fp.name,'self_normalized_rms':scores,'exact_volume_normalization_MC_rms':physical,'independent_max_difference':err,'field_sha256':hashlib.sha256(fp.read_bytes()).hexdigest()});out['res_'+rule]=res;out['coef_'+rule]=coef;print(rows[-1],flush=True)
np.savez_compressed(O/'R105_R100_SEVEN_DISTINCT_ACTIONS.npz',**out)
(O/'R105_R100_SEVEN_DISTINCT_REPLAY.json').write_text(json.dumps({'source_paths':[str(x.relative_to(BASE)) for x in paths],'distinct_field_hashes':hashes,'r104_duplicate_verified':True,'points':'R104 frozen seed, no historical metric fitting','volume':[6,128],'surface':[12,192],'reg':.06,'rows':rows,'published_scores':[[.008540764,.007873866],[.003232383,.004143958]],'global_upper_certified':False},indent=2))

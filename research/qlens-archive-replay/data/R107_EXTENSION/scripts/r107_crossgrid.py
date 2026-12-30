"""Independent comparisons across actual solved grids. Diagnostics only."""
from pathlib import Path
import json,numpy as np
from r107_spectral import Grid,OUT
from scipy.ndimage import map_coordinates

def field(d):return np.stack([d[k] for k in ('E_r','E_phi','E_z')],axis=1)
rec=[]
for a,b in [('RF48','RF80'),('RF80','RF128'),('OPTICAL192','OPTICAL320'),('OPTICAL320','OPTICAL_LOSSLESS320')]:
 with np.load(OUT/f'{a}_modal.npz') as da,np.load(OUT/f'{b}_modal.npz') as db:
  x,y=field(da),field(db);assert x.shape==y.shape
  w=da['radius_nodes_m']**3;d=float(np.sqrt(np.sum(abs(x-y)**2*w[None,None,:,None])/(w.sum()*x.shape[-1])));rec.append({'comparison':a+' to '+b,'weighted_modal_difference_V_m':d});print(a,b,d,flush=True)
# Prolongate a coarse scattering envelope to fine physical cells, then apply the finer operator.
for a,b in [('RF48','RF80'),('RF80','RF128'),('OPTICAL192','OPTICAL320')]:
 with np.load(OUT/f'{a}_grid.npz') as d:
  p=json.loads(str(d['params_json']));old=Grid(d['shape'],p['kind'],p['corner'],p['delta']);s=old.action(d['field_envelope']);del old
 with np.load(OUT/f'{b}_grid.npz') as d:
  p=json.loads(str(d['params_json']));new=Grid(d['shape'],p['kind'],p['corner'],p['delta']);ref=d['field_envelope']
  with np.load(OUT/f'{a}_grid.npz') as da:idx=(new.xyz+new.T/2)/(new.T/np.asarray(da['shape']))[:,None]-.5
  def interp(x):return map_coordinates(x.real,idx,order=3,mode='wrap')+1j*map_coordinates(x.imag,idx,order=3,mode='wrap')
  u=new.inc+np.array([interp(s[i]) for i in range(3)]);diff=new.rms(u-ref);r=new.rms(new.matvec(u.ravel())-new.inc.ravel());rec.append({'prolongation':a+' to '+b,'fine_grid_weighted_residual_V_m':r,'fine_grid_field_difference_V_m':diff});print(a,b,r,diff,flush=True);del new,s
(OUT/'R107_CROSSGRID_DIAGNOSTICS.json').write_text(json.dumps(rec,indent=2)+'\n')

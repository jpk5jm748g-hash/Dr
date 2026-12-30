"""Sensitivity to unspecified surface integration, not a determination of the original code.
Tests standard surface orders with the published fixed volume rule and no parameter optimization.
"""
from r104_action import *
p=Problem(20,16);E=load(BASE/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_5500_Q4_PHI96_26MODE_20x16_RECREATED.npz');vol=2*np.pi*p.r*(p.rhi-p.rlo)*(p.zhi-p.zlo);data=np.load(OUT/'R104_R98_RAW_ACTION_s6_128_physical_midpoint_volume.npz');raw=data['D0'][12:]
def surf(sq,sp):
 sv=surface_source(p,E[None],sq);vals=[]
 for rv,zv in zip(p.r,p.z):
  v=np.zeros((14,3),complex)
  for r,z,src in sv:
   _,_,_,hg,_=kernels(rv,zv,r,z,sp);v-=np.einsum('mcp,fmp->fmc',hg,src)[0]
  vals.append(v)
 return np.stack(vals,axis=-1)
s0=surf(6,128);out=[]
for sq,sp in [(6,128),(8,128),(10,128),(12,128),(16,128),(20,128),(8,160),(10,160),(12,160)]:
 sc=surf(sq,sp);value=rms(raw+sc-s0,p.r,vol);out.append({'surface':[sq,sp],'rms':value});print(sq,sp,value,flush=True)
(OUT/'R104_R98_UNSPECIFIED_SURFACE_SENSITIVITY.json').write_text(json.dumps({'published':.0075034474,'candidate_rules':out,'not_original_setting_identification':True},indent=2))

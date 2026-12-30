from r104_action import *
p=Problem(20,16);src=BASE/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_5500_Q4_PHI96_26MODE_20x16_RECREATED.npz'; E0=load(src);inc=incident(p,p.r,p.z);vol=2*np.pi*p.r*(p.rhi-p.rlo)*(p.zhi-p.zlo);weight=(BETA/DELTA)*(p.r/A)**2;rows=[]
# The PDF specifies volume q6/128. Surface rule is not given for these first steps.
# Test the inherited equal-rule convention and the separate doubled surface rule.
for sq,sp in [(6,128),(12,192)]:
 V0=action(p,E0[None],p.r,p.z,6,128,sq,sp)[0];D0=inc+V0-E0.reshape(14,3,-1);E1=(inc+V0).reshape(E0.shape)
 V1=action(p,E1[None],p.r,p.z,6,128,sq,sp)[0];D1=inc+V1-E1.reshape(14,3,-1)
 for label,wt in [('physical_midpoint_volume',vol*weight),('weight_only',weight),('unweighted',np.ones_like(weight))]:
  E2,alpha=mix(E0,E1,D0,D1,wt);D2=D0+alpha[:,None,None]*(D1-D0);V2=V0+alpha[:,None,None]*(V1-V0)
  vv=vol if label=='physical_midpoint_volume' else None
  if label=='unweighted':
   score=lambda x:float(np.sqrt(np.sum(np.r_[1,2*np.ones(12),1][:,None]*np.sum(abs(x)**2,axis=1))/x.shape[-1]))
  else:score=lambda x:rms(x,p.r,vv)
  vals=[score(d) for d in [D0,D1,D2]];print('R98 raw',sq,sp,label,vals,flush=True);rows.append({'volume':[6,128],'surface':[sq,sp],'weight_rule':label,'rms':vals})
  # Save each candidate including direct-action outputs; provenance is explicit.
  path=OUT/f'R104_R98_RAW_s{sq}_{sp}_{label}.npz';save(path,p,E2,volume_q=6,angular_points=128,surface_q=sq,surface_phi=sp,weights=wt,affine_alpha=alpha)
  np.savez_compressed(OUT/f'R104_R98_RAW_ACTION_s{sq}_{sp}_{label}.npz',r=p.r,z=p.z,m_orders=np.arange(-12,14),V0=signed(V0),V1=signed(V1),V2=signed(V2),D0=signed(D0),D1=signed(D1),D2=signed(D2),alpha=alpha,weights=wt)
 save(OUT/f'R104_R98_PICARD_s{sq}_{sp}.npz',p,E1,volume_q=6,angular_points=128,surface_q=sq,surface_phi=sp)
(OUT/'R104_R98_RAW_REPLAY.json').write_text(json.dumps({'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'published_RMS':[7.5034474e-3,3.7918522e-3,3.1804086e-3],'raw_replays':rows,'not_global_upper':True},indent=2))

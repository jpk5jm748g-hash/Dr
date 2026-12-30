from r104_action import *
from fractions import Fraction as F
import json
p0=Problem(16,12);ii=np.arange(0,p0.n,p0.n//32);r=p0.rlo[ii]+.371*(p0.rhi[ii]-p0.rlo[ii]);z=p0.zlo[ii]+.619*(p0.zhi[ii]-p0.zlo[ii]);vol=2*np.pi*r*(p0.rhi[ii]-p0.rlo[ii])*(p0.zhi[ii]-p0.zlo[ii]);report=[]
for nr,nz,old in [(12,8,4.7813023e-3),(20,16,7.1971965e-3)]:
 p=Problem(nr,nz);path=BASE/'R103_AUDIT/R95_METHOD_MATCH'/f'R103_R95_5500_Q4_PHI96_26MODE_{nr}x{nz}_RECREATED.npz';field=load(path)
 rr,zz=r[:4],z[:4];v=action(p,field[None],rr,zz,4,96,workers=1)[0];V=make_operator(p,rr,zz,q=4,phi=96,log_every=0);v2=np.stack([(V[m]@field[m].ravel()).reshape(3,-1) for m in MODES]);err=np.max(abs(v-v2));assert err<1e-12,err
 a=action(p,field[None],r,z,8,192,workers=3)[0];d=incident(p,r,z)+a-fields_at(p,field[None],r,z)[0];val=rms(d,r,vol);print(nr,nz,val,'published',old,'crosscheck',err,flush=True)
 np.savez_compressed(OUT/f'R104_R95_{nr}x{nz}_32point_actions.npz',r=r,z=z,volume_weight=vol,action=signed(a),residual=signed(d),m_orders=np.arange(-12,14),q=8,phi=192)
 report.append({'grid':[nr,nz],'source':str(path.relative_to(BASE)),'published':old,'recomputed':val,'rounded_match':float(f'{val:.7e}')==old,'matrix_action_max_diff':float(err),'coordinates':'inherited R91/R93 deterministic 32-point protocol'})
(OUT/'R104_R95_32point_replay.json').write_text(json.dumps(report,indent=2))

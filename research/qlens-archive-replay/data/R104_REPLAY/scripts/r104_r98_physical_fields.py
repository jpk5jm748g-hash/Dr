"""R98 equations 11-14 and the stated exterior rules, from the new R104 R98 field."""
from r104_action import *
mu0=1.25663706212e-6;eps0=1/(mu0*299792458.**2);omega=2*np.pi*30e9
p=Problem(20,16);path=OUT/'R104_R98_FINAL_26MODE.npz';e=signed(load(path));m=np.arange(-12,14)[:,None,None];r=p.rn[None,:,None];phi=(np.arange(64)+.5)*2*np.pi/64
D={}
for a,b in [(1,0),(0,1),(2,0),(1,1),(0,2)]:D[a,b]=(e.reshape(26,3,p.n)@p.basis(p.r,p.z,dr=a,dz=b).T).reshape(e.shape)
er,ep,ez=e.transpose(1,0,2,3);rr,pr,zr=D[1,0].transpose(1,0,2,3);rz,pz,zz=D[0,1].transpose(1,0,2,3);rrr,prr,zrr=D[2,0].transpose(1,0,2,3);rrz,prz,zrz=D[1,1].transpose(1,0,2,3);rzz,pzz,zzz=D[0,2].transpose(1,0,2,3)
cr=1j*m/r*ez-pz;cp=rz-zr;cz=pr+ep/r-1j*m/r*er
ccr=1j*m/r*cz-rzz+zrz;ccp=1j*m/r*zz-pzz-prr-pr/r+ep/r**2+1j*m/r*rr-1j*m/r**2*er;ccz=rrz-zrr+cp/r-1j*m/r*cr
curl=np.stack([cr,cp,cz],axis=1);curlcurl=np.stack([ccr,ccp,ccz],axis=1);amp_res=curlcurl-K*K*(1+chi(r[:,None,:,:]))*e
Gauss=eps0*((1+chi(r))*(rr+er/r+1j*m/r*ep+zz)+dchi(r)*er)
phase=np.exp(1j*np.arange(-12,14)[:,None]*phi[None,:]);cp=np.cos(phi)[None,:,None];sp=np.sin(phi)[None,:,None]
def rot(x):
 x=x.copy();a=x[...,0].copy();b=x[...,1].copy();x[...,0]=cp*a-sp*b;x[...,1]=sp*a+cp*b;return x
def synth(v):return rot(np.einsum('mcij,mp->ipjc',v,phase,optimize=True))
E=synth(e);H=synth(curl)/(1j*omega*mu0);B=mu0*H;P=eps0*chi(p.rn)[:,None,None,None]*E;DD=eps0*E+P;S=.5*np.real(np.cross(E,H.conj()))
np.savez_compressed(OUT/'R104_R98_3D_E_H_D_B_P_S_CARTESIAN.npz',r=p.rn,z=p.zn,phi=phi,E=E,H=H,D=DD,B=B,P=P,S=S,coordinate_system='Cartesian',global_upper_certified=False,source_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
np.savez_compressed(OUT/'R104_R98_INTERIOR_MAXWELL_GAUSS_DIAGNOSTICS.npz',m_orders=np.arange(-12,14),r=p.rn,z=p.zn,curlcurl_minus_k2_eps_E=amp_res,div_D=Gauss,diagnostic_only=True)
# 32 target nodes at two specified exterior shells.
rs=np.array([1.15*A,1.35*A]);ro=np.repeat(rs,16);zo=np.tile(p.zn,2);pos=load(path);a=action(p,pos[None],ro,zo,8,160,16,256)[0];b=action(p,pos[None],ro,zo,10,192,20,320)[0];i=incident(p,ro,zo);sc=synth(signed(b).reshape(26,3,2,16));inc=synth(signed(i).reshape(26,3,2,16));tot=sc+inc
np.savez_compressed(OUT/'R104_R98_3D_EXTERIOR_E_CARTESIAN.npz',r=rs,z=p.zn,phi=phi,scattered=sc,incident=inc,total=tot,low_rule_signed_modal=signed(a),high_rule_signed_modal=signed(b),coordinate_system='Cartesian',global_upper_certified=False)
res={'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'grid':[20,64,16],'exterior_grid':[2,64,16],'E_max':float(np.linalg.norm(E,axis=-1).max()),'H_max':float(np.linalg.norm(H,axis=-1).max()),'D_constitutive_max_diff':float(abs(DD-eps0*E-P).max()),'exterior_modal_two_rule_max_difference':float(abs(a-b).max()),'published_exterior_max_difference':4.107e-9,'not_interval_bounds':True}
(OUT/'R104_R98_PHYSICAL_FIELD_REPLAY.json').write_text(json.dumps(res,indent=2));print(res,flush=True)

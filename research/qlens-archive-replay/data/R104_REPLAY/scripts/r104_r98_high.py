"""Paper-defined singular subtraction and near-cell refinement; all missing point coordinates replaced by documented independent sets."""
from r104_action import *
p=Problem(20,16);R95=load(BASE/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_5500_Q4_PHI96_26MODE_20x16_RECREATED.npz');src=OUT/'R104_R98_RAW_s6_128_physical_midpoint_volume.npz';E0=load(src)
vol=2*np.pi*p.r*(p.rhi-p.rlo)*(p.zhi-p.zlo);seed=20261125;rng=np.random.default_rng(seed)
r=A*np.sqrt(rng.uniform(.0001,.9999,80));z=L*(rng.uniform(.0001,.9999,80)-.5);t=time.monotonic()
# R98 Eq. 7-9 verification by independent boundary integral: grad U0=-int_boundary G0 n dS.
from scipy.special import ellipk
from scipy.integrate import quad
# gradient radial component via direct smooth side integral (angle+z); axial via disk elliptic integral.
def boundary_gradient(rv,zv):
 angle=(np.arange(4096)+.5)*2*np.pi/4096;c=np.cos(angle);d=np.sqrt(A*A+rv*rv-2*A*rv*c)
 side=-A/2*np.mean(c*(np.arcsinh((L/2-zv)/d)+np.arcsinh((L/2+zv)/d)))
 def cap(h):
  def f(a):
   den=(rv+a)**2+h*h;return a*ellipk(4*rv*a/den)/np.sqrt(den)/np.pi
  return quad(f,0,A,epsabs=1e-14,epsrel=1e-12)[0]
 return np.array([side,0.,cap(L/2+zv)-cap(L/2-zv)])
static=[]
for rv,zv in zip(r[:4],z[:4]):
 u,g=static_potential(rv,zv,4096);gg=boundary_gradient(rv,zv);static.append({'r':rv,'z':zv,'U0':u,'gradient':g.tolist(),'boundary_gradient':gg.tolist(),'max_difference':float(max(abs(g-gg)))})
print('static boundary check',max(x['max_difference'] for x in static),flush=True)
# Exact PDF volume/near-cell configurations. Surface q16/256 and q20/320 are the stated exterior rules;
# used as independently declared interior convention as interior surface rule is absent in PDF.
raw0=action(p,E0[None],r[:16],z[:16],8,160,16,256)[0];raw1=action(p,E0[None],r[:16],z[:16],10,192,20,320)[0]
sub0=action(p,E0[None],r[:16],z[:16],8,160,16,256,True)[0];sub1=action(p,E0[None],r[:16],z[:16],10,192,20,320,True)[0]
near0=action(p,E0[None],r[:16],z[:16],8,160,16,256,True,(24,384))[0];near1=action(p,E0[None],r[:16],z[:16],10,192,20,320,True,(24,384))[0]
near2=action(p,E0[None],r[:16],z[:16],10,192,20,320,True,(32,384))[0]
changes=[float(np.max(abs(x-y))) for x,y in [(raw0,raw1),(sub0,sub1),(near0,near1),(near1,near2)]];print('R98 sensitivity',changes,flush=True)
np.savez_compressed(OUT/'R104_R98_16POINT_SINGULAR_SUBTRACTION.npz',r=r[:16],z=z[:16],m_orders=np.arange(-12,14),raw8=signed(raw0),raw10=signed(raw1),sub8=signed(sub0),sub10=signed(sub1),near24_8=signed(near0),near24_10=signed(near1),near32_10=signed(near2))
(OUT/'R104_R98_SINGULAR_DIAGNOSTIC.json').write_text(json.dumps({'seed':seed,'new_points_not_original':True,'static_boundary_crosscheck':static,'max_changes':changes,'published_changes':[4.1793233e-4,5.9927756e-5,6.8429510e-6,1.39263e-5],'not_error_bounds':True},indent=2))
# High-order Picard on all 320 nodes; then 80 independent sample points, split 40/40.
A0=action(p,E0[None],p.r,p.z,10,192,20,320,True,(24,384))[0];inc=incident(p,p.r,p.z);D0=inc+A0-E0.reshape(14,3,-1);E1=(inc+A0).reshape(E0.shape);save(OUT/'R104_R98_HIGH_PICARD.npz',p,E1,source_sha256=hashlib.sha256(src.read_bytes()).hexdigest())
np.savez_compressed(OUT/'R104_R98_320_HIGH_ORDER_ACTION.npz',r=p.r,z=p.z,m_orders=np.arange(-12,14),action=signed(A0),defect=signed(D0))
print('R98 high-order 320 residual',rms(D0,p.r,vol),flush=True)
V=action(p,np.stack([E0,E1]),r,z,10,192,20,320,True,(24,384));i=incident(p,r,z);ds=i[None]+V-fields_at(p,np.stack([E0,E1]),r,z);weight=(BETA/DELTA)*(r/A)**2
E2,alpha=mix(E0,E1,ds[0,:,:,:40],ds[1,:,:,:40],weight[:40]);D2=ds[0]+alpha[:,None,None]*(ds[1]-ds[0]);V2=V[0]+alpha[:,None,None]*(V[1]-V[0]);save(OUT/'R104_R98_FINAL_26MODE.npz',p,E2,seed=seed,alpha=alpha)
Vcheck=action(p,E2[None],r[40:48],z[40:48],10,192,20,320,True,(24,384))[0];err=float(np.max(abs(Vcheck-V2[:,:,40:48])));assert err<1e-10
scores=[[rms(d[:,:,:40],r[:40]),rms(d[:,:,40:],r[40:])] for d in [ds[0],ds[1],D2]]
print('R98 split scores',scores,'linearity',err,flush=True)
np.savez_compressed(OUT/'R104_R98_80POINT_HIGH_ORDER_ACTIONS.npz',r=r,z=z,m_orders=np.arange(-12,14),V0=signed(V[0]),V1=signed(V[1]),V2=signed(V2),D0=signed(ds[0]),D1=signed(ds[1]),D2=signed(D2),fit_alpha=alpha,train_mask=np.arange(80)<40,independent_action=signed(Vcheck))
(OUT/'R104_R98_HIGH_ORDER_REPLAY.json').write_text(json.dumps({'seed':seed,'source':src.name,'volume_q':10,'azimuth':192,'surface_q':20,'surface_phi':320,'local_q':24,'local_phi':384,'320_RMS':rms(D0,p.r,vol),'80point_train_holdout_RMS':scores,'independent_action_max_difference':err,'published_320_RMS':.009148385,'published_train_holdout_RMS':[[.008121342,.006818671],[None,.004903742],[.003639879,.004043340]],'not_exact_original_points':True,'not_global_upper':True,'elapsed_seconds':time.monotonic()-t},indent=2))

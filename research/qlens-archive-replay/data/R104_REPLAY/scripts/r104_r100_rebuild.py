"""R99 and R100 algorithms on the newly executed R98 field. Never fits historical statistics.
The 7 archived source identities and random seed were not specified by the PDF; the selected alternatives are recorded.
"""
from r104_action import *
from scipy.linalg import cho_factor,cho_solve,svd
from fractions import Fraction as F
import math
sys.path[:0]=[str(R94/x) for x in ['R90_EXTENSION','R87_EXTENSION','R94_EXTENSION']]
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments,pi_iv
from r94_two_witness_exact_lite import calc
from r94_two_witness_projection import row
p=Problem(20,16); src=OUT/'R104_R98_FINAL_26MODE.npz';seed=20261225

def run_candidates():
 srcpos=load(src);c=np.load(R94/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz');g=np.load(R94/'R93_EXTENSION/R93_20x16_DYADIC_GRAM_2POW64.npz');mr=cardinal_moments(c['rcard_c'],c['rcard_x'],F(1,40),F(0),F(1),range(2,55));mz=cardinal_moments(c['zcard_c'],c['zcard_x'],F(1,200),F(-1),F(1),range(0,21));pi=pi_iv();k=F(60_000_000_000,299_792_458);k2=(k*k*pi[0]*pi[0],k*k*pi[1]*pi[1]);
 gram=np.kron(g['radial_gram_scaled'].astype(float)/2**64,g['axial_gram_scaled'].astype(float)/2**64);gram/=np.max(np.diag(gram));gram+=1e-7*np.eye(320);chol=cho_factor(gram,lower=True)
 wg=srcpos.copy();
 for s in range(2,7):
  which='R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz' if s<=3 else 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz';P=t.exact_test(t.WITNESSES[which]);H=np.stack([row(s,a,mr,mz) for a in [P,t.poly_x(P),t.poly_dy(P)]]);h=H/np.max(abs(H));old=wg[s,:2].ravel();left=np.vstack([cho_solve(chol,h[:,:320].conj().T),cho_solve(chol,h[:,320:].conj().T)]);e=old-left@np.linalg.solve(h@left,h@old);wg[s,:2]=e.reshape(2,20,16)
 save(OUT/'R104_R100_WEAK_26MODE.npz',p,wg,source_sha256=hashlib.sha256(src.read_bytes()).hexdigest())
 print('R100 three-witness field created',flush=True)
 # Exact replay of R99 and R100 first field in the same rational moments.
 records=[]
 for file,tests4 in [(src,False),(OUT/'R104_R100_WEAK_26MODE.npz',True)]:
  dat=np.load(file);rows=[];lowers=[]
  for s in range(2,7):
   which='R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz' if s<=3 else 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz';P=t.exact_test(t.WITNESSES[which]);tests=[('P',P)] if not tests4 else [('P',P),('xP',t.poly_x(P)),('dyP',t.poly_dy(P)),('x2P',t.poly_x(t.poly_x(P)))]
   for name,test in tests:
    re,im,D,lo,hi=calc(dat,mr,mz,s,test,k2);val=lo/D[1];micro=math.isqrt((val*10**12).numerator//(val*10**12).denominator);micro=max(0,micro-1);assert val>=F(micro,10**6)**2
    result={'mode':s,'witness':name,'strict_micro_lower':micro,'lower_diagnostic':math.sqrt(float(val)),'numerator_abs_upper':math.sqrt(float(hi)),'numerator_below_1e7_exact':hi<F(1,10**14),'squared_lower_exact':str(val)};rows.append(result)
    if (tests4 and name=='x2P') or not tests4:lowers.append(micro)
    print(file.name,s,name,micro,result['numerator_below_1e7_exact'],flush=True)
  ss=2*sum(x*x for x in lowers);records.append({'file':file.name,'sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'rows':rows,'signed_lower_square_microV2':ss,'strict_global_lower_microV':max(0,math.isqrt(ss)-1),'all_trained_30_conditions_pass':all(x['numerator_below_1e7_exact'] for x in rows if x['witness']!='x2P') if tests4 else None})
 (OUT/'R104_R99_R100_WEAK_EXACT.json').write_text(json.dumps(records,indent=2))
 print('R99/R100 exact replay finished',flush=True)

def seven_source():
 paths=[R94/'R93_REFINED_26MODE_20x16_SPATIAL_CANDIDATE.npz',R94/'R93_EXECUTED_26MODE_GRID_DEFECT_CORRECTION.npz',R94/'QLENS_R94_EXECUTED_26MODE_WEAK_DEFLECTION.npz',R94/'QLENS_R94_EXECUTED_TWO_WITNESS_26MODE_ARRAY.npz',BASE/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_5500_Q4_PHI96_26MODE_20x16_RECREATED.npz',OUT/'R104_R98_RAW_s6_128_physical_midpoint_volume.npz',src];fields=[]
 for a in paths:
  if 'GRID_DEFECT_CORRECTION' in a.name:
   with np.load(a) as d:fields.append(np.stack([d['corrected_'+k][12:] for k in KEY],axis=1))
  else:fields.append(load(a))
 fields=np.stack(fields);rng=np.random.default_rng(seed);r=A*np.sqrt(rng.uniform(.0001,.9999,100));z=L*(rng.uniform(.0001,.9999,100)-.5)
 v=action(p,fields,r,z,6,128,12,192);ev=fields_at(p,fields,r,z);dif=v-ev;inc=incident(p,r,z);coeff=[];pos=[];res=[]
 for m in MODES:
  G=dif[:,m,:,:55].reshape(7,-1).T;u,s,vh=svd(G,full_matrices=False);bb=-inc[m,:,:55].ravel();c=vh.conj().T@((s/(s*s+(.06*s[0])**2))*(u.conj().T@bb));coeff.append(c);pos.append(np.tensordot(c,fields[:,m],axes=1));res.append(inc[m]+np.tensordot(c,dif[:,m],axes=1))
 pos=np.array(pos);res=np.array(res);coeff=np.array(coeff);save(OUT/'R104_R100_SEVEN_SOURCE_26MODE.npz',p,pos,coefficients=coeff,seed=seed,source_names=np.array([x.name for x in paths]))
 vv=action(p,pos[None],r[55:63],z[55:63],6,128,12,192)[0];dd=inc[:,:,55:63]+vv-fields_at(p,pos[None],r[55:63],z[55:63])[0];err=float(np.max(abs(dd-res[:,:,55:63])));assert err<1e-10
 old=inc+dif[-1];scores=[[rms(d[:,:,:55],r[:55]),rms(d[:,:,55:],r[55:])] for d in [old,res]];print('7-source scores',scores,flush=True)
 np.savez_compressed(OUT/'R104_R100_100POINT_SEVEN_SOURCE.npz',r=r,z=z,m_orders=np.arange(-12,14),positive_source_action=v,positive_source_fields=ev,positive_residual=res,positive_old_residual=old,fit_coefficients=coeff,train_mask=np.arange(100)<55,independent_positive_residual=dd)
 (OUT/'R104_R100_SEVEN_SOURCE_REPLAY.json').write_text(json.dumps({'sources':[{'path':str(a.relative_to(BASE)),'sha256':hashlib.sha256(a.read_bytes()).hexdigest()} for a in paths],'seed':seed,'original_source_ids_and_seed_unavailable':True,'volume':[6,128],'surface':[12,192],'regularization':0.06,'scores':scores,'published_scores':[[.008540764,.007873866],[.003232383,.004143958]],'independent_direct_max_difference':err,'global_upper_certified':False},indent=2))
 # Independent exact signed-pair test on saved seven-source array.
 c=np.load(R94/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz');mr=cardinal_moments(c['rcard_c'],c['rcard_x'],F(1,40),F(0),F(1),range(2,55));mz=cardinal_moments(c['zcard_c'],c['zcard_x'],F(1,200),F(-1),F(1),range(0,21));pi=pi_iv();k=F(60_000_000_000,299_792_458);k2=(k*k*pi[0]*pi[0],k*k*pi[1]*pi[1]);file=OUT/'R104_R100_SEVEN_SOURCE_26MODE.npz';dat=np.load(file);rows=[]
 for s in range(2,7):
  which='R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz' if s<=3 else 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz';P=t.exact_test(t.WITNESSES[which]);re,im,D,lo,hi=calc(dat,mr,mz,s,P,k2);val=lo/D[1];micro=max(0,math.isqrt((val*10**12).numerator//(val*10**12).denominator)-1);rows.append({'m':s,'strict_micro_lower':micro,'squared_lower_exact':str(val)})
 ss=2*sum(x['strict_micro_lower']**2 for x in rows);(OUT/'R104_R100_SEVEN_SOURCE_EXACT.json').write_text(json.dumps({'source_sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'modes':rows,'signed_lower_squared_microV2':ss,'strict_global_lower_microV':max(0,math.isqrt(ss)-1)},indent=2))
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='seven':seven_source()
 else:run_candidates()

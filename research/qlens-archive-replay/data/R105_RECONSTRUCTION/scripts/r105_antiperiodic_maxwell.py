"""R105: exact-rational spectral bound for the COMPLETE outgoing Maxwell action.
A sharp radial truncation on an antiperiodic cube of side 2R is exact on D-D.
No floating Fourier quadrature is used in the norm bound. The resulting
whole-cylinder upper bounds apply to actual saved splines, not just samples.
"""
from pathlib import Path
import os,sys,math,json,csv,hashlib
os.environ['OPENBLAS_NUM_THREADS']='1'
from fractions import Fraction as F
import numpy as np
BASE=Path(__file__).resolve().parents[2];O=BASE/'R105_RECONSTRUCTION/results';O.mkdir(exist_ok=True)
sys.path.insert(0,str(BASE/'R104_REPLAY/scripts'))
from r104_gram_radiation import gram, CARD, pi_iv
# R=52 mm; domain diameter is sqrt(2600) mm <52 mm.
a=F(1,40);L=F(1,100);R=F(13,250);T=2*R;c=F(299792458);f=F(30_000_000_000);delta=F(3,100);wmax=F(50,3)
assert (2*a)**2+L**2<R**2
pi0,pi1=pi_iv();assert 3<pi0<pi1<4
kR=2*pi1*f*R/c;ratio=c/(2*f*T) # q/k=ratio*sqrt(s), s=sum of three odd squares
scale=10**15
def sqrt_iv(s):
 l=math.isqrt(s*scale*scale);return F(l,scale),F(l+1,scale)
# q >= 2k: transverse <= 2/3 and longitudinal <=2 exactly.
smax=(F(2)/ratio)**2;last=math.isqrt(smax.numerator//smax.denominator)+1
ss=sorted({i*i+j*j+l*l for i in range(1,last+1,2) for j in range(1,last+1,2) for l in range(1,last+1,2) if ratio**2*(i*i+j*j+l*l)<4})
rows=[]
for s in ss:
 x0,x1=[ratio*y for y in sqrt_iv(s)];assert x0>0
 gap=max(F(0),x0-1,1-x1)
 A=min(kR,F(2)/(1+x0))+(min(kR,F(2)/gap) if gap else kR)
 # g(q)=1/(2iq)*(I(k+q)-I(k-q)), and integrate by parts once.
 trans=min(A/(2*x0),1/x0+A/2)
 # (k^2-q^2)g(q)=e^(ikR)(cos(qR)-i(k/q)sin(qR))-1.
 long=1+max(F(1),1/x0)
 cap=max(trans,long);rows.append((s,x0,x1,trans,long,cap))
cap=max([F(2)]+[r[-1] for r in rows]);Vcap=F(math.floor(cap)+1);M0=F(34);assert M0**2>1+1/delta**2
M=M0+wmax*Vcap;assert M<F(295027,500)
# CSV retains exact intervals and rational bounds for every distinct low shell.
with (O/'R105_ANTIPERIODIC_SHELL_BOUNDS.csv').open('w') as f0:
 w=csv.writer(f0);w.writerow(['s_odd_squares','q_over_k_lower','q_over_k_upper','transverse_upper','longitudinal_upper','operator_upper']);w.writerows([[str(y) for y in r] for r in rows])
# Certified residual bound for real saved coefficient arrays. The old public
# Q-norm bound is not assigned to a different array: recompute each Gram.
card=np.load(CARD);source=BASE/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_5500_Q4_PHI96_26MODE_20x16_RECREATED.npz'
paths=[source,BASE/'R104_REPLAY/results/R104_R98_FINAL_26MODE.npz',BASE/'R104_REPLAY/results/R104_R100_WEAK_26MODE.npz',O/'R105_R100_SEVEN_DISTINCT_UNWEIGHTED.npz',O/'R105_R100_SEVEN_DISTINCT_WEIGHTED.npz']
# exact outward rounding of sqrt; no floating point decisions
S=10**12
def sqrt_upper(x):
 q=math.isqrt((x*S*S).numerator//(x*S*S).denominator)+1;y=F(q,S);assert y*y>x;return y
recs=[]
for p in paths:
 d=np.load(p);per,J=gram(d,card,3);q=sqrt_upper(4*delta**2/(1+delta**2)*J);bound=1+M*q
 recs.append({'field':p.name,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'Q_norm_upper_exact':str(q),'eta_upper_exact':str(bound),'eta_upper_V_m':float(bound)});print(p.name,'Q upper',float(q),'global eta upper',float(bound),flush=True)
# Existence of accurate exact continuous S-supported operator polynomial.
# Tail bound inherited from the independently replayed R91/R97 Bessel certificate.
Theta=F('0.000011360750');target=F(13,10**6);R0=F(recs[0]['eta_upper_exact']);gamma=(M-1)/(M+1)
def gate(n):return Theta**2+(2*gamma**n*R0)**2<target**2
lo=0;hi=5500;assert gate(hi)
while hi-lo>1:
 m=(hi+lo)//2
 if gate(m):hi=m
 else:lo=m
n=hi;assert gate(n) and not gate(n-1)
# Choose conservative extra margin for actual later approximation of the exact polynomial.
n_safe=n+100
eta_safe=sqrt_upper(Theta**2+(2*gamma**n_safe*R0)**2);assert eta_safe<target
# Handoff norm error for B, from triangle inequality. The computed polynomial
# is exact-operator defined, not an executed spatial array.
lift=(target-eta_safe)/M;assert lift>0
res={'domain_diameter_squared':str((2*a)**2+L**2),'R':str(R),'T':str(T),'odd_square_shells_checked':len(rows),'all_q_ge_2k_bound':'2','max_low_shell_upper_exact':str(cap),'max_low_shell_upper_decimal':float(cap),'max_shell_s':max(rows,key=lambda r:r[-1])[0],'certified_V_norm_upper':str(Vcap),'certified_B_norm_upper':str(M),'old_B_norm_upper':'295027/500','B_bound_reduction_percent':100*(1-float(M/F(295027,500))),'stored_array_whole_domain_upper_bounds':recs,'exact_continuous_min_degree_for_this_bound':n,'safe_continuous_degree':n_safe,'safe_continuous_eta_upper_exact':str(eta_safe),'safe_continuous_eta_upper_V_m':float(eta_safe),'normalized_L2_lift_error_budget_exact':str(lift),'normalized_L2_lift_error_budget_V_m':float(lift),'new_stored_field_certified_below_target':False,'scope':'Exact full complex operator norm and actual spline upper bounds. Exact continuous polynomial is not a saved spatial numerical array.'}
(O/'R105_ANTIPERIODIC_MAXWELL_CERTIFICATE.json').write_text(json.dumps(res,indent=2));print(json.dumps({k:v for k,v in res.items() if k!='stored_array_whole_domain_upper_bounds'},indent=2),flush=True)

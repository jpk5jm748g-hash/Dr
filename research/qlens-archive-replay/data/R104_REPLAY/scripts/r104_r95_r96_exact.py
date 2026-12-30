"""Independent exact R95 12x8 witnesses and R96 scalar coefficient replay."""
from r104_action import *
from fractions import Fraction as F
import csv,math
sys.path[:0]=[str(R94/x) for x in ['R90_EXTENSION','R87_EXTENSION','R94_EXTENSION']]
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments,pi_iv
from r94_two_witness_exact_lite import calc
# R96 integer Chebyshev replay of preserved original CSV
M=F(295027,500);sigma=(M*M-1)/2;d=(M*M+1)/(M*M-1);p,q=d.numerator,d.denominator;scale=2**112;A0,A1=1,p
path=BASE/'R95_R100_RECOVERED/R96_PRESERVED_CSV_QLENS_R96_5500_STEP_CERTIFIED_SCALAR_INTERVALS.csv';widths={};nrows=0
for row in csv.DictReader(path.open()):
 j=int(row['update_n']);assert j==nrows+2
 A2=2*p*A1-q*q*A0
 vals={'t_prev':(q*A0,A1),'t_n':(q*A1,A2),'alpha':(2*p*A1,A2),'beta':(-q*q*A0,A2),'omega':(2*q*A1*sigma.denominator,A2*sigma.numerator)}
 for k,(num,den) in vals.items():
  lo=int(row[k+'_low_2pow112']);hi=int(row[k+'_high_2pow112']);assert lo*den<=num*scale<=hi*den,(j,k)
  widths[k]=max(widths.get(k,0),hi-lo)
 A0,A1=A1,A2;nrows+=1
assert nrows==5499
(OUT/'R104_R96_SCALAR_EXACT_REPLAY.json').write_text(json.dumps({'rows':nrows,'all_intervals_exact_cross_multiplication_pass':True,'max_widths_2pow_minus112':widths,'input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'continuous_actions_executed':False},indent=2));print('R96 scalar PASS',widths,flush=True)
# Exact 12x8 weak thresholds
pr=Problem(12,8);datpath=BASE/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_5500_Q4_PHI96_26MODE_12x8_RECREATED.npz';dat=np.load(datpath);assert np.array_equal(pr.rn,dat['radius_nodes_m']);assert np.array_equal(pr.zn,dat['z_nodes_m'])
mr=cardinal_moments(pr.rcard.c,pr.rcard.x,F(1,40),F(0),F(1),range(2,55));mz=cardinal_moments(pr.zcard.c,pr.zcard.x,F(1,200),F(-1),F(1),range(0,21));pi=pi_iv();kp=F(60_000_000_000,299_792_458);k2=(kp**2*pi[0]**2,kp**2*pi[1]**2)
rows=[]
for s,b in zip(range(2,7),[753,385,257,166,64]):
 which='R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz' if s<=3 else 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz';P=t.exact_test(t.WITNESSES[which]);re,im,D,slo,sup=calc(dat,mr,mz,s,P,k2);ok=slo>F(b,10**6)**2*D[1];rows.append({'m':s,'published_microV_threshold':b,'threshold_pass':ok,'actual_lower_diagnostic':math.sqrt(float(slo/D[1]))});print('R95 12x8',rows[-1],flush=True)
assert all(np.array_equal(dat[k][12-s],sign*dat[k][12+s]) for s in range(1,13) for k,sign in [('E_r',-1),('E_phi',1),('E_z',-1)])
ss=2*sum(r['published_microV_threshold']**2 for r in rows);allok=all(r['threshold_pass'] for r in rows);assert ss>1274**2
(OUT/'R104_R95_12x8_EXACT_WITNESSES.json').write_text(json.dumps({'source_sha256':hashlib.sha256(datpath.read_bytes()).hexdigest(),'rows':rows,'all_published_thresholds_pass':allok,'sum_of_squared_thresholds_microV2':ss,'strict_lower_1274microV_pass':allok and ss>1274**2},indent=2))

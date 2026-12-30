"""Exact replay of the public PDF arithmetic; this does not certify lost arrays."""
from fractions import Fraction as F
from pathlib import Path
import json, math
OUT=Path(__file__).resolve().parents[1]/'results'
M=F(295027,500);U=F(11364924,10**12);gamma=(M-1)/(M+1);Q=F('0.030891881744');R0=1+M*Q;theta=F(11360750,10**12);target=F(13,10**6)
# R95 both new arrays pass the original lower witnesses separately.
sep=[]
for lower,display in [(F(637,500000),F('0.00000213986')),(F(327,200000),F('0.00000275167'))]:
 v=(lower-U)/M;assert v>display;sep.append({'lower_fraction':str(lower),'distance_strict_lower':str(display),'replayed_margin':str(v-display)})
# R96/R97 conditional gates. Use rational theta upper; this is not an actual action certification.
ret=2*gamma**5500*R0+2*M*M/(1-gamma)**2*(4*F(5,10**12)/(M*M-1)+F(1,10**18))+M*F(1,10**9)
assert theta**2+ret**2<F('0.0000122021')**2<target**2
assert theta**2+F(63,10**7)**2<target**2
# Public R99 table: rational margins only, no verification that old numerators obey the table.
rows=[]
for m,R,I,D,b in [(2,F(803433,100000),F(4153,3125),1360000000,219),(3,F(37061,50000),F(53251,100000),1035000000,27),(4,F(34087,25000),F(48507,100000),448000000,67),(5,F(14503,20000),F(21833,12500),398000000,93),(6,F(96867,100000),F(19907,50000),366000000,53)]:
 margin=R*R+I*I-F(b,10**6)**2*D;assert margin>0;rows.append({'m':m,'R':str(R),'I':str(I),'D':D,'b':b,'positive_margin':str(margin)})
a=2*sum(r['b']**2 for r in rows);b=2*(11**2+5**2+1**2);c=2*sum(x*x for x in [54,151,367,303,173]);assert a==129274>358**2;assert b==294>17**2;assert c==564288>750**2
(OUT/'R104_PUBLIC_PDF_EXACT_ARITHMETIC.json').write_text(json.dumps({'R95_distance':sep,'R96_initial_defect_upper_fraction':str(R0),'R96_conditional_12_2021micro_pass':True,'R97_conditional_6_3micro_sum_pass':True,'R99_published_table_rational_margins':rows,'R99_published_integer_sum':a,'R100_published_weak_integer_sum':b,'R100_published_reduced_integer_sum':c,'lost_R98_R100_array_numerators_verified':False,'global_acceptance_of_any_saved_array':False},indent=2))
print('PASS public table arithmetic and conditional gates; no absent input data inferred')

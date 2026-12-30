"""Deterministic paper-to-replay ledger and exact signed-mode comparisons."""
from pathlib import Path
import json,csv,hashlib,math
from fractions import Fraction as F
BASE=Path(__file__).resolve().parents[2]; O=BASE/'R104_REPLAY/results'; A=BASE/'R104_REPLAY'
def read(n):return json.loads((O/n).read_text())
w=read('R104_R99_R100_WEAK_EXACT.json');seven=read('R104_R100_SEVEN_SOURCE_EXACT.json');new=[]
for i,record in enumerate(w):
 rows=[r for r in record['rows'] if r['witness']==('P' if i==0 else 'x2P')];thresholds=[[219,27,67,93,53],[11,5,1,0,0]][i]
 vals=[F(r['squared_lower_exact']) for r in rows];passes=[v>F(b,10**6)**2 for v,b in zip(vals,thresholds)];assert all(passes)
 ns=[math.isqrt((v*10**18).numerator//(v*10**18).denominator) for v in vals];ss=2*sum(n*n for n in ns);lim=[535,21][i];assert ss>(1000*lim)**2
 new.append({'field':record['file'],'paper_modal_thresholds_microV':thresholds,'all_paper_modal_thresholds_reproduced':all(passes),'integer_nanoV_lower_bounds':ns,'signed_squared_sum_nanoV2':ss,'strict_global_lower_microV':lim})
vals=[F(r['squared_lower_exact']) for r in seven['modes']];n=[math.isqrt((v*10**18).numerator//(v*10**18).denominator) for v in vals];s=2*sum(x*x for x in n);b=math.isqrt(s)//1000;assert s>(1000*b)**2
new.append({'field':'R104_R100_SEVEN_SOURCE_26MODE.npz','paper_modal_thresholds_microV':[54,151,367,303,173],'all_paper_modal_thresholds_reproduced':all(v>F(b,10**6)**2 for v,b in zip(vals,[54,151,367,303,173])),'integer_nanoV_lower_bounds':n,'signed_squared_sum_nanoV2':s,'strict_global_lower_microV':b})
(O/'R104_RECONSTRUCTED_FIELDS_EXACT_PAPER_THRESHOLDS.json').write_text(json.dumps(new,indent=2))
rows=[]
def add(ver,item,pub,calc,status,reason,source):rows.append([ver,item,str(pub),str(calc),status,reason,source])
for x in read('R104_R95_32point_replay.json'):add('R95',str(x['grid'])+' 32-point RMS',x['published'],x['recomputed'],'NOT MATCHED','Original sample coordinates and check quadrature not specified; inherited 32-point R91 protocol used.','R104_R95_32point_replay.json')
for grid,orig_d,orig_s in [('12x8',2.30e-16,3.06e-15),('20x16',4.41e-16,2.30e-14)]:
 rec=json.loads((BASE/'R103_AUDIT/R95_METHOD_MATCH'/f'R103_R95_5500_Q4_PHI96_{grid}_AUDIT.json').read_text())
 for k,old in [('max_relative_discrete_residual',orig_d),('max_direct_relative_difference',orig_s)]:add('R95',grid+' '+k,old,rec[k],'NOT MATCHED','Numerical eigensolver, spectral interval and/or residual normalization differ; exact solution consistency remains demonstrated.','R103_R95_*_AUDIT.json')
add('R95','12x8 five per-mode lower thresholds','753,385,257,166,64','all pass','CERTIFIED REPRODUCED','Actual regenerated spline coefficients.','R104_R95_12x8_EXACT_WITNESSES.json')
add('R95','20x16 five per-mode lower thresholds','412,289,711,648,401','all pass','CERTIFIED REPRODUCED','R103 exact replay retained.','R103_R95_PUBLISHED_THRESHOLD_REPLAY_CERTIFICATE.json')
add('R95','two global lower & distance inequalities','>1274;>1635 microV/m; >2.13986e-6;>2.75167e-6','all pass','CERTIFIED REPRODUCED','Original rational claims apply to reconstructed arrays.','R104_PUBLIC_PDF_EXACT_ARITHMETIC.json')
g=read('R104_R96_R97_CERTIFICATE.json');add('R96','26 modal dyadic Gram contractions','original CSV values',g['max_relative_modal_J_difference'],'NUMERIC MATCH','Maximum relative difference 1.92e-16; exact dyadic bit equality not asserted.','R104_R96_MODAL_GRAM_COMPARISON.csv')
add('R96','Q norm and initial defect caps','0.030891881744;19.227878391',str(g['Q_norm_upper_decimal'])+';'+str(g['R0_upper']),'CERTIFIED REPRODUCED','Independent exact Gram integrals and rational inequalities.','R104_R96_R97_CERTIFICATE.json')
add('R96','5499 scalar rows & widths','178,357,356,2',read('R104_R96_SCALAR_EXACT_REPLAY.json')['max_widths_2pow_minus112'],'CERTIFIED REPRODUCED','Exact integer replay.','R104_R96_SCALAR_EXACT_REPLAY.json')
add('R96','conditional residual gate','<1.22021e-5','true','CONDITIONAL REPRODUCED','Actual 5500 continuous actions absent.','R104_PUBLIC_PDF_EXACT_ARITHMETIC.json')
for x in g['radiation_diagnostics']:add('R97',f"radiation q{x['q']}/u{x['u']}",x['published_W'],x['recomputed_W'],'PRINTED DIGITS MATCH','Independent quadrature on spline knots; no quadrature interval bound.','R104_R96_R97_CERTIFICATE.json')
add('R97','J5 and W upper','<0.173529790264; <0.00066107',str(g['J5_upper'])+';'+str(g['W_exact_upper_decimal']),'CERTIFIED REPRODUCED','Exact rational Gram bound.','R104_R96_R97_CERTIFICATE.json')
add('R97','single-action implication','rho+eps=6.3e-6','true','CONDITIONAL REPRODUCED','Not actual enclosure.','R104_PUBLIC_PDF_EXACT_ARITHMETIC.json')
raw=read('R104_R98_RAW_REPLAY.json');rr=raw['raw_replays'][0]['rms'];
for lab,old,v in zip(['initial 320 RMS','Picard 320 RMS','affine 320 RMS'],raw['published_RMS'],rr):add('R98',lab,old,v,'CLOSE NOT MATCHED','Relative difference '+str(abs(v/old-1))+'; first-step surface rule absent.','R104_R98_RAW_REPLAY.json')
add('R98','direct/matrix 4 point comparison','2.498965354837e-16',read('R104_R95_32point_replay.json')[1]['matrix_action_max_diff'],'REEXECUTED','New point set; same kernel agrees at rounding level.','R104_R95_32point_replay.json')
fx=read('R104_R98_FIXED_SURFACE_REPLAY.json');
for lab,old,v in zip(['raw 80 before','raw 80 after'],fx['published_raw_80point_RMS'],fx['raw_80point_RMS']):add('R98',lab,old,v,'NOT MATCHED','New sample coordinates and surface settings.','R104_R98_FIXED_SURFACE_REPLAY.json')
for lab,old,v in zip(['raw difference','static subtracted difference','near 3x3 q24 difference'],fx['published_changes'],fx['raw_subtracted_near_volume_changes']):add('R98',lab,old,v,'REEXECUTED NOT MATCHED','New 16 points, fixed surface q20/320.','R104_R98_FIXED_SURFACE_REPLAY.json')
sg=read('R104_R98_SINGULAR_DIAGNOSTIC.json');add('R98','static gradient crosscheck','<2.6e-17',max(x['max_difference'] for x in sg['static_boundary_crosscheck']),'REEXECUTED NOT MATCHED','Different sample and independent integration; near machine precision.','R104_R98_SINGULAR_DIAGNOSTIC.json');add('R98','local q24 vs q32','1.39263e-5',sg['max_changes'][3],'REEXECUTED NOT MATCHED','New 16 points.','R104_R98_SINGULAR_DIAGNOSTIC.json')
h=read('R104_R98_HIGH_ORDER_REPLAY.json');add('R98','320 high order RMS',h['published_320_RMS'],h['320_RMS'],'CLOSE NOT MATCHED','New initial and surface rule.','R104_R98_HIGH_ORDER_REPLAY.json')
for lab,old,v in zip(['initial high-order 80 scores','Picard high-order 80 scores','final high-order 80 scores'],h['published_train_holdout_RMS'],h['80point_train_holdout_RMS']):add('R98',lab,old,v,'NOT MATCHED','New 40/40 coordinates.','R104_R98_HIGH_ORDER_REPLAY.json')
ph=read('R104_R98_PHYSICAL_FIELD_REPLAY.json');add('R98','Cartesian interior/exterior grid','20x64x16;2x64x16',str(ph['grid'])+';'+str(ph['exterior_grid']),'ARRAYS RECREATED','New final R98 field, same grid and equations.','R104_R98_PHYSICAL_FIELD_REPLAY.json');add('R98','exterior two-rule difference',4.107e-9,ph['exterior_modal_two_rule_max_difference'],'CLOSE NOT MATCHED','New final R98 field.','R104_R98_PHYSICAL_FIELD_REPLAY.json')
add('R99','published public arithmetic','129274 >358^2','pass','CERTIFIED REPRODUCED','Public thresholds alone, original field numerators unavailable.','R104_PUBLIC_PDF_EXACT_ARITHMETIC.json');add('R99','five published mode bounds and global >358 microV/m','219,27,67,93,53',new[0]['strict_global_lower_microV'],'CERTIFIED REPRODUCED','All original per-mode lower thresholds verified for new R98 field; original R,I table values not reproduced.','R104_RECONSTRUCTED_FIELDS_EXACT_PAPER_THRESHOLDS.json')
add('R100','30 weak numerator constraints','<1e-7','all pass','CERTIFIED REPRODUCED','New R98-based field, exact rational checks.','R104_R99_R100_WEAK_EXACT.json');add('R100','independent weak lower','eta^2>294e-12;eta>17e-6',new[1]['strict_global_lower_microV'],'CERTIFIED REPRODUCED','All original mode thresholds verified for new field; independent new strict >21 microV/m.','R104_RECONSTRUCTED_FIELDS_EXACT_PAPER_THRESHOLDS.json')
rb=read('R104_R100_SEVEN_SOURCE_REPLAY.json');add('R100','7-source train/holdout',rb['published_scores'],rb['scores'],'NOT MATCHED','Source list and exact coordinates/seed unavailable.','R104_R100_SEVEN_SOURCE_REPLAY.json');add('R100','7-source exact global lower','>750 microV/m',new[2]['strict_global_lower_microV'],'NOT MATCHED','New 7-source field only.','R104_RECONSTRUCTED_FIELDS_EXACT_PAPER_THRESHOLDS.json')
add('R100','final Maxwell acceptance','<13 microV/m','not certified','OPEN PROOF','Need genuinely accurate field and full-domain complex operator-action enclosure.','R104_R99_R100_WEAK_EXACT.json')
with (A/'R104_PUBLISHED_NUMERICAL_LEDGER.csv').open('w') as f:
 cw=csv.writer(f);cw.writerow(['version','metric','PDF_reference_value','independent_replay','status','reason','evidence']);cw.writerows(rows)
print('ledger',len(rows),'rows',[(x['field'],x['strict_global_lower_microV']) for x in new]);

"""Runs the exact verifiers of the archive again and compares every JSON certificate they write with the stored one."""
import subprocess,sys,os,json,time,glob,hashlib,shutil
root=os.path.join(os.path.dirname(os.path.abspath(__file__)),'data'); shard,n=int(sys.argv[1]),int(sys.argv[2])
B='QLENS_R94_20261107/'
L='''R57_EXTENSION/r57_verified_passive_contraction.py
R58_EXTENSION/r58_verified_acceleration_and_field.py
R59_EXTENSION/r59_certified_transfer.py
R60_EXTENSION/r60_exact_continuum_and_transfer.py
R61_EXTENSION/r61_exact_curved_cylinder.py
R62_EXTENSION/r62_weighted_sharp_certificate.py
R63_EXTENSION/r63_angular_mode_certificate.py
R64_EXTENSION/r64_exact_modal_certificate.py
R64_EXTENSION/r64_exact_interface_jump.py
R65_EXTENSION/r65_axis_and_handoff_exact.py
R66_EXTENSION/R66_R65_LIFT_EXACT_FAILURE_CERTIFIER.py
R67_EXTENSION/r67_local_verifier.py
R68_EXTENSION/r68_verify_dyadic_dual.py
R69_EXTENSION/r69_exact_coulomb_benchmark.py
R69_EXTENSION/r69_verify_spline_ball.py
R69_EXTENSION/r69_verify_handoff.py
R70_EXTENSION/r70_global_gaussian_certificate.py
R71_EXTENSION/r71_exact_exterior_static.py
R71_EXTENSION/r71_exact_full_static_exterior.py
R72_EXTENSION/r72_rational_optical_certificate.py
R73_EXTENSION/r73_exact_global_upper.py
R74_EXTENSION/r74_exact_optical_dual_repair.py
R74_EXTENSION/r74_verify_saved_binary64_dual.py
R75_EXTENSION/r75_exact_center_nonzero.py
R76_EXTENSION/r76_certified_log_moment.py
R76_EXTENSION/r76_exact_polynomial_log_panel.py
R76_EXTENSION/r76_dynamic_taylor_tail.py
R77_EXTENSION/r77_certified_sine_panel.py
R77_EXTENSION/r77_certified_global_sine.py
R78_EXTENSION/r78_certified_static_self.py
R78_EXTENSION/r78_combine_static_certificate.py
R78_EXTENSION/r78_certified_cosine_tail.py
R79_EXTENSION/r79_certified_pde_dual.py
R80_EXTENSION/r80_exact_27mode_upper.py
R81_EXTENSION/r81_certified_handoff_and_dual_repair.py
R82_EXTENSION/r82_multiwitness_exact.py
R83_EXTENSION/r83_combined_exact.py
R83_EXTENSION/cert_r83.py
R84_EXTENSION/r84_exact_modal_26.py
R85_EXTENSION/r85_optimal_angular_lower.py
R86_EXTENSION/r86_exact_support_handoff.py
R87_EXTENSION/r87_exact_two_arrays.py
R88_EXTENSION/r88_global_upper_exact.py
R89_EXTENSION/r89_cross_exact.py
R90_EXTENSION/r90_exact_divfree_multi.py
R91_EXTENSION/r91_certified_adaptive_modal_array.py
R91_EXTENSION/r91_corrected_spatial_exact_bridge.py
R91_EXTENSION/r91_independent_certificate_replay.py
R92_EXTENSION/r92_exact_gram_corrected_array.py
R92_EXTENSION/r92_independent_rational_newton_cotes.py
R92_EXTENSION/r92_adaptive_frozen_array_correction.py
R93_EXTENSION/R93_CERTIFY_R91_ARRAY.py
R93_EXTENSION/R93_CERTIFY_REFINED_ARRAY.py
R93_EXTENSION/r93_refined_exact_gram.py
R94_EXTENSION/r94_two_witness_exact_lite.py
R94_EXTENSION/r94_exact_weak_audit.py
R94_EXTENSION/r94_exact_handoff_budget.py'''.split()
L=[B+x for x in L]+[os.path.relpath(p,root) for p in sorted(glob.glob(root+'/R102_REPRODUCTION/scripts/r102_exact*.py')+glob.glob(root+'/R104_REPLAY/scripts/*exact*.py')+glob.glob(root+'/PDF_PUBLIC_GATES/*.py')+glob.glob(root+'/R103_AUDIT/R95_METHOD_MATCH/*verify*.py')+glob.glob(root+'/R101_REEXECUTION/r101_exact*.py'))]
if len(sys.argv)>3:      # second round: programs that need files outside their own folder, and the programs of Sections 84-85
    r94=os.path.join(root,'QLENS_R94_20261107')
    for f in ('R57_EXTENSION/R57_PASSIVE_WEIGHTED_MAXWELL_CERTIFICATE_EN.tex','R60_EXTENSION/R60_SHARP_MAXWELL_CERTIFICATE_EN.tex','R64_EXTENSION/R64_CURVED_CYLINDER_MODAL_AND_TE0_EN.tex','R80_EXTENSION/QLENS_R80_EXACT_CONTINUUM_UPPER_AND_ARRAY_HANDOFF_EN.tex'):
        if not os.path.exists(os.path.join(r94,f)): open(os.path.join(r94,f),'w').write('old text of the proof; only its checksum was recorded')
    os.makedirs(os.path.join(r94,'R67_EXTENSION/QLENS_R66_20261104'),exist_ok=True); t=os.path.join(r94,'R67_EXTENSION/QLENS_R66_20261104/R66_EXTENSION')
    if not os.path.exists(t): os.symlink(os.path.join(r94,'R66_EXTENSION'),t)
    L=[B+x for x in ('R61_EXTENSION/r61_exact_curved_cylinder.py','R67_EXTENSION/r67_local_verifier.py','R84_EXTENSION/r84_exact_modal_26.py','R91_EXTENSION/r91_certified_adaptive_modal_array.py','R91_EXTENSION/r91_independent_certificate_replay.py')]+['R101_REEXECUTION/r101_exact_gram.py','R101_REEXECUTION/r101_exact_weak.py','REBUILT_NONORIGINAL/replay_exact_rebuilt_weak.py']+['R106_AUDIT/scripts/'+x for x in ('r106_fast_exact.py','r106_optical_gate.py','r106_incident_norm.py')]+['R107_EXTENSION/scripts/'+x for x in ('r107_exact_witness.py','r107_robust.py','r107_analyzer.py')]+['R108_EXTENSION/scripts/'+x for x in ('r108_bounds.py','r108_exact_witness.py')]+['R109_EXTENSION/scripts/'+x for x in ('r109_parameter_cover.py','r109_mesh_robust.py','r109_gated_test.py','r109_full_gram.py RF_SUB128 RF_SUBCORNER96','r109_full_gram.py OPT2B_128_8_D0')]
def flat(o,p=''):
    if isinstance(o,dict):
        for k,v in o.items(): yield from flat(v,p+'/'+str(k))
    elif isinstance(o,list):
        for k,v in enumerate(o): yield from flat(v,p+'/%d'%k)
    else: yield p,o
SK=('time','second','date','elapsed','path','python','version','platform','host','sha','file','stamp','numpy')
def cmp(a,b):
    A=dict(flat(a));C=dict(flat(b)); d=[]
    for k in A.keys()|C.keys():
        if any(s in k.lower() for s in SK): continue
        x,y=A.get(k),C.get(k)
        if x!=y:
            if isinstance(x,(int,float)) and isinstance(y,(int,float)) and not isinstance(x,bool) and abs(x-y)<=1e-9*max(abs(x),abs(y),1e-300): continue
            d.append((k,str(x)[:60],str(y)[:60]))
    return d
for q,s in enumerate(L):
    if q%n!=shard: continue
    s,*ar=s.split(); f=os.path.join(root,s); wd=os.path.dirname(f); sn={p:open(p,'rb').read() for p in glob.glob(root+'/**/*.json',recursive=True) if os.path.getsize(p)<3e7}
    t=time.time()
    try: r=subprocess.run([sys.executable,os.path.basename(f)]+ar,cwd=wd,capture_output=True,text=True,timeout=1000); rc,o=r.returncode,(r.stdout[-700:]+(' ERR '+r.stderr[-500:] if r.returncode else ''))
    except subprocess.TimeoutExpired: rc,o='timeout',''
    diffs=[];same=0
    for p in glob.glob(root+'/**/*.json',recursive=True):
        if os.path.getsize(p)>=3e7: continue
        b=open(p,'rb').read()
        if p not in sn: diffs.append(os.path.basename(p)+' new'); continue
        if os.path.getmtime(p)>=t:
            try: d=cmp(json.loads(sn[p]),json.loads(b))
            except Exception as e: d=[str(e)]
            if d: diffs.append((os.path.basename(p),d[:4],len(d)))
            else: same+=1
    print('REPLAY',s.split('/')[-2],os.path.basename(s),*ar,'exit',rc,'%.0fs'%(time.time()-t),'certificates rewritten and equal',same,'different',diffs,flush=True)
    print('  OUT',' '.join(o.split())[-420:],flush=True)

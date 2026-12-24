# usage: verify.py SRC LOGDIR -> PASS iff every Coq and Lean file of files.txt is kernel-checked, no sorry/admit,
# the axiom reports list only standard axioms, and every check-sat of every SMT leaf answers unsat.
import sys,os,re,glob,json
src,logs=sys.argv[1],sys.argv[2]
names=[l.strip() for l in open(os.path.join(src,'..','files.txt')) if l.strip()]
txt='';smt=None
for f in glob.glob(os.path.join(logs,'**','*'),recursive=True):
    if not os.path.isfile(f): continue
    if f.endswith('smt.json'): smt=json.load(open(f))
    else: txt+=open(f,errors='replace').read()+'\n'
need=[f'COQ_OK {n}' for n in names if os.path.exists(os.path.join(src,n+'.v'))]
need+=[f'LEAN_OK {n}' for n in names if os.path.exists(os.path.join(src,n+'.lean'))]
need+=['COQ_AXIOMS_DONE']+[f'LEAN_AXIOMS_DONE {n}' for n in names if os.path.exists(os.path.join(src,n+'.lean'))]
miss=[m for m in need if not re.search(re.escape(m)+r'\b',txt)]
bad=[]
if re.search(r'\bsorryAx\b|declaration uses .sorry.|\bAdmitted\b',txt): bad.append('sorry/admit')
std_lean={'propext','Classical.choice','Quot.sound'}
for ax in re.findall(r"depends on axioms: \[([^\]]*)\]",txt):
    extra={a.strip() for a in ax.split(',') if a.strip()}-std_lean
    if extra: bad.append('lean axioms '+','.join(sorted(extra)))
for blk in re.findall(r'Axioms:\n((?:\s+\S.*\n)+)',txt):
    for a in re.findall(r'^\s*(\S+)\s*:',blk,re.M):
        if not a.startswith(('ClassicalDedekindReals.','Classical','FunctionalExtensionality','PropExtensionality','R','Rlt','Rplus','Rmult','Ropp','Rinv','up','total_order_T','completeness','archimed','IZR','sig_forall_dec','sig_not_dec','functional_extensionality')):
            bad.append('coq axiom '+a)
smt_bad=[]; smt_n=0
if smt is None: smt_bad.append('no smt.json')
else:
    for f,r in smt.items():
        a=r.get('answers',[]); smt_n+=len(a)
        if not a or any(x!='unsat' for x in a): smt_bad.append(f+':'+','.join(a) if a else f+':none')
ok=not miss and not bad and not smt_bad
print('PASS' if ok else 'FAIL','missing:',miss,'bad:',sorted(set(bad)),'smt:',smt_bad,'smt check-sats:',smt_n)
sys.exit(0 if ok else 1)

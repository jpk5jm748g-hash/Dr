# usage: verify_fix.py SRC FIXSRC LOGDIR FIXLOGDIR
# The archived R11.lean leaf path_two does not elaborate under Mathlib v4.19.0 (field_simp leaves `True ∨ s+r=0`).
# FIXSRC/R11.lean replaces only that tactic proof. PASS iff (1) every theorem statement of the fixed file is
# character-identical to the archived one, (2) the fixed file is kernel-checked with only standard axioms and
# no sorry, (3) the main verify fails on nothing except the archived R11 Lean items.
import sys,os,re,glob,subprocess
src,fsrc,logs,flogs=sys.argv[1:5]
def stmts(p):
    t=open(p).read(); out=[]
    for m in re.finditer(r"(theorem|lemma)\s+([A-Za-z0-9_'.]+)(.*?):=",t,re.S): out.append((m.group(2),' '.join(m.group(3).split())))
    return out
A=stmts(os.path.join(src,'R11.lean')); B=stmts(os.path.join(fsrc,'R11.lean'))
same=A==B and len(A)>0
txt=''
for f in glob.glob(os.path.join(flogs,'**','*'),recursive=True):
    if os.path.isfile(f): txt+=open(f,errors='replace').read()+'\n'
okfix=bool(re.search(r'LEAN_OK R11\b',txt)) and bool(re.search(r'LEAN_AXIOMS_DONE R11\b',txt)) and not re.search(r'\bsorryAx\b|declaration uses .sorry.',txt)
extra=set()
for ax in re.findall(r"depends on axioms: \[([^\]]*)\]",txt): extra|={a.strip() for a in ax.split(',') if a.strip()}-{'propext','Classical.choice','Quot.sound'}
okfix=okfix and not extra
r=subprocess.run([sys.executable,os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify.py'),src,logs],capture_output=True,text=True).stdout.strip()
print('main verify:',r)
m=re.search(r"missing: (\[.*?\]) bad: (\[.*?\]) smt: (\[.*?\])",r)
miss,bad,smt=[eval(x) for x in m.groups()] if m else (['?'],['?'],['?'])
only_r11=all(x in ('LEAN_OK R11','LEAN_AXIOMS_DONE R11') for x in miss) and set(bad)<= {'sorry/admit','lean axioms sorryAx'} and smt==[]
# sorry in the main logs must come from R11 only
main=''.join(open(f,errors='replace').read() for f in glob.glob(os.path.join(logs,'**','lean_axioms.txt'),recursive=True))
sorry_names=re.findall(r"'([^']+)' depends on axioms: \[[^\]]*sorryAx",main)
only_r11=only_r11 and all(n.startswith('AMSR11.') for n in sorry_names)
print('statements identical:',same,len(A),'| fixed R11 kernel-checked, standard axioms only:',okfix,'| main failures only archived R11:',only_r11,sorry_names)
ok=r.startswith('PASS') or (same and okfix and only_r11)
print('PASS (with R11 tactic repair)' if ok and not r.startswith('PASS') else ('PASS' if ok else 'FAIL'))
sys.exit(0 if ok else 1)

# usage: run_smt.py SRC OUT ; runs every *.smt2 leaf with z3 (per-file timeout 60 s) and records each check-sat answer
import sys,os,glob,subprocess,json
src,out=sys.argv[1],sys.argv[2]; res={}
for f in sorted(glob.glob(os.path.join(src,'*.smt2'))):
    try:
        r=subprocess.run(['z3','-T:60',f],capture_output=True,text=True,timeout=90)
        ans=[l.strip() for l in r.stdout.splitlines() if l.strip() in ('sat','unsat','unknown')]
        res[os.path.basename(f)]=dict(answers=ans,stderr=r.stderr[-500:],raw=r.stdout[-2000:])
    except subprocess.TimeoutExpired:
        res[os.path.basename(f)]=dict(answers=['timeout'])
    print(os.path.basename(f),res[os.path.basename(f)]['answers'].count('unsat'),'unsat of',len(res[os.path.basename(f)]['answers']),flush=True)
json.dump(res,open(os.path.join(out,'smt.json'),'w'),indent=1)

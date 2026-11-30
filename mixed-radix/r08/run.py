#!/usr/bin/env python3
"""R08 exact-original external validation, with independent status checks."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import Counter
import sys, json, subprocess, hashlib, shutil, time, os
root=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(root/'hardware/alu'))
from r04_external import emit
A=root/'hardware/alu'
old=json.loads((A/'r04_clock_results.json').read_text())['results']
index={r['top']:r for r in old}
jobs=[(r,A/(r['top']+'.v')) for r in old]
jobs += [({**index[r['source']],'top':r['top']},root/'r05'/(r['top']+'.v')) for r in json.loads((root/'r05/mapping_results.json').read_text())['results']]
assert len(jobs)==25
models=root/'r05/lut_models.v'
def run(cmd,d,log,timeout=240):
    start=time.monotonic()
    with (d/log).open('w') as f:
        try:
            p=subprocess.run(list(map(str,cmd)),cwd=d,stdout=f,stderr=subprocess.STDOUT,timeout=timeout)
            rc=p.returncode
        except subprocess.TimeoutExpired: rc=124
        except Exception as e: f.write(repr(e));rc=125
    return {'rc':rc,'seconds':round(time.monotonic()-start,3),'log':str((d/log).relative_to(out))}
def save(d,rec):
    (d/'result.json').write_text(json.dumps(rec,indent=2))
    print('R08_RESULT '+json.dumps(rec,separators=(',',':')),flush=True)
def rtl(row,source):
    top=row['top'];d=out/top;d.mkdir(exist_ok=True)
    info=emit(row,d);info['rtl_sha256']=hashlib.sha256(source.read_bytes()).hexdigest()
    # This source is bound by JOB_SHA256SUMS, checked before any execution.
    rec={'kind':'rtl','top':top,**info}
    rec['compile']=run(['iverilog','-g2012','-s','tb','-o','rtl_sim',models,source,d/'tb.v'],d,'rtl_compile.log',180)
    if rec['compile']['rc']==0:
        rec['sim']=run(['vvp','rtl_sim'],d,'rtl_sim.log',420)
        target=f"PASS {info['edges']} edges {info['transactions']} transactions"
        rec['pass']=rec['sim']['rc']==0 and target in (d/'rtl_sim.log').read_text()
    else:rec['pass']=False
    save(d,rec);return rec
def target(row,source):
    top=row['top'];d=out/('target_'+top);d.mkdir(exist_ok=True)
    info=emit(row,d);rec={'kind':'target','top':top,**info,'rtl_sha256':hashlib.sha256(source.read_bytes()).hexdigest()}
    cmd=f'read_verilog "{models}" "{source}"; synth_ice40 -top {top} -json synth.json; check -assert; stat; write_verilog -noattr -noexpr synth.v'
    rec['synth']=run(['yosys','-p',cmd],d,'synth.log',180)
    if rec['synth']['rc']==0:
        j=json.loads((d/'synth.json').read_text());rec['cells']=dict(Counter(c['type'] for c in j['modules'][top]['cells'].values()))
        lib=Path('/usr/share/yosys/ice40/cells_sim.v')
        rec['gate_compile']=run(['iverilog','-g2012','-s','tb','-o','gate_sim',lib,d/'synth.v',d/'tb.v'],d,'gate_compile.log',180)
        if rec['gate_compile']['rc']==0:
            rec['gate_sim']=run(['vvp','gate_sim'],d,'gate_sim.log',420)
            rec['gate_pass']=rec['gate_sim']['rc']==0 and f"PASS {info['edges']} edges {info['transactions']} transactions" in (d/'gate_sim.log').read_text()
        rec['route']=run(['nextpnr-ice40','--hx8k','--package','ct256','--json','synth.json','--asc','routed.asc','--freq','12','--seed','1','--report','route_report.json','--pcf-allow-unconstrained','--write','placed.json'],d,'route.log',180)
        if rec['route']['rc']==0:
            q=json.loads((d/'route_report.json').read_text());rec['fmax']=q.get('fmax',{});rec['utilization']=q.get('utilization',{})
            rec['icetime']=run(['icetime','-d','hx8k','-t','-c','12','routed.asc'],d,'icetime.log',90)
            rec['icepack']=run(['icepack','routed.asc','routed.bin'],d,'icepack.log',90)
            if rec['icepack']['rc']==0:
                rec['unpack']=run(['iceunpack','routed.bin','unpack.asc'],d,'unpack.log',90)
                if rec['unpack']['rc']==0:
                    rec['repack']=run(['icepack','unpack.asc','repack.bin'],d,'repack.log',90)
                    if rec['repack']['rc']==0:
                        rec['roundtrip']=(d/'routed.bin').read_bytes()==(d/'repack.bin').read_bytes()
                        rec['bitstream_sha256']=hashlib.sha256((d/'routed.bin').read_bytes()).hexdigest()
    rec['pass']=bool(rec.get('gate_pass') and rec.get('route',{}).get('rc')==0 and rec.get('icetime',{}).get('rc')==0 and rec.get('roundtrip'))
    save(d,rec);return rec
def smt(m):
    d=out/('smt_'+m.stem);d.mkdir(exist_ok=True)
    r=run(['z3',m],d,'z3.log',120)
    status=(d/'z3.log').read_text().strip()
    rec={'kind':'smt','top':m.stem,'sha256':hashlib.sha256(m.read_bytes()).hexdigest(),'status':status,'run':r,'pass':r['rc']==0 and status==('sat' if m.name=='positive_control.smt2' else 'unsat')}
    save(d,rec);return rec
mode=sys.argv[3]
if mode=='smt':work=[(smt,(m,)) for m in sorted((root/'r06/miters').glob('*.smt2'))+[root/'r06/positive_control.smt2']]
elif mode=='rtl-small':work=[(rtl,(r,s)) for r,s in jobs if r['W']<=7]
elif mode=='rtl-wide':work=[(rtl,(r,s)) for r,s in jobs if r['W']>7]
elif mode=='target':work=[(target,(r,s)) for r,s in jobs if r['top'].startswith('mapped6_')]
else:raise ValueError(mode)
records=[]
with ThreadPoolExecutor(max_workers=2) as pool:
    fs=[pool.submit(f,*args) for f,args in work]
    for x in as_completed(fs):
        try: records.append(x.result())
        except Exception as e: print('R08_EXCEPTION',repr(e),flush=True);records.append({'pass':False,'error':repr(e)})
(out/'summary.json').write_text(json.dumps({'mode':mode,'records':records,'all_pass':all(r.get('pass') for r in records)},indent=2))
print('R08_FINAL',json.dumps({'mode':mode,'n':len(records),'passed':sum(bool(r.get('pass')) for r in records),'edges':sum(r.get('edges',0) for r in records if r.get('pass')),'transactions':sum(r.get('transactions',0) for r in records if r.get('pass'))}),flush=True)
sys.exit(0 if all(r.get('pass') for r in records) else 1)

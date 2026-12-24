#!/usr/bin/env python3
"""066: public IEEE P802.3dj channel data as measured-channel input (sampled diagnostics only).
Fetches heck_3dj_02_2403.zip (public IEEE 802.3dj tools), checks the pinned SHA-256, parses every
Touchstone v1 .s4p file and records, per file: grid, sampled max singular value (passivity on the
grid), reciprocity defect, mixed-mode SDD21 with the port convention selected by the DC limit, and
insertion loss at 26.5625, 53.125 and 56 GHz.  Writes the JSON after every file (partial save)."""
import argparse,hashlib,io,json,time,urllib.request,zipfile
from pathlib import Path
import numpy as np
URL='https://www.ieee802.org/3/dj/public/tools/c2c/heck_3dj_02_2403.zip'
SHA='85208524ab31c65135be57b7e5db5591eb600a61f4624d9b8768a55ebfa09e16'
FREQS=[26.5625e9,53.125e9,56e9]
def parse_v1(data,nport=4):
    unit=fmt=typ=None;ref=None;vals=[]
    for line in data.decode('ascii',errors='strict').splitlines():
        code=line.split('!',1)[0].strip()
        if not code:continue
        if code.startswith('['):raise ValueError('Touchstone 2.x unsupported')
        if code.startswith('#'):
            if unit is not None:raise ValueError('multiple option lines')
            t=code[1:].upper().split();unit,typ,fmt=t[:3]
            if len(t)!=5 or t[3]!='R':raise ValueError('unsupported options '+code)
            ref=float(t[4]);continue
        vals.extend(float(x) for x in code.split())
    if typ!='S' or unit not in('HZ','KHZ','MHZ','GHZ') or fmt not in('RI','MA','DB') or not(ref and ref>0):raise ValueError('unsupported header')
    w=1+2*nport*nport;v=np.array(vals)
    if v.size%w:raise ValueError('ragged data')
    v=v.reshape(-1,w);f=v[:,0]*{'HZ':1,'KHZ':1e3,'MHZ':1e6,'GHZ':1e9}[unit]
    if not np.isfinite(v).all() or not(np.diff(f)>0).all():raise ValueError('invalid frequencies or data')
    x=v[:,1::2];y=v[:,2::2]
    a=x+1j*y if fmt=='RI' else (x if fmt=='MA' else 10**(x/20))*np.exp(1j*np.deg2rad(y))
    return f,a.reshape(-1,nport,nport),ref
def sdd21(S,a,b,c,d):  # end 1 pair (a,b) -> end 2 pair (c,d), zero-based
    return 0.5*(S[:,c,a]-S[:,c,b]-S[:,d,a]+S[:,d,b])
def summarize(f,S,ref):
    sv=np.linalg.svd(S,compute_uv=False)[:,0]
    conv={'12|34':(0,1,2,3),'13|24':(0,2,1,3)};best=None
    for k,p in conv.items():
        s=sdd21(S,*p);dc=abs(abs(s[0])-1)
        if best is None or dc<best[1]:best=(k,dc,s)
    k,dc,s=best;il=-20*np.log10(np.maximum(abs(s),1e-300));out={}
    for F in FREQS:
        out['%.4f GHz'%(F/1e9)]=float(np.interp(F,f,il)) if f[0]<=F<=f[-1] else None
    return dict(points=int(len(f)),fmin=float(f[0]),fmax=float(f[-1]),df_max=float(np.diff(f).max()) if len(f)>1 else 0.0,
        z0=ref,max_singular=float(sv.max()),f_at_max_singular=float(f[int(sv.argmax())]),n_above_1=int((sv>1).sum()),
        n_above_1p001=int((sv>1.001).sum()),max_reciprocity_abs=float(np.max(abs(S-S.transpose(0,2,1)))),
        sdd21_convention=k,sdd21_dc_defect=float(dc),il_db=out,il_db_max_on_grid=float(il.max()))
def main():
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path);p.add_argument('--sha',default=SHA)
    p.add_argument('--out',type=Path,default=Path('out/r9_066_s4p.json'));p.add_argument('--deadline',type=float,default=840)
    a=p.parse_args();t0=time.time();a.out.parent.mkdir(parents=True,exist_ok=True)
    if a.archive:raw=a.archive.read_bytes()
    else:
        with urllib.request.urlopen(URL,timeout=120) as r:raw=r.read(256*1024*1024+1)
    h=hashlib.sha256(raw).hexdigest()
    if len(raw)>256*1024*1024 or h!=a.sha:raise SystemExit('archive provenance mismatch: '+h)
    z=zipfile.ZipFile(io.BytesIO(raw));names=sorted(n for n in z.namelist() if n.lower().endswith('.s4p'))
    out={'archive_sha256':h,'n_s4p':len(names),'complete':False,'parsed':[],'errors':[]}
    for n in names:
        if time.time()-t0>a.deadline:break
        try:
            data=z.read(n);f,S,ref=parse_v1(data);r=summarize(f,S,ref);r.update(name=n,sha256=hashlib.sha256(data).hexdigest());out['parsed'].append(r)
        except Exception as e:out['errors'].append({'name':n,'error':repr(e)})
        a.out.write_text(json.dumps(out,indent=1))
    out['complete']=len(out['parsed'])+len(out['errors'])==len(names)
    ps=out['parsed']
    out['summary']=dict(n_parsed=len(ps),n_errors=len(out['errors']),
        n_files_sampled_passive=sum(r['n_above_1']==0 for r in ps),
        worst_max_singular=max((r['max_singular'] for r in ps),default=None),
        max_reciprocity=max((r['max_reciprocity_abs'] for r in ps),default=None))
    a.out.write_text(json.dumps(out,indent=1));print(json.dumps(out['summary'],indent=1))
if __name__=='__main__':main()

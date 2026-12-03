"""One follower per source and positive-resistor fanout; signed I/Q by rail lift.
Actual vendor macro-model one-source AC tests only, fixed phase for I/Q.
No physical PCB or all-frequency/interval qualification."""
import json,hashlib,io,os,subprocess,tempfile,urllib.request,zipfile,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path("work/code").resolve()))
from r17_engine_compare import read_raw
from r15_linear_ac_solver import from_netlist
O=Path("evidence").resolve();O.mkdir(exist_ok=True)
r={"scope":__doc__,"cases":[]}
def save(): (O/"r23_lift.json").write_text(json.dumps(r,indent=2,allow_nan=False))
def run(p,deck,tag):
    (p/"test.cir").write_text(deck);(O/(tag+".cir")).write_text(deck)
    raw=p/"test.raw";raw.unlink(missing_ok=True)
    q=subprocess.run(["ngspice","-b","-r",str(raw),"test.cir"],cwd=p,env=dict(os.environ,HOME=str(p)),text=True,capture_output=True,timeout=120)
    (O/(tag+".log")).write_text(q.stdout+"\n"+q.stderr)
    if q.returncode or not raw.exists():raise RuntimeError(tag+" engine rc "+str(q.returncode))
    names,v=read_raw(raw);assert np.all(np.isfinite(v));return names,v
def deck(H,G,C,drive,tag,temp,rail):
    n=len(H);gsh=G-H.sum(axis=1);assert np.min(gsh)>0 and np.min(H)>=0
    # One follower per source; load is positive fanout and receiving node's positive shunt.
    rows=[tag,".include vendor.lib",".temp "+str(temp),"Vplus vp 0 "+str(rail),"Vminus vn 0 "+str(-rail)]
    for i in range(n):
        rows.extend([f"Rsh{i} n{i} 0 {1/gsh[i]:.17g}",f"Csh{i} n{i} 0 {C[i]:.17g}",f"Xbuf{i} n{i} b{i} b{i} vp vn OPA810"])
    for e,(i,j) in enumerate(zip(*np.nonzero(H))):rows.append(f"Rlink{e} b{j} n{i} {1/H[i,j]:.17g}")
    for i in np.flatnonzero(drive):rows.append(f"Iexc{i} 0 n{i} DC 0 AC {drive[i]:.17g}")
    rows.extend([".ac lin 81 1 150",".save "+" ".join(f"v(n{i})" for i in range(n)),".end"])
    return "\n".join(rows)+"\n",float(min(gsh))
try:
    req=urllib.request.Request("https://www.ti.com/lit/zip/SBOMB73A",headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=35) as q:arc=q.read(5_000_001)
    r["archive_sha256"]=hashlib.sha256(arc).hexdigest();assert r["archive_sha256"]=="bee7ec13330e01d291d3e05c3b703647af276f3b174a51d40680d36905c4a0a0"
    with zipfile.ZipFile(io.BytesIO(arc)) as z:lib=z.read("opa810_a.lib")
    r["lib_sha256"]=hashlib.sha256(lib).hexdigest();assert r["lib_sha256"]=="5d50aba881078eb8ed3c47933df4a94d4a64d0cfb7ff67301ad6ef41efe982a2"
    with tempfile.TemporaryDirectory() as td:
        p=Path(td);(p/"vendor.lib").write_bytes(lib);(p/".spiceinit").write_text("set ngbehavior=ps\n")
        for typ,path in [("OBC","OBC_CONNECTED_3D_54nodes.cir"),("IQ_lift","T3_CONNECTED_MOBIUS_IQ_108nodes.cir")]:
            names,G0,C0,b0,_,_=from_netlist(Path("work/netlists")/path);A=np.diag(np.diag(G0))-G0;n=len(A)
            drive=np.zeros(n);drive[0]=1e-6;g=G0.diagonal();cap=np.full(n,1e-5)
            if typ=="OBC":
                assert np.min(A)>=0;H=A;G=g;C=cap;exc=drive
            else:
                P=np.maximum(A,0);M=np.maximum(-A,0);H=np.block([[P,M],[M,P]]);G=np.r_[g,g];C=np.r_[cap,cap];exc=np.r_[drive/2,-drive/2]
            for temp,rail in [(27,5),(0,4.75),(70,5.25)]:
                tag=typ+"_T"+str(temp);rec={"type":typ,"temp_C":temp,"rail_V":rail,"physical_nodes":len(H),"followers":len(H),"positive_resistors":int(np.count_nonzero(H))}
                try:
                    text,shmin=deck(H,G,C,exc,tag,temp,rail);rec["min_primary_shunt_S"]=shmin
                    var,z=run(p,text,tag);freq=z[:,var.index("frequency")].real;assert np.allclose(freq,np.linspace(1,150,81))
                    v=np.stack([z[:,var.index("v(n"+str(i)+")")] for i in range(len(H))],axis=1)
                    sig=v if typ=="OBC" else v[:,:n]-v[:,n:];common=np.zeros_like(sig) if typ=="OBC" else v[:,:n]+v[:,n:]
                    refs=np.array([np.linalg.solve(np.diag(g+2j*np.pi*f*cap)-A,drive) for f in freq])
                    err=np.array([np.linalg.norm(x-y,np.inf)/np.linalg.norm(y,np.inf) for x,y in zip(sig,refs)])
                    leakage=np.array([np.linalg.norm(x,np.inf)/np.linalg.norm(y,np.inf) for x,y in zip(common,sig)])
                    rec.update(executed=True,points=len(freq),max_relative_voltage_difference=float(max(err)),max_common_to_differential=float(max(leakage)))
                    np.savetxt(O/(tag+"_errors.csv"),np.column_stack([freq,err,leakage]),delimiter=",",header="f_Hz,relative_voltage_error,common_to_differential",comments="")
                except Exception as e:rec["error"]=repr(e)
                r["cases"].append(rec);save()
        r["status"]="Nominal fixed phase and OBC sampled vendor simulations; no full matrix or continuum device certificate"
except Exception as e:r["status"]="PARTIAL_OR_BLOCKED";r["error"]=repr(e)
save();print("R23_LIFT_SUMMARY",json.dumps(r))

"""R22B: original OPA810 library on a complete 54-node OBC candidate.
The module is a two-OPA810 buffered Howland current source. Ideal wires/supplies,
nominal resistors, one temperature, small-signal AC. Not fabricated board or
continuous pole-disk certificate. Vendor library is acquired temporarily only.
"""
from pathlib import Path
import hashlib,io,json,os,re,subprocess,tempfile,urllib.request,zipfile,sys
import numpy as np
sys.path.insert(0,str(Path("work/code").resolve()))
from r17_engine_compare import read_raw
from r15_linear_ac_solver import from_netlist
out=Path("evidence").resolve();out.mkdir(exist_ok=True)
res={"scope":__doc__,"stage_records":[],"host_cases":[]}
expected="bee7ec13330e01d291d3e05c3b703647af276f3b174a51d40680d36905c4a0a0"
freq=np.array([1000.,10500.,20000.])
ac=".ac lin 3 1000 20000\n"
def read(name,z):
    names,v=z
    for key in (name,name.replace("i(","").rstrip(")")+"#branch"):
        if key in names:return v[:,names.index(key)]
    raise ValueError((name,names))
def save(): (out/"r22_fullhost.json").write_text(json.dumps(res,indent=2,allow_nan=False,default=float))
def head(title):return title+"\n.include vendor.lib\n.temp 27\nVplus vp 0 5\nVminus vn 0 -5\n"
def stage(tag,i,j,g):
    a=10/g;rs=1/(g-1/a);rg=1e4;rf=rg*(a+rs)/a
    return f"Xb{tag} {j} b{tag} b{tag} vp vn OPA810\nXu{tag} p{tag} m{tag} o{tag} vp vn OPA810\nR1{tag} b{tag} p{tag} {a:.17g}\nR2{tag} {i} p{tag} {a:.17g}\nRs{tag} o{tag} {i} {rs:.17g}\nRg{tag} m{tag} 0 {rg:.17g}\nRf{tag} o{tag} m{tag} {rf:.17g}\n"
def run(p,tag,deck,timeout):
    raw=p/"test.raw";raw.unlink(missing_ok=True)
    (p/"test.cir").write_text(deck)
    (out/(tag+".cir")).write_text(deck)
    env=dict(os.environ,HOME=str(p))
    try:
        x=subprocess.run(["ngspice","-b","-r",str(raw),"test.cir"],cwd=p,env=env,text=True,capture_output=True,timeout=timeout)
        (out/(tag+".log")).write_text(x.stdout+"\n"+x.stderr)
        rec={"tag":tag,"rc":x.returncode}
        if x.returncode or not raw.exists():return rec,None
        names,v=read_raw(raw)
        assert np.all(np.isfinite(v)) and np.allclose(v[:,names.index("frequency")].real,freq,rtol=1e-12)
        rec.update(executed=True,points=len(v),raw_variables=len(names))
        return rec,(names,v)
    except Exception as exc:
        return {"tag":tag,"error":repr(exc)},None
try:
    req=urllib.request.Request("https://www.ti.com/lit/zip/SBOMB73A",headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=35) as x: archive=x.read(5_000_001)
    res["archive_sha256"]=hashlib.sha256(archive).hexdigest();assert res["archive_sha256"]==expected
    with zipfile.ZipFile(io.BytesIO(archive)) as z:lib=z.read("opa810_a.lib")
    assert re.search(r"(?im)^\s*\.subckt\s+OPA810\s+IN\+\s+IN-\s+OUT\s+VCC\s+VEE\s*$",lib.decode("latin-1"))
    res["lib_sha256"]=hashlib.sha256(lib).hexdigest()
    with tempfile.TemporaryDirectory() as td:
        p=Path(td);(p/"vendor.lib").write_bytes(lib);(p/".spiceinit").write_text("set ngbehavior=ps\n")
        src=Path("work/netlists/OBC_CONNECTED_3D_54nodes.cir")
        names,G,C,b,_,_=from_netlist(src)
        n=len(names);H=np.diag(np.diag(G))-G
        ii,jj=np.nonzero(H);gains=sorted(set(H[ii,jj]));assert n==54 and len(ii)==270 and len(gains)==7
        Ystage={}
        for g in gains:
            data={}
            for direction in ("in","out"):
                deck=head("OPA810 stage test")+f"Vin in 0 DC 0 AC {int(direction=='in')}\nVload l 0 DC 0 AC {int(direction=='out')}\n"+stage("a","l","in",g)+ac+".save i(vin) i(vload)\n.end\n"
                rr,z=run(p,f"stage_{round(g*1e6)}_{direction}",deck,12)
                res["stage_records"].append(rr)
                if z is None:raise RuntimeError("Stage comparison failed: "+str(rr))
                data[direction]=z
            Ystage[g]=(-read("i(vin)",data["in"]),-read("i(vin)",data["out"]),-read("i(vload)",data["in"]),-read("i(vload)",data["out"]))
        # Complete nominal host and a two-node subgraph as a separate integration check.
        for selected in ([0,1],list(range(n))):
            N=len(selected);index={i:k for k,i in enumerate(selected)}
            nodes=[names[i] for i in selected]
            edges=[(i,j,H[i,j]) for i,j in zip(ii,jj) if i in index and j in index]
            deck=head(f"OPA810 {N}-node OBC candidate")
            for i in selected:deck+=f"Rsh{i} {names[i]} 0 {1/G[i,i]:.17g}\nCsh{i} {names[i]} 0 {C[i,i]:.17g}\n"
            for e,(i,j,g) in enumerate(edges):deck+=stage(str(e),names[i],names[j],g)
            deck+=f"Iexc 0 {nodes[0]} DC 0 AC 1u\n"+ac+".save "+" ".join("v("+x+")" for x in nodes)+"\n.end\n"
            rr,z=run(p,f"vendor_host_{N}",deck,120)
            rr.update(primary_nodes=N,directed_stages=len(edges),vendor_instances=2*len(edges))
            if z is not None:
                vals=np.stack([read("v("+x+")",z) for x in nodes],axis=1); errors=[];diff=[];idealres=[];preds=[]
                for k,f in enumerate(freq):
                    y=np.diag(G.diagonal()[selected]+2j*np.pi*f*C.diagonal()[selected])
                    ideal=y.copy()
                    for i,j,g in edges:
                        a,b,c,d=Ystage[g];x=index[i];q=index[j]
                        y[q,q]+=a[k];y[q,x]+=b[k];y[x,q]+=c[k];y[x,x]+=d[k];ideal[x,q]-=g
                    drive=np.zeros(N);drive[0]=1e-6
                    v0=np.linalg.solve(y,drive);v1=np.linalg.solve(ideal,drive)
                    errors.append(float(np.linalg.norm(vals[k]-v0,np.inf)/np.linalg.norm(v0,np.inf)))
                    diff.append(float(np.linalg.norm(vals[k]-v1,np.inf)/np.linalg.norm(v1,np.inf)))
                    idealres.append(float(np.linalg.norm(y@vals[k]-drive,np.inf)/(np.linalg.norm(y,np.inf)*np.linalg.norm(vals[k],np.inf)+np.linalg.norm(drive,np.inf))))
                    preds.append(float(np.linalg.svd(y,compute_uv=False)[-1]))
                rr.update(max_relative_voltage_error_vs_twoport=max(errors),max_relative_voltage_difference_vs_ideal=max(diff),max_relative_KCL_residual_vs_twoport=max(idealres),minimum_sampled_singular_value_S=min(preds),freq_Hz=freq.tolist())
            res["host_cases"].append(rr);save()
        res["status"]="Executed nominal candidate where recorded; no robust pole-disk or empirical qualification"
except Exception as exc:
    res["status"]="PARTIAL_OR_BLOCKED";res["error"]=repr(exc)
save()
print("R22_FULLHOST_SUMMARY",json.dumps(res,default=float))

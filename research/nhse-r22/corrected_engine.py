"""Run complete corrected OBC candidate with unmodified vendor library, ideal auxiliary
controlled sources and RC filters. Sampled AC verification only; no pole-disk claim."""
from pathlib import Path
import hashlib,io,json,os,subprocess,tempfile,urllib.request,zipfile,sys,lzma
import numpy as np
sys.path.insert(0,str(Path("work/code").resolve()))
from r17_engine_compare import read_raw
from r15_linear_ac_solver import from_netlist
out=Path("evidence").resolve();out.mkdir(exist_ok=True)
res={"scope":__doc__,"cases":[]}
try:
    raw=lzma.decompress(Path("research/nhse-r22/corrected.cir.xz").read_bytes())
    res["deck_sha256"]=hashlib.sha256(raw).hexdigest()
    assert res["deck_sha256"]=="2b1d6d3b153dfcc634b51975af66ce2f40a7a84f465eb2422c2f8006b12fa211"
    req=urllib.request.Request("https://www.ti.com/lit/zip/SBOMB73A",headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=35) as q:archive=q.read(5_000_001)
    res["archive_sha256"]=hashlib.sha256(archive).hexdigest();assert res["archive_sha256"]=="bee7ec13330e01d291d3e05c3b703647af276f3b174a51d40680d36905c4a0a0"
    with zipfile.ZipFile(io.BytesIO(archive)) as z: lib=z.read("opa810_a.lib")
    res["lib_sha256"]=hashlib.sha256(lib).hexdigest()
    assert res["lib_sha256"]=="5d50aba881078eb8ed3c47933df4a94d4a64d0cfb7ff67301ad6ef41efe982a2"
    names,G,C,b,_,_=from_netlist(Path("work/netlists/OBC_CONNECTED_3D_54nodes.cir"))
    H=np.diag(np.diag(G))-G
    with tempfile.TemporaryDirectory() as td:
        p=Path(td);(p/"vendor.lib").write_bytes(lib);(p/".spiceinit").write_text("set ngbehavior=ps\n")
        for tc,rail in [(27,5),(0,4.75),(70,5.25)]:
            tag=f"corrected_T{tc}_V{rail}"
            deck=raw.decode().replace(".temp 27\n",".temp "+str(tc)+"\n").replace("Vplus vp 0 5\n","Vplus vp 0 "+str(rail)+"\n").replace("Vminus vn 0 -5\n","Vminus vn 0 "+str(-rail)+"\n")
            (p/"test.cir").write_text(deck);(out/(tag+".cir")).write_text(deck);rfile=p/"test.raw";rfile.unlink(missing_ok=True)
            rec={"temp_C":tc,"rail_V":rail}
            try:
                q=subprocess.run(["ngspice","-b","-r",str(rfile),"test.cir"],cwd=p,env=dict(os.environ,HOME=str(p)),text=True,capture_output=True,timeout=70)
                (out/(tag+".log")).write_text(q.stdout+"\n"+q.stderr);rec["rc"]=q.returncode
                if q.returncode or not rfile.exists():raise RuntimeError("ngspice AC failed")
                vs,v=read_raw(rfile);freq=v[:,vs.index("frequency")].real
                assert np.allclose(freq,np.linspace(1000,20000,81)) and np.all(np.isfinite(v))
                volts=np.stack([v[:,vs.index("v("+n+")")] for n in names],axis=1)
                drive=np.zeros(len(names));drive[0]=1e-6;rel=[];resid=[];Z=[]
                for f,vv in zip(freq,volts):
                    s=2j*np.pi*f;Y=np.diag(G.diagonal()+s*C.diagonal())-H/(1+s*1e-7);ref=np.linalg.solve(Y,drive)
                    rel.append(float(np.linalg.norm(vv-ref,np.inf)/np.linalg.norm(ref,np.inf)));resid.append(float(np.linalg.norm(Y@vv-drive,np.inf)/(np.linalg.norm(Y,np.inf)*np.linalg.norm(vv,np.inf)+np.linalg.norm(drive,np.inf))));Z.append([float(f),float(rel[-1]),float(resid[-1])])
                rec.update(executed=True,points=len(freq),maximum_relative_voltage_difference_vs_target=max(rel),maximum_relative_KCL_residual_vs_target=max(resid))
                np.savetxt(out/(tag+"_comparison.csv"),Z,delimiter=",",header="Hz,relative_voltage_difference,relative_KCL_residual",comments="")
            except Exception as ex:rec["error"]=repr(ex)
            res["cases"].append(rec)
except Exception as ex:res["error"]=repr(ex)
(out/"r22_corrected_engine.json").write_text(json.dumps(res,indent=2,allow_nan=False))
print("R22_CORRECTED_SUMMARY",json.dumps(res))

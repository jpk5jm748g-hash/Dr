"""Acquire pinned official library, export unfactored AC matrices from diagnostic build.
No library redistribution. Affinity checks are diagnostics, not proof of global PVT."""
import os,sys,hashlib,io,zipfile,urllib.request,subprocess,json
from pathlib import Path
root=Path.cwd();out=root/"evidence";out.mkdir(exist_ok=True)
r={"scope":__doc__,"cases":[]}
try:
 req=urllib.request.Request("https://www.ti.com/lit/zip/SBOMB73A",headers={"User-Agent":"Mozilla/5.0"})
 with urllib.request.urlopen(req,timeout=40) as q:arc=q.read(5_000_001)
 r["archive_sha256"]=hashlib.sha256(arc).hexdigest();assert r["archive_sha256"]=="bee7ec13330e01d291d3e05c3b703647af276f3b174a51d40680d36905c4a0a0"
 with zipfile.ZipFile(io.BytesIO(arc)) as z:lib=z.read("opa810_a.lib")
 r["lib_sha256"]=hashlib.sha256(lib).hexdigest();assert r["lib_sha256"]=="5d50aba881078eb8ed3c47933df4a94d4a64d0cfb7ff67301ad6ef41efe982a2"
 exe=str(Path(sys.argv[1]).resolve())
 for t in (0,27,70):
  for rail in (4.75,5,5.25):
   for drive in (0,1):
    tag=f"T{t}_V{rail}_D{drive}";p=out/tag;p.mkdir(exist_ok=True)
    (p/"vendor.lib").write_bytes(lib);(p/".spiceinit").write_text("set ngbehavior=ps\n")
    deck=f"OPA810 follower unfactored diagnostics\n.include vendor.lib\n.temp {t}\nVplus vp 0 {rail}\nVminus vn 0 {-rail}\nVin in 0 DC 0 AC {int(drive==0)}\nIout 0 o DC 0 AC {int(drive==1)}\nXU in o o vp vn OPA810\n.ac lin 4 1 4\n.save v(o) i(vin)\n.end\n"
    (p/"test.cir").write_text(deck)
    try:
     q=subprocess.run([exe,"-b","-r","test.raw","test.cir"],cwd=p,env=dict(os.environ,HOME=str(p),NHSE_MNA_DUMP="1"),capture_output=True,text=True,timeout=30)
     (p/"ngspice.log").write_text(q.stdout+"\n"+q.stderr)
     rec={"tag":tag,"rc":q.returncode,"matrix_files":len(list(p.glob("mna_*.txt")))}
    finally:
     (p/"vendor.lib").unlink(missing_ok=True)
    r["cases"].append(rec)
    (out/"probe.json").write_text(json.dumps(r,indent=2))
except Exception as e:r["error"]=repr(e)
(out/"probe.json").write_text(json.dumps(r,indent=2));print("R26_MNA",json.dumps(r))

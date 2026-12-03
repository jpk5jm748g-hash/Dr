"""R23: resistor-coupled voltage followers; nominal vendor model, time-scaled host.
Use only unmodified official model, positive resistors, capacitors, supplies.
DC trim uses low-frequency real samples; AC/pole-search results are diagnostics."""
import json,hashlib,io,os,subprocess,tempfile,urllib.request,zipfile,sys,re,csv
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path("work/code").resolve()))
from r17_engine_compare import read_raw
from r15_linear_ac_solver import from_netlist
OUT=Path("evidence").resolve();OUT.mkdir(exist_ok=True)
res={"scope":__doc__,"stage_cases":[],"host_cases":[],"matrix_dump_probe":{}}
def save(): (OUT/"r23_vendor.json").write_text(json.dumps(res,indent=2,allow_nan=False))
def head(t,rail=5,temp=27):return t+"\n.include vendor.lib\n.temp "+str(temp)+"\nVplus vp 0 "+str(rail)+"\nVminus vn 0 "+str(-rail)+"\n"
def stage(tag,i,j,r):return f"Xb{tag} {j} b{tag} b{tag} vp vn OPA810\nRlink{tag} b{tag} {i} {r:.17g}\n"
def run(p,tag,deck,timeout=30):
    raw=p/"test.raw";raw.unlink(missing_ok=True)
    (p/"test.cir").write_text(deck)
    (OUT/(tag+".cir")).write_text(deck)
    try:
        q=subprocess.run(["ngspice","-b","-r",str(raw),"test.cir"],cwd=p,env=dict(os.environ,HOME=str(p)),capture_output=True,text=True,timeout=timeout)
        (OUT/(tag+".log")).write_text(q.stdout+"\n"+q.stderr)
        if q.returncode or not raw.exists():raise RuntimeError(f"{tag}: rc={q.returncode}")
        names,v=read_raw(raw)
        assert np.all(np.isfinite(v))
        return names,v
    except Exception as exc:
        raise RuntimeError(f"{tag} {exc!r}")
def read(z,n):
    names,v=z
    for key in (n,n.replace("i(","").rstrip(")")+"#branch"):
        if key in names:return v[:,names.index(key)]
    raise ValueError((n,names))
def twoport(p,g,r,tag,rail=5,temp=27,ac=".ac lin 81 1 20\n"):
    vals=[]
    for direction in ("in","out"):
        deck=head("OPA810 resistor follower twoport",rail,temp)+f"Vin in 0 DC 0 AC {int(direction=='in')}\nVload l 0 DC 0 AC {int(direction=='out')}\n"+stage("a","l","in",r)+ac+".save i(vin) i(vload)\n.end\n"
        z=run(p,tag+"_"+direction,deck)
        vals.append(z)
    f=read(vals[0],"frequency").real
    y=np.empty((len(f),2,2),complex)
    for k,z in enumerate(vals):
        y[:,0,k]=-read(z,"i(vin)")
        y[:,1,k]=-read(z,"i(vload)")
    return f,y
try:
    req=urllib.request.Request("https://www.ti.com/lit/zip/SBOMB73A",headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=35) as q:arc=q.read(5_000_001)
    res["archive_sha256"]=hashlib.sha256(arc).hexdigest();assert res["archive_sha256"]=="bee7ec13330e01d291d3e05c3b703647af276f3b174a51d40680d36905c4a0a0"
    with zipfile.ZipFile(io.BytesIO(arc)) as z:lib=z.read("opa810_a.lib")
    res["lib_sha256"]=hashlib.sha256(lib).hexdigest();assert res["lib_sha256"]=="5d50aba881078eb8ed3c47933df4a94d4a64d0cfb7ff67301ad6ef41efe982a2"
    names,G,C,b,_,_=from_netlist(Path("work/netlists/OBC_CONNECTED_3D_54nodes.cir"));H=np.diag(np.diag(G))-G
    n=len(names);ii,jj=np.nonzero(H);gains=sorted(set(H[ii,jj]));assert n==54 and len(ii)==270
    from itertools import product
    S=np.array([2**x*2.5**(y/2)*3**(z/2) for x,y,z,l in product(range(3),range(3),range(3),range(2))])
    W=S[None,:]/S[:,None]
    Ctarget=np.full(n,1e-5);gsh=G.diagonal().copy();csh=Ctarget.copy()
    with tempfile.TemporaryDirectory() as td:
        p=Path(td);(p/"vendor.lib").write_bytes(lib);(p/".spiceinit").write_text("set ngbehavior=ps\n")
        R={};DC={};CS={}
        for g in gains:
            r=1/g
            for k in range(2):
                f,y=twoport(p,g,r,f"trim_{round(g*1e6)}_{k}",ac=".ac lin 2 1 2\n")
                # Measured gain of the complete resistor stage; trim positive R.
                r*=float(-y[0,1,0].real/g)
            R[g]=r
            f,y=twoport(p,g,r,f"trim_{round(g*1e6)}_final",ac=".ac lin 2 1 2\n")
            DC[g]=y[0].real;CS[g]=y[0].imag/(2*np.pi*f[0])
        for i,j in zip(ii,jj):
            g=H[i,j];gsh[i]-=DC[g][1,1];gsh[j]-=DC[g][0,0];csh[i]-=CS[g][1,1];csh[j]-=CS[g][0,0]
        assert min(gsh)>0 and min(csh)>0
        res["minimum_shunt_G_S"]=float(min(gsh));res["minimum_shunt_C_F"]=float(min(csh))
        res["resistors_Ohm"]={str(round(g*1e6)):R[g] for g in gains}
        with (OUT/"r23_bom.csv").open("w",newline="") as f:
            w=csv.writer(f);w.writerow(["type","node_or_destination","source","value_SI"])
            for i in range(n):w.writerow(["ground_R",names[i],"0",1/gsh[i]]);w.writerow(["ground_C",names[i],"0",csh[i]])
            for i,j in zip(ii,jj):w.writerow(["buffer_series_R",names[i],names[j],R[H[i,j]]])
        for temp,rail in ((27,5),(0,4.75),(70,5.25)):
            Y=np.zeros((81,n,n),complex)
            for g in gains:
                f,y=twoport(p,g,R[g],f"port_{round(g*1e6)}_T{temp}",rail,temp)
                assert np.allclose(f,np.linspace(1,20,81))
                res["stage_cases"].append({"g_S":g,"temp_C":temp,"rail_V":rail,"points":len(f),"max_reverse_S":float(max(abs(y[:,0,1]))),"max_forward_relative_error":float(max(abs(-y[:,1,0]/g-1)))})
                for i,j in zip(ii,jj):
                    if H[i,j]!=g:continue
                    Y[:,j,j]+=y[:,0,0];Y[:,j,i]+=y[:,0,1];Y[:,i,j]+=y[:,1,0];Y[:,i,i]+=y[:,1,1]
            s=2j*np.pi*f; Y+=np.array([np.diag(gsh+ss*csh) for ss in s])
            target=np.array([np.diag(G.diagonal()+ss*Ctarget)-H for ss in s])
            er=[float(np.linalg.norm((a-b)*W,2)) for a,b in zip(Y,target)]
            deck=head("R23 complete resistor follower host",rail,temp)
            for i,name in enumerate(names):deck+=f"Rsh{i} {name} 0 {1/gsh[i]:.17g}\nCsh{i} {name} 0 {csh[i]:.17g}\n"
            for e,(i,j) in enumerate(zip(ii,jj)):deck+=stage(str(e),names[i],names[j],R[H[i,j]])
            deck+=f"Iexc 0 {names[0]} DC 0 AC 1u\n.ac lin 81 1 20\n.save "+" ".join("v("+v+")" for v in names)+"\n.end\n"
            z=run(p,f"r23_host_T{temp}",deck,100);v=np.stack([read(z,"v("+x+")") for x in names],axis=1)
            drive=np.zeros(n);drive[0]=1e-6
            a=np.array([np.linalg.solve(q,drive) for q in Y]);b0=np.array([np.linalg.solve(q,drive) for q in target])
            err=lambda q:float(max(np.linalg.norm(x-y,np.inf)/np.linalg.norm(y,np.inf) for x,y in zip(v,q)))
            res["host_cases"].append({"temp_C":temp,"rail_V":rail,"points":len(f),"max_weighted_Y_error_S":max(er),"max_relative_voltage_difference_vs_target":err(b0),"max_relative_voltage_difference_vs_twoport":err(a),"all_sampled_10nS":bool(max(er)<=1e-8)})
            np.savetxt(OUT/f"host_T{temp}_errors.csv",np.column_stack([f,er]),delimiter=",",header="f_Hz,weighted_Y_error_S",comments="")
            save()
        # Probe documented matrix dump and pole search separately. Do not infer interval certification.
        for k,g in enumerate([gains[0],gains[-1]]):
            tag=f"mdump_{round(g*1e6)}"
            deck=head("R23 matrix extraction probe")+"Vin in 0 DC 0 AC 1\nVload l 0 DC 0 AC 0\n"+stage("a","l","in",R[g])+".control\nac lin 1 1000 1000\nmdump matrix1.txt\nac lin 1 2000 2000\nmdump matrix2.txt\nquit\n.endc\n.end\n"
            (p/"test.cir").write_text(deck)
            q=subprocess.run(["ngspice","-b","test.cir"],cwd=p,env=dict(os.environ,HOME=str(p)),capture_output=True,text=True,timeout=20)
            (OUT/(tag+".log")).write_text(q.stdout+"\n"+q.stderr)
            rec={"returncode":q.returncode}
            for fn in ("matrix1.txt","matrix2.txt"):
                src=p/fn
                if src.exists():
                    data=src.read_bytes();(OUT/(tag+"_"+fn)).write_bytes(data);rec[fn+"_bytes"]=len(data);rec[fn+"_first_lines"]=data[:400].decode("latin-1");src.unlink()
            res["matrix_dump_probe"][tag]=rec
        res["status"]="Nominal vendor sampled checks completed; no interval descriptor qualification"
except Exception as exc:res["error"]=repr(exc);res["status"]="PARTIAL_OR_BLOCKED"
save()
print("R23_BUFFER_SUMMARY",json.dumps({k:v for k,v in res.items() if k!="stage_cases"}))

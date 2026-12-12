"""R24 shared follower hybrid two-port and all-primary-port verification.
Nominal vendor model. All-port sampled AC is not continuous complex-disk or PVT interval validation."""
import hashlib,io,json,os,subprocess,tempfile,urllib.request,zipfile,sys
from pathlib import Path
import numpy as np
from itertools import product
sys.path.insert(0,str(Path("work/code").resolve()))
from r17_engine_compare import read_raw
from r15_linear_ac_solver import from_netlist
OUT=Path("evidence").resolve();OUT.mkdir(exist_ok=True)
r={"scope":__doc__,"twoport_cases":[],"fullport_cases":[]}
def save(): (OUT/"r24_ports.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
def head(tag,T,V):
    return f"{tag}\n.include vendor.lib\n.temp {T}\nVplus vp 0 {V}\nVminus vn 0 {-V}\n"
def run(p,tag,deck,timeout=45):
    (p/"test.cir").write_text(deck);raw=p/"test.raw";raw.unlink(missing_ok=True)
    q=subprocess.run(["ngspice","-b","-r",str(raw),"test.cir"],cwd=p,env=dict(os.environ,HOME=str(p)),capture_output=True,text=True,timeout=timeout)
    (OUT/(tag+".log")).write_text(q.stdout+"\n"+q.stderr)
    if q.returncode or not raw.exists():raise RuntimeError(tag+" rc="+str(q.returncode))
    names,v=read_raw(raw)
    assert np.all(np.isfinite(v))
    return names,v
def col(z,name):
    names,v=z
    for q in (name,name.replace("i(","").rstrip(")")+"#branch"):
        if q in names:return v[:,names.index(q)]
    raise ValueError((name,names))
def hybrid(p,T,V):
    o=[]
    for j in (0,1):
        tag=f"hybrid_T{T}_drive{j}"
        deck=head(tag,T,V)+f"Vin in 0 DC 0 AC {int(j==0)}\nIout 0 o DC 0 AC {int(j==1)}\nXU in o o vp vn OPA810\n.ac lin 81 1 150\n.save v(o) i(vin)\n.end\n"
        (OUT/(tag+".cir")).write_text(deck)
        o.append(run(p,tag,deck))
    f=col(o[0],"frequency").real;assert np.allclose(f,np.linspace(1,150,81))
    h=col(o[0],"v(o)");z=col(o[1],"v(o)")
    a=-col(o[0],"i(vin)");b=-col(o[1],"i(vin)")
    return f,h,z,a,b
try:
    req=urllib.request.Request("https://www.ti.com/lit/zip/SBOMB73A",headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=35) as q:arc=q.read(5_000_001)
    r["archive_sha256"]=hashlib.sha256(arc).hexdigest();assert r["archive_sha256"]=="bee7ec13330e01d291d3e05c3b703647af276f3b174a51d40680d36905c4a0a0"
    with zipfile.ZipFile(io.BytesIO(arc)) as Z:lib=Z.read("opa810_a.lib")
    r["lib_sha256"]=hashlib.sha256(lib).hexdigest();assert r["lib_sha256"]=="5d50aba881078eb8ed3c47933df4a94d4a64d0cfb7ff67301ad6ef41efe982a2"
    names,G0,_,_,_,_=from_netlist(Path("work/netlists/OBC_CONNECTED_3D_54nodes.cir"))
    H=np.diag(G0.diagonal())-G0; n=len(H);G=G0.diagonal();C=np.full(n,1e-5)
    assert n==54 and len(np.nonzero(H)[0])==270 and min(G-H.sum(axis=1))>0
    S=np.array([2**x*2.5**(y/2)*3**(z/2) for x,y,z,l in product(range(3),range(3),range(3),range(2))])
    W=S[None,:]/S[:,None];Dout=np.diag(H.sum(axis=0));I=np.eye(n)
    with tempfile.TemporaryDirectory() as td:
        p=Path(td);(p/"vendor.lib").write_bytes(lib);(p/".spiceinit").write_text("set ngbehavior=ps\n")
        for T,V in ((27,5),(0,4.75),(70,5.25)):
            f,h,z,a,b=hybrid(p,T,V)
            # Hybrid stamp: u=h*v-z*Iload, i_in=a*v-b*Iload.
            mats=[];errs=[];aux=[];target=[]
            for k,F in enumerate(f):
                U=np.linalg.solve(I+z[k]*Dout,h[k]*I+z[k]*H.T)
                L=Dout@U-H.T
                B=np.diag(G+2j*np.pi*F*C)
                Y=B-H@U+a[k]*I-b[k]*L;Y0=B-H
                mats.append(Y);target.append(Y0)
                errs.append(float(np.linalg.norm((Y-Y0)*W,2)))
                aux.append(float(np.linalg.norm((a[k]*I-b[k]*L)*W,2)))
            np.savez_compressed(OUT/f"r24_hybrid_T{T}.npz",freq_Hz=f,h=h,z_ohm=z,a_S=a,b=b,Y_pred_S=np.array(mats),Y_target_S=np.array(target))
            rec={"temp_C":T,"rail_V":V,"points":len(f),"max_abs_h_minus_1":float(max(abs(h-1))),"max_abs_z_ohm":float(max(abs(z))),"max_abs_a_S":float(max(abs(a))),"max_abs_b":float(max(abs(b))),"max_weighted_error_S":max(errs),"max_weighted_input_term_S":max(aux),"all_sampled_3uS":bool(max(errs)<3e-6),"all_sampled_0p15uS_input":bool(max(aux)<.15e-6)}
            r["twoport_cases"].append(rec);save()
            # All 54 independent unit current drives at three equally spaced samples
            # in each of three operating conditions. Same nominal source/resistor deck.
            freqs=np.array([1.,75.5,150.]);indices=[0,40,80]
            rows=[head("R24 all-port candidate",T,V).rstrip()]
            for i in range(n):
                rows += [f"Rsh{i} n{i} 0 {1/(G[i]-H[i].sum()):.17g}",f"Csh{i} n{i} 0 {C[i]:.17g}",f"Xbuf{i} n{i} b{i} b{i} vp vn OPA810"]
            for e,(i,j) in enumerate(zip(*np.nonzero(H))):
                rows.append(f"Rlink{e} b{j} n{i} {1/H[i,j]:.17g}")
            tail=[".ac lin 3 1 150",".save "+" ".join(f"v(n{i})" for i in range(n)),".end"]
            Zmat=np.empty((3,n,n),complex)
            # Each invocation has the same DC current injection (zero).
            for j in range(n):
                tag=f"ports_T{T}_J{j:02}"
                deck="\n".join(rows+[f"Iexc 0 n{j} DC 0 AC 1u"]+tail)+"\n"
                if j==0:(OUT/(tag+".cir")).write_text(deck)
                zz=run(p,tag,deck,45);assert np.allclose(col(zz,"frequency").real,freqs)
                Zmat[:,:,j]=np.stack([col(zz,f"v(n{i})") for i in range(n)],axis=1)/1e-6
            obs=np.linalg.inv(Zmat);obs_err=[];pred_err=[];residual=[]
            for k,idx in enumerate(indices):
                obs_err.append(float(np.linalg.norm((obs[k]-target[idx])*W,2)))
                pred_err.append(float(np.linalg.norm((obs[k]-mats[idx])*W,2)))
                residual.append(float(np.linalg.norm(mats[idx]@Zmat[k]-I,2)))
            np.savez_compressed(OUT/f"r24_allport_T{T}.npz",freq_Hz=freqs,Z_ohm=Zmat,Y_observed_S=obs,Y_pred_S=np.array(mats)[indices],Y_target_S=np.array(target)[indices])
            r["fullport_cases"].append({"temp_C":T,"rail_V":V,"ports":n,"frequency_Hz":freqs.tolist(),"drives":n,"max_observed_weighted_Y_error_S":max(obs_err),"max_observed_vs_predicted_Y_error_S":max(pred_err),"max_twoport_KCL_matrix_residual":max(residual),"all_sampled_3uS":bool(max(obs_err)<3e-6)})
            save()
    r["status"]="COMPLETE SAMPLED TWO-PORT AND ALL-PORT AC"
except Exception as exc:r["status"]="PARTIAL_OR_BLOCKED";r["error"]=repr(exc)
save();print("R24_PORT_SUMMARY",json.dumps(r))

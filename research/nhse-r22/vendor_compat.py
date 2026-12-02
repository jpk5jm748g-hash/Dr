"""R22: unmodified manufacturer macro-model compatibility and buffered Howland stage tests.
No vendor model redistribution, no empirical or continuous-pole-disk certification.
"""
import json,hashlib,io,os,re,subprocess,tempfile,urllib.request,zipfile,sys,csv
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(Path("work/code").resolve()))
from r17_engine_compare import read_raw
OUT=Path("evidence").resolve(); OUT.mkdir(exist_ok=True)
URL="https://www.ti.com/lit/zip/SBOMB73A"
EXPECTED="bee7ec13330e01d291d3e05c3b703647af276f3b174a51d40680d36905c4a0a0"
res={"scope":__doc__,"url":URL,"archive_hash_expected":EXPECTED,"vendor_model_executed":False,"follower_cases":[],"stage_cases":[],"sampled_stage_summaries":[],"additional_checks":[]}
def save():
    (OUT/"r22_vendor_results.json").write_text(json.dumps(res,indent=2,allow_nan=False,default=float)+"\n")
def run(p,tag,body,mode="ps",analysis="ac",timeout=12):
    (p/".spiceinit").write_text("set ngbehavior="+mode+"\n")
    (p/"test.cir").write_text(body)
    raw=p/"test.raw";raw.unlink(missing_ok=True)
    env=dict(os.environ,HOME=str(p))
    try:
        r=subprocess.run(["ngspice","-b","-r",str(raw),"test.cir"],cwd=p,env=env,capture_output=True,text=True,timeout=timeout)
        log=r.stdout+"\n"+r.stderr
        (OUT/(tag+".log")).write_text(log)
        rec={"tag":tag,"mode":mode,"rc":r.returncode,"raw_exists":raw.exists()}
        if r.returncode or not raw.exists():return rec,None
        if analysis!="ac":
            # Separate raw plots may occur; completion alone does not certify a value.
            rec["engine_completed"]=True
            return rec,None
        names,data=read_raw(raw)
        assert np.all(np.isfinite(data)) and len(data)>0
        f=data[:,names.index("frequency")].real
        assert len(f)==81 and abs(f[0]-1000)<1e-4 and abs(f[-1]-20000)<1e-4
        rec.update(engine_completed=True,points=len(f))
        return rec,(names,data)
    except Exception as exc:
        return {"tag":tag,"mode":mode,"error":repr(exc)},None
def channel(z,name):
    names,data=z
    for key in (name,name.replace("i(","").rstrip(")")+"#branch"):
        if key in names:return data[:,names.index(key)]
    raise ValueError((name,names))
def supply(temp,rail):return ".include vendor.lib\n.temp "+str(temp)+"\nVplus vp 0 "+str(rail)+"\nVminus vn 0 "+str(-rail)+"\n"
ac=".ac lin 81 1000 20000\n"
def follower(temp,rail):
    return "OPA810 original library follower\n"+supply(temp,rail)+"Vin in 0 DC 0 AC 1\nXU in fb fb vp vn OPA810\nRload fb 0 10000\nCload fb 0 10p\n"+ac+".save v(fb)\n.end\n"
def stage(g,temp,rail,drive):
    # R1=R2=10/g, Rs=1/(.9g), Rf/Rg=(R2+Rs)/R1.
    r1=10/g;rs=1/(g-1/r1);rg=1e4;rf=rg*(r1+rs)/r1
    return "OPA810 buffered improved Howland candidate\n"+supply(temp,rail)+f"Vin in 0 DC 0 AC {int(drive=='in')}\nVload l 0 DC 0 AC {int(drive=='out')}\nXbuf in bu bu vp vn OPA810\nXU p m o vp vn OPA810\nR1 bu p {r1:.17g}\nR2 l p {r1:.17g}\nRs o l {rs:.17g}\nRg m 0 {rg:.17g}\nRf o m {rf:.17g}\n"+ac+".save i(vin) i(vload) v(o) v(p)\n.end\n"
try:
    req=urllib.request.Request(URL,headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=35) as r:
        raw=r.read(5_000_001);res["resolved_url"]=r.geturl()
    res["archive_sha256"]=hashlib.sha256(raw).hexdigest();res["archive_obtained"]=True
    if res["archive_sha256"]!=EXPECTED:raise ValueError("Vendor archive changed; explicit review required")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        lib=z.read("opa810_a.lib")
    txt=lib.decode("latin-1")
    match=re.search(r"(?im)^\s*\.subckt\s+OPA810\s+([^\r\n]+)",txt)
    assert match and match.group(1).upper().split()==["IN+","IN-","OUT","VCC","VEE"]
    res["original_library_sha256"]=hashlib.sha256(lib).hexdigest()
    res["pin_order"]=match.group(1).split()
    with tempfile.TemporaryDirectory() as td:
        p=Path(td);(p/"vendor.lib").write_bytes(lib)
        good=None
        for mode in ("ps","psa","ltps","ltpsa"):
            rec,z=run(p,"follower_"+mode,follower(27,5),mode)
            if z is not None:
                v=channel(z,"v(fb)")
                rec.update(gain_1k=float(abs(v[0])),gain_20k=float(abs(v[-1])),phase_20k_rad=float(np.angle(v[-1])))
                # A parsed but nonsensical response is not a pass.
                if .9<abs(v[0])<1.1 and .8<abs(v[-1])<1.2:
                    good=mode;res["vendor_model_executed"]=True
            res["follower_cases"].append(rec);save()
            if good:break
        if not good:raise RuntimeError("No compatible follower run; preserve logs")
        res["compatibility_mode"]=good
        rows=[]
        gains=[.00006,.00007,.0001,.00018,.00025,.0005,.002]
        for g in gains:
            for temp,rail in [(27,5),(0,4.75),(70,5.25)]:
                tag=f"g{round(g*1e6)}uS_t{temp}_v{rail}".replace(".","p")
                outs={}
                for drive in ("in","out"):
                    rec,z=run(p,tag+"_"+drive,stage(g,temp,rail,drive),good)
                    rec.update(gain_S=g,temp_C=temp,rail_V=rail,drive=drive)
                    res["stage_cases"].append(rec)
                    if z is not None:outs[drive]=z
                if len(outs)!=2:
                    save();continue
                f=channel(outs["in"],"frequency").real
                h=channel(outs["in"],"i(vload)")
                yin=-channel(outs["in"],"i(vin)")
                yout=-channel(outs["out"],"i(vload)")
                reverse=-channel(outs["out"],"i(vin)")
                s=2j*np.pi*f
                h0=h[0].real
                if abs(h0)<1e-16:save();continue
                tau=float(-np.imag(h[0]/h0)/(2*np.pi*f[0]))
                ideal=h*(1+s*tau)/h0
                stage_sum={"g_S":g,"temp_C":temp,"rail_V":rail,"sample_count":len(f),"gain_1k_S":float(abs(h[0])),"max_uncompensated_relative_complex_error":float(np.max(abs(h/g-1))),"fitted_tau_s":tau,"max_sampled_gain_normalized_single_pole_residual":float(np.max(abs(ideal-1))),"max_input_admittance_S":float(np.max(abs(yin))),"max_output_admittance_S":float(np.max(abs(yout))),"max_reverse_admittance_S":float(np.max(abs(reverse)))}
                res["sampled_stage_summaries"].append(stage_sum)
                for k in range(len(f)):
                    rows.append([g,temp,rail,float(f[k]),float(h[k].real),float(h[k].imag),float(yin[k].real),float(yin[k].imag),float(yout[k].real),float(yout[k].imag),float(reverse[k].real),float(reverse[k].imag)])
                save()
        with (OUT/"r22_stage_yparameters.csv").open("w",newline="") as f:
            w=csv.writer(f);w.writerow(["g_S","temp_C","rail_V","f_Hz","transfer_re_S","transfer_im_S","input_Y_re_S","input_Y_im_S","output_Y_re_S","output_Y_im_S","reverse_Y_re_S","reverse_Y_im_S"]);w.writerows(rows)
        # A separate transient and DC/noise engine check; no quantitative certification from return codes.
        b=follower(27,5).split(".ac")[0]
        for tag,deck in [
            ("vendor_follower_transient",b.replace("DC 0 AC 1","PULSE(0 0.1 1u 10n 10n 2u 5u)")+".tran 5n 10u\n.save v(fb)\n.end\n"),
            ("vendor_follower_dc",b+".dc Vin -1 1 0.05\n.save v(fb)\n.end\n"),
            ("vendor_follower_noise",b+".noise v(fb) Vin dec 10 1k 20k\n.end\n")]:
            rec,z=run(p,tag,deck,good,analysis="other")
            res["additional_checks"].append(rec)
        res["status"]="ORIGINAL VENDOR MODEL EXECUTED; sampled candidate tests, not robust full-board qualification"
except Exception as exc:
    res["status"]="BLOCKED OR PARTIAL";res["error"]=repr(exc)
save()
print("R22_VENDOR_SUMMARY",json.dumps({k:v for k,v in res.items() if k not in ("stage_cases","sampled_stage_summaries")},default=float))
if res["sampled_stage_summaries"]:
    z=res["sampled_stage_summaries"]
    print("R22_STAGE_SUMMARY",json.dumps({"completed_stage_pairs":len(z),"stage_runs":len(res["stage_cases"]),"max_uncompensated_relative_complex_error":max(x["max_uncompensated_relative_complex_error"] for x in z),"max_sampled_gain_normalized_single_pole_residual":max(x["max_sampled_gain_normalized_single_pole_residual"] for x in z),"max_input_admittance_S":max(x["max_input_admittance_S"] for x in z),"max_output_admittance_S":max(x["max_output_admittance_S"] for x in z),"max_reverse_admittance_S":max(x["max_reverse_admittance_S"] for x in z)},default=float))

"""Physical copper preserved. Supply local custom footprints; fix visible silk.
Native DRC is not ERC, footprint dimensional approval or EM qualification."""
import pcbnew as p
from pathlib import Path
import json,os,subprocess
d=Path("evidence").resolve(); d.mkdir(exist_ok=True); lib=d/"R24.pretty";lib.mkdir(exist_ok=True)
b=p.LoadBoard("research/nhse-r24/R24_node_card_candidate.kicad_pcb")
def pt(x,y):return p.VECTOR2I(p.FromMM(x),p.FromMM(y))
for f in b.GetFootprints():
    ref=f.Reference(); ref.SetTextSize(pt(.85,.85));ref.SetTextThickness(p.FromMM(.14))
    pos=f.GetPosition();x=p.ToMM(pos.x);y=p.ToMM(pos.y)
    name=f.GetReference()
    if name.startswith(("IN","OUT")):ref.SetPosition(pt(x,y-2.6))
    elif name=="PPLUS":ref.SetPosition(pt(x+4,y))
    elif name=="PMINUS":ref.SetPosition(pt(x,y-3.4))
    # Preserve readable silk and actual copper; library definition is based on this prototype.
    # The convenience wrapper fails to select a plugin for an empty directory.
    # Generate independent project-local modules from the original board's
    # literal footprint blocks, keeping every pad coordinate/dimension.
    import re
    source=Path("research/nhse-r24/R24_node_card_candidate.kicad_pcb").read_text()
    pattern=r'(?m)^\(footprint "R24:'+re.escape(name)+r'"[^\n]*\n(?:[^\n]*\n)*?^\)'
    match=re.search(pattern,source);assert match,name
    mod=match.group(0).replace('"R24:'+name+'"','"'+name+'"',1)
    mod=re.sub(r'\(at [-\d.]+ [-\d.]+\) \(tstamp [a-f0-9-]+\)', '',mod,count=1)
    mod=re.sub(r'\s*\(net \d+ "[^"]*"\)','',mod)
    mod=mod.replace('(fp_text reference "'+name+'"','(fp_text reference "REF**"',1)
    mod=mod.replace('(size 0.7 0.7) (thickness 0.12)','(size 0.85 0.85) (thickness 0.14)',1)
    if name.startswith(("IN","OUT")):mod=mod.replace('(at 0 -2) (layer "F.SilkS")','(at 0 -2.6) (layer "F.SilkS")',1)
    elif name=="PPLUS":mod=mod.replace('(at 0 -2) (layer "F.SilkS")','(at 4 0) (layer "F.SilkS")',1)
    elif name=="PMINUS":mod=mod.replace('(at 0 -2) (layer "F.SilkS")','(at 0 -3.4) (layer "F.SilkS")',1)
    mod=mod.replace('(footprint "'+name+'"','(footprint "'+name+'" (version 20240108) (generator pcbnew)',1)
    (lib/(name+".kicad_mod")).write_text(mod+"\n")
(d/"fp-lib-table").write_text('(fp_lib_table\n (version 7)\n (lib (name "R24")(type "KiCad")(uri "${KIPRJMOD}/R24.pretty")(options "")(descr "Project-local prototype pads, not vendor land-pattern qualification"))\n)\n')
p.ZONE_FILLER(b).Fill(b.Zones())
board=d/"R25_node_card.kicad_pcb";p.SaveBoard(str(board),b)
os.environ["KIPRJMOD"]=str(d)
q=subprocess.run(["kicad-cli","pcb","drc","--format","json","--exit-code-violations","-o",str(d/"drc.json"),str(board)],capture_output=True,text=True,env=os.environ)
(d/"drc.log").write_text(q.stdout+"\n"+q.stderr)
print(q.stdout,q.stderr)
r={"rc":q.returncode,"footprints":len(list(b.GetFootprints())),"pads":sum(len(list(f.Pads())) for f in b.GetFootprints()),"tracks_and_vias":len(list(b.GetTracks())),"library_count":len(list(lib.glob("*.kicad_mod")))}
if (d/"drc.json").exists():
    from collections import Counter
    j=json.loads((d/"drc.json").read_text());v=j["violations"]
    r.update(unconnected=len(j["unconnected_items"]),types=dict(Counter(x["type"] for x in v)),severity=dict(Counter(x["severity"] for x in v)))
(d/"summary.json").write_text(json.dumps(r,indent=2)); print("R25_DRC",json.dumps(r))

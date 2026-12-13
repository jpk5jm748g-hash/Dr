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
    elif name in ("PPLUS","PMINUS"):ref.SetPosition(pt(x,y-3.4))
    # Preserve readable silk and actual copper; library definition is based on this prototype.
    p.FootprintSave(str(lib),f)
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

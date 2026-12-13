"""Exact reconstruction of the five archived R25/R26 candidate board files."""
from pathlib import Path
import hashlib,sys
out=Path(sys.argv[1] if len(sys.argv)>1 else 'r27_native_inputs');out.mkdir(parents=True,exist_ok=True)
layers=' (layers (0 "F.Cu" signal) (31 "B.Cu" signal) (34 "B.Paste" user) (35 "F.Paste" user) (36 "B.SilkS" user "B.Silkscreen") (37 "F.SilkS" user "F.Silkscreen") (38 "B.Mask" user) (39 "F.Mask" user) (44 "Edge.Cuts" user) (49 "F.Fab" user))'
def start(g):return [f'(kicad_pcb (version 20240108) (generator "{g}")',' (general (thickness 1.6)) (paper "A4")',layers,' (setup (pad_to_mask_clearance 0))']
expected={'r26_ground_star_TEMPLATE.kicad_pcb':'201b64c5900950ad4c9372dfd17203e99e7bb84b2eb8cb1a63d26a95508b1b37','r26_link_terminal_TEMPLATE.kicad_pcb':'11d228065f7574871bea442ecc340548d5f5d130eeb1231ffdd070b012d3befe','r26_module_terminal_TEMPLATE.kicad_pcb':'1b29154f8d8cbc2bacbf6e3f5a3dd03f7dd89edd1de3233a3d866028a170d3b6','r25_rx_terminal_DRAFT.kicad_pcb':'e6ed56acfe5a6bcad3660c344f7c2d23a9123121f71aec8107fbc0a99f1181f5','r25_tx_terminal_DRAFT.kicad_pcb':'dd285f7605a0375beef2c9b2e4e1d1d2e72b1e49fe6bbe2833b4eadc31e5cc5c'}
def finish(lines,name,w,h):
    lines+=[f' (gr_rect (start 0 0) (end {w} {h}) (stroke (width 0.05) (type default)) (fill none) (layer "Edge.Cuts"))',')'];p=out/name;p.write_text('\n'.join(lines)+'\n');actual=hashlib.sha256(p.read_bytes()).hexdigest();assert actual==expected[name],(name,actual,expected[name]);print(actual,name)
def fp(lines,label,x,y,n,name):
    lines.append(f' (footprint "R26:External_terminal" (layer "F.Cu") (at {x:.3f} {y:.3f}) (property "Reference" "{label}" (at 0 -1.4) (layer "F.Fab") (effects (font (size 0.8 0.8) (thickness 0.12)))) (property "Value" "EXTERNAL" (at 0 1.4) (layer "F.Fab") (effects (font (size .8 .8) (thickness .12)))) (pad "1" thru_hole circle (at 0 0) (size 1.6 1.6) (drill 0.8) (layers "*.Cu" "*.Mask") (net {n} "{name}")))')
def seg(lines,x,y,u,v,n):lines.append(f' (segment (start {x:.3f} {y:.3f}) (end {u:.3f} {v:.3f}) (width 1) (layer "B.Cu") (net {n}))')
for name,ns,ng in [('module',9,5),('link',4,1)]:
    lines=start('R26_terminal_template')+[' (net 1 "GND")']+[f' (net {k+2} "N{k+1:02d}")' for k in range(64)]
    for l in range(64):
        c,r=divmod(l,32);x=10+40*c;y=5+2.54*2*r;gy=y+2.54;tr=x-5
        for t,slots,yy,nn,nm in [('S',ns,y,l+2,f'N{l+1:02d}'),('G',ng,gy,1,'GND')]:
            for k in range(1,slots+1):fp(lines,f'N{l+1:02d}_{t}{k}',x+3*(k-1),yy,nn,nm)
            end=x+3*(slots-1)
            if t=='G':seg(lines,tr,yy,end,yy,nn)
            elif slots>1:seg(lines,x,yy,end,yy,nn)
    for x in (5,45):seg(lines,x,7.54,x,169,1)
    seg(lines,5,169,45,169,1);fp(lines,'GTIE',5,169,1,'GND')
    finish(lines,f'r26_{name}_terminal_TEMPLATE.kicad_pcb',90,174)
lines=start('R26_terminal_template')+[' (net 1 "GND")']
for k in range(128):
    y,x=divmod(k,16);fp(lines,f'G{k+1:03d}',5+5*x,5+5*y,1,'GND')
for y in range(8):seg(lines,5,5+5*y,80,5+5*y,1)
seg(lines,5,5,5,40,1);finish(lines,'r26_ground_star_TEMPLATE.kicad_pcb',85,45)
ys=[15,30,45,60,75];netnames=['EXT1','EXT2','COPY1','COPY2','GND']
pairs=[(0,1),(2,3),(0,3),(1,2),(0,4),(1,4),(2,4),(3,4)]
for stage,kinds in [('tx','CCLLCCLL'),('rx','LLCCLLCC')]:
    lines=start('R25_terminal_candidate')+[f' (net {k+1} "{name}")' for k,name in enumerate(netnames)]
    def foot(ref,pins):
        x,y,net=pins[0];lines.append(f' (footprint "R25:External_terminal" (layer "F.Cu") (at {x} {y}) (property "Reference" "{ref}" (at 0 -3) (layer "F.SilkS") (effects (font (size 1 1) (thickness 0.15)))) (property "Value" "EXTERNAL" (at 0 3) (layer "F.Fab") (effects (font (size 1 1) (thickness 0.15))))')
        for p,(xx,yy,k) in enumerate(pins):lines.append(f' (pad "{p+1}" thru_hole circle (at {xx-x} {yy-y}) (size 2.5 2.5) (drill 1) (layers "*.Cu" "*.Mask") (net {k+1} "{netnames[k]}"))')
        lines.append(' )')
    for k,y in enumerate(ys):
        foot(f'P{k+1}',[(8,y,k)]);lines.append(f' (segment (start 8 {y}) (end 100 {y}) (width 1.5) (layer "B.Cu") (net {k+1}))')
    for k,(i,j) in enumerate(pairs):
        x=20+10*k;foot(kinds[k]+str(k+1),[(x,ys[i],i),(x,ys[j],j)])
    finish(lines,f'r25_{stage}_terminal_DRAFT.kicad_pcb',110,90)

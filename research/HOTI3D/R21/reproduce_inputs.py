"""Private HOTI3D R21: recreate R20/R19 reference inputs; no hardware qualification.
Generate the 1344-node reference circuit and the isolated receiver coupon.
"""
import math, pathlib
from fractions import Fraction as F
out=pathlib.Path("hoti_r21_results");out.mkdir(exist_ok=True)
f0=100000.; w=2*math.pi*f0; alpha=1/(8*w)
nx,ny,nz=8,7,6; n=4*nx*ny*nz
def ix(z,x,a,y,b):return z*224+(2*x+a)*14+2*y+b
edges=[]
for z in range(nz):
 for x in range(nx):
  for y in range(ny):
   for b in range(2):
    if 0<x<nx-1:edges.append((ix(z,x,0,y,b),ix(z,x,1,y,b),F(1,4)))
    if x+1<nx:edges.append((ix(z,x,1,y,b),ix(z,x+1,0,y,b),F(1)))
   for a in range(2):
    sign=(-1)**a
    if 0<y<ny-1:edges.append((ix(z,x,a,y,0),ix(z,x,a,y,1),sign*F(7,20)))
    if y+1<ny:edges.append((ix(z,x,a,y,1),ix(z,x,a,y+1,0),sign*F(11,10)))
   for a in range(2):
    for b in range(2):edges.append((ix(z,x,a,y,b),ix((z+1)%nz,x,a,y,b),F(2,25)))
corners={ix(z,x,a,y,b) for z in range(6) for x,a in [(0,0),(7,1)] for y,b in [(0,0),(6,1)]}
sums={"C":[F(0)]*n,"L":[F(0)]*n};parts=[]
for i,j,h in edges:
 kind="C" if h<0 else "L";a=abs(h);parts.append((kind,i,j,a));sums[kind][i]+=a;sums[kind][j]+=a
for i in range(n):
 for kind in ["C","L"]:parts.append((kind,i,-1,F(2 if i in corners else 4)-sums[kind][i]))
assert len(parts)==6180 and len(corners)==24 and all(a>0 for kind,i,j,a in parts)
s=["HOTI R19 nominal reference Q500; private scenario","Vsrc src 0 AC 1","Rsrc src n0 50","Rload n672 0 50"]
for k,(kind,i,j,a) in enumerate(parts):
 a=float(a);v=alpha*a if kind=="C" else 1/(w*w*alpha*a)
 s.extend([f"Rser{k} n{i} m{k} {1/(w*alpha*a*500):.17g}",f"{kind}{k} m{k} "+("0" if j<0 else f"n{j}")+f" {v:.17g}"])
s+=[".ac lin 1 100k 100k",".print ac vr(n672) vi(n672)",".end"]
(out/"full_Q500.cir").write_text("\n".join(s)+"\n")
# R20 coupon, same fixed-frequency linearized scenario.
za=complex(2.6445010865982215,94.25696566196099);C=33e-9
s=["R20 isolated receiver coupon","Vsrc src 0 AC 1","Rsrc src n0 50","Rload n3 0 50"]
for k in range(6):
 s.extend([f"Ra{k} n{k} m{k} {za.real}",f"La{k} m{k} n{(k+1)%6} {za.imag/w}",f"Rc{k} n{k} c{k} {1/(w*C*1000)}",f"Cg{k} c{k} 0 {C}"])
s+=[".ac lin 1 100k 100k",".print ac vr(n3) vi(n3)",".end"]
(out/"coupon_33nF.cir").write_text("\n".join(s)+"\n")
# Reproduce R20 candidate land/track geometry. No connector or component qualification.
pts=[(15,20),(50,20),(85,20),(85,60),(50,60),(15,60)]
fp=[];tracks=[];vias=[]
def track(net,a,b):tracks.append((net,a,b))
def put(ref,kind,pa,pb,wh,na,nb):fp.append((ref,kind,pa,pb,wh,na,nb))
for k,a in enumerate(pts):
 b=pts[(k+1)%6];dx,dy=b[0]-a[0],b[1]-a[1];L=abs(dx)+abs(dy);ex,ey=dx/L,dy/L;mx,my=(a[0]+b[0])/2,(a[1]+b[1])/2
 pa=(mx-4.75*ex,my-4.75*ey);pb=(mx+4.75*ex,my+4.75*ey)
 put(f"L{k+1}","L",pa,pb,(3,5.5) if dx else (5.5,3),f"N{k}",f"N{(k+1)%6}")
 track(f"N{k}",a,pa);track(f"N{(k+1)%6}",pb,b)
for k,(x,y) in enumerate(pts):
 sign=-1 if y==20 else 1;pa=(x,y+9*sign);pb=(x,y+12.3*sign);gp=(x,y+15*sign)
 put(f"C{k+1}","C",pa,pb,(1.5,1.1),f"N{k}","GND");track(f"N{k}",(x,y),pa);track("GND",pb,gp);vias.append(gp)
for k,x,y,sign in [(0,15,20,-1),(3,85,60,1)]:
 pa=(x+9*sign,y);pb=(pa[0],y+5*(1 if k==0 else -1))
 put("P1" if k==0 else "P2","P",pa,pb,(2,2),f"N{k}","GND");track(f"N{k}",(x,y),pa);vias.append(pb)
nets={"GND":1,**{f"N{k}":k+2 for k in range(6)}}
lines=['(kicad_pcb (version 20240108) (generator "private_coupon")',' (general (thickness 1.6)) (paper "A4")',' (layers (0 "F.Cu" signal) (31 "B.Cu" signal) (34 "B.Paste" user) (35 "F.Paste" user) (36 "B.SilkS" user "B.Silkscreen") (37 "F.SilkS" user "F.Silkscreen") (38 "B.Mask" user) (39 "F.Mask" user) (44 "Edge.Cuts" user))',' (setup (pad_to_mask_clearance 0))']
for name,num in nets.items():lines.append(f' (net {num} "{name}")')
for ref,kind,pa,pb,wh,na,nb in fp:
 mx=(pa[0]+pb[0])/2;my=(pa[1]+pb[1])/2
 lines.append(f' (footprint "R20:{kind}_candidate" (layer "F.Cu") (at {mx:.5f} {my:.5f}) (property "Reference" "{ref}" (at 0 -3) (layer "F.SilkS") (effects (font (size 1 1) (thickness 0.15)))) (property "Value" "{kind}" (at 0 3) (layer "F.SilkS") (effects (font (size 1 1) (thickness 0.15))))')
 for p,xy,net in [("1",pa,na),("2",pb,nb)]:lines.append(f' (pad "{p}" smd rect (at {xy[0]-mx:.5f} {xy[1]-my:.5f}) (size {wh[0]} {wh[1]}) (layers "F.Cu" "F.Paste" "F.Mask") (net {nets[net]} "{net}"))')
 lines.append(" )")
for net,a,b in tracks:lines.append(f' (segment (start {a[0]} {a[1]}) (end {b[0]} {b[1]}) (width 1) (layer "F.Cu") (net {nets[net]}))')
for x,y in vias:lines.append(f' (via (at {x} {y}) (size 1.2) (drill 0.6) (layers "F.Cu" "B.Cu") (net 1))')
lines+=[' (gr_rect (start 0 0) (end 100 80) (stroke (width 0.05) (type default)) (fill none) (layer "Edge.Cuts"))',' (zone (net 1) (net_name "GND") (layer "B.Cu") (hatch edge 0.5) (connect_pads (clearance 0.5)) (min_thickness 0.25) (fill yes (thermal_gap 0.5) (thermal_bridge_width 0.5)) (polygon (pts (xy 1 1) (xy 99 1) (xy 99 79) (xy 1 79))))',')']
(out/"coupon_DRAFT.kicad_pcb").write_text("\n".join(lines)+"\n")
assert len(fp)==14 and len(vias)==8
# Exact R21 power certificate.
t=F(2,25);eps=F(1,2000);q=F(1,500);p=F(1,1000);a=F(33,15992)
dq=F(543,50)*a+2*p;k=p*p/(t-dq);d=F(104,25)*a+2*p+k
amp=1-6*q/(t*(1-eps))-F(3,2)/t*(p+k+d*d/(t-d));low=amp*amp
assert dq<t and d<t and amp>0 and low>F(640747,1000000)
print("nodes",n,"branches",len(parts),"exact lower",low,float(low))

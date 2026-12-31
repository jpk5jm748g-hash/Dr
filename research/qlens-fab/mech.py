"""Solid models of the plasma cells M9 (30 GHz) and M2 (780 nm) with the dimensions of Figs. 2.3 and 2.6; STEP and DXF; volumes compared with formulas."""
import cadquery as cq, math, ezdxf
pi=math.pi
def ring(ri,ro,z0,z1): return cq.Workplane('XY').workplane(offset=z0).circle(ro).circle(ri).extrude(z1-z0) if ri>0 else cq.Workplane('XY').workplane(offset=z0).circle(ro).extrude(z1-z0)
def chk(n,s,v): V=s.val().Volume(); print('VOL',n,round(V,4),round(v,4),'ok' if abs(V-v)<1e-6*v else 'DIFF')
# M9 : z = optical axis
body=ring(30,62,-5,5)
for s in(1,-1):
    a,b=sorted((s*2.9,s*5)); body=body.cut(ring(32.2,35.8,a,b))
body=body.cut(ring(39.5,44.5,-3,5))                              # coil slot, open to one side
vb=pi*(62**2-30**2)*10-2*pi*(35.8**2-32.2**2)*2.1-pi*(44.5**2-39.5**2)*8; chk('ring with grooves',body,vb)
for k in range(8):  body=body.cut(cq.Workplane('XY').circle(.5).extrude(40).rotate((0,0,0),(0,1,0),90).translate((29,0,1.5)).rotate((0,0,0),(0,0,1),45*k).intersect(ring(29,38,-5,5)))
for k in range(16): body=body.cut(cq.Workplane('XY').circle(.75).extrude(40).rotate((0,0,0),(0,1,0),90).translate((29,0,-1.5)).rotate((0,0,0),(0,0,1),11.25+22.5*k).intersect(ring(29,38,-5,5)))
for k in range(8):  body=body.cut(cq.Workplane('XY').center(55*math.cos(math.radians(22.5+45*k)),55*math.sin(math.radians(22.5+45*k))).circle(2.75).extrude(30,both=True))
win=[ring(0,48,5,10.13),ring(0,48,-10.13,-5)]; chk('window',win[0],pi*48**2*5.13)
def flange(s):
    f=ring(42,62,10.13,15).union(ring(50,62,5,10.13)); 
    for k in range(8): f=f.cut(cq.Workplane('XY').center(55*math.cos(math.radians(22.5+45*k)),55*math.sin(math.radians(22.5+45*k))).circle(2.75).extrude(30))
    return f if s>0 else f.mirror('XY')
fl=[flange(1),flange(-1)]; chk('flange',fl[0],pi*(62**2-42**2)*4.87+pi*(62**2-50**2)*5.13-8*pi*2.75**2*10)
coil=ring(40,44,-2,2).cut(cq.Workplane('XY').center(0,42).rect(3.2,6).extrude(10,both=True)); seal=[cq.Workplane('XZ').center(34,s*3.95).circle(1.31).revolve(360,(-34,0,0),(-34,1,0)) for s in(1,-1)]
asm=cq.Assembly(name='QLENS_M9')
for n,o,c in [('ring_alumina',body,(.9,.9,.95)),('window_1',win[0],(.7,.85,.95)),('window_2',win[1],(.7,.85,.95)),('flange_1',fl[0],(.7,.7,.7)),('flange_2',fl[1],(.7,.7,.7)),('coil',coil,(.85,.55,.35)),('seal_1',seal[0],(.2,.2,.2)),('seal_2',seal[1],(.2,.2,.2))]: asm.add(o,name=n,color=cq.Color(*c))
asm.save('QLENS_M9_30GHz_cell.step')
parts=dict(ring=body,window_1=win[0],window_2=win[1],flange_1=fl[0],flange_2=fl[1],coil=coil,seal_1=seal[0],seal_2=seal[1]); K=list(parts)
for a in range(len(K)):
    for b in range(a+1,len(K)):
        try: v=parts[K[a]].intersect(parts[K[b]]).val().Volume()
        except Exception: v=0.
        if v>1e-6: print('OVERLAP',K[a],K[b],round(v,3))
# M2
half=lambda s:cq.Workplane('XY').box(7,3.5,10).translate((0,s*1.75,0)).cut(cq.Workplane('XY').circle(.5).extrude(20,both=True))
hs=[half(1),half(-1)]
for z in(3,-3): hs=[h.cut(cq.Workplane('XY').box(.4,20,.4).translate((0,10,z))) if k==0 else h for k,h in enumerate(hs)]
chk('sapphire half without slots',half(1),7*3.5*10-pi*.25/2*10)
el=[ring(.8,3.5,5,8),ring(.8,3.5,-8,-5)]; ap=[ring(.6,8.5,8,9.2),ring(.6,8.5,-9.2,-8)]
hol=ring(0,8.5,-8,8).cut(cq.Workplane('XY').box(7,7,10)).cut(ring(0,3.5,5,8)).cut(ring(0,3.5,-8,-5))
for k in range(4): hol=hol.cut(cq.Workplane('XY').center(6.6*math.cos(math.radians(45+90*k)),6.6*math.sin(math.radians(45+90*k))).circle(.8).extrude(20,both=True))
for z in(3,-3): hol=hol.cut(cq.Workplane('XY').box(.4,20,.4).translate((0,10,z)))
as2=cq.Assembly(name='QLENS_M2')
for n,o,c in [('sapphire_1',hs[0],(.7,.85,.95)),('sapphire_2',hs[1],(.7,.85,.95)),('electrode_1',el[0],(.8,.5,.3)),('electrode_2',el[1],(.8,.5,.3)),('holder',hol,(.95,.92,.85)),('aperture_1',ap[0],(.8,.8,.8)),('aperture_2',ap[1],(.8,.8,.8))]: as2.add(o,name=n,color=cq.Color(*c))
as2.save('QLENS_M2_780nm_cell.step')
P2=dict(s1=hs[0],s2=hs[1],e1=el[0],e2=el[1],h=hol,a1=ap[0],a2=ap[1]); K=list(P2)
for a in range(len(K)):
    for b in range(a+1,len(K)):
        try: v=P2[K[a]].intersect(P2[K[b]]).val().Volume()
        except Exception: v=0.
        if v>1e-6: print('OVERLAP M2',K[a],K[b],round(v,4))
for f in('QLENS_M9_30GHz_cell.step','QLENS_M2_780nm_cell.step'):
    r=cq.importers.importStep(f); bb=r.val().BoundingBox() if len(r.vals())==1 else cq.Compound.makeCompound(r.vals()).BoundingBox(); print('READ',f,'solids',r.solids().size(),'box',round(bb.xlen,3),round(bb.ylen,3),round(bb.zlen,3))
d=ezdxf.new(units=4); m=d.modelspace()
for n in('RING','WINDOW','FLANGE','COIL','SEAL','AXIS'): d.layers.add(n)
sect={'RING':[[(-5,30),(5,30),(5,32.2),(2.9,32.2),(2.9,35.8),(5,35.8),(5,39.5),(-3,39.5),(-3,44.5),(5,44.5),(5,62),(-5,62),(-5,35.8),(-2.9,35.8),(-2.9,32.2),(-5,32.2)]],'WINDOW':[[(5,0),(10.13,0),(10.13,48),(5,48)],[(-5,0),(-10.13,0),(-10.13,48),(-5,48)]],'FLANGE':[[(5,50),(10.13,50),(10.13,42),(15,42),(15,62),(5,62)],[(-5,50),(-10.13,50),(-10.13,42),(-15,42),(-15,62),(-5,62)]],'COIL':[[(-2,40),(2,40),(2,44),(-2,44)]]}
for n,L in sect.items():
    for p in L: m.add_lwpolyline(p,close=True,dxfattribs={'layer':n})
for s in(1,-1): m.add_circle((s*3.95,34),1.31,dxfattribs={'layer':'SEAL'})
m.add_line((-25,0),(25,0),dxfattribs={'layer':'AXIS'}); d.saveas('QLENS_M9_section.dxf'); print('DXF audit errors',len(d.audit().errors))

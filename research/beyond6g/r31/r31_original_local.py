#!/usr/bin/env python3
"""Private R31 original-O CAD and bounded LOCAL Maxwell diagnostic.
NOT an outgoing two-centre solution. No computed Z is a certified device reaction.
Requires GitHub-verified gmsh 4.15.2 / ngsolve 6.2.2608.
Geometry uses millimetres to avoid small CAD tolerances; physical q uses SI scaling.
"""
import argparse, json, math, pathlib
import gmsh
import numpy as np
from netgen.read_gmsh import ReadGmsh
import ngsolve as ng

p=argparse.ArgumentParser(); p.add_argument('--out',type=pathlib.Path,default=pathlib.Path('diagnostic'))
p.add_argument('--side',choices=['T','R'],default='T'); p.add_argument('--h-mm',type=float,default=12.)
p.add_argument('--max-dofs',type=int,default=80000); p.add_argument('--f-GHz',type=float,default=300.)
p.add_argument('--cad-only',action='store_true'); args=p.parse_args()
assert 250 <= args.f_GHz <= 350 and args.h_mm>0 and args.max_dofs>0
args.out.mkdir(parents=True,exist_ok=True)
side=args.side; holes=[(65 if side=='T' else -65,0,0),(0,65,0)]
ports=[((50.,0.,0.),(0,0,1)),(((0.,50.,0.) if side=='T' else (50*math.cos(.4),50*math.sin(.4),0.)),(0,1,0))]
report={'scope':'LOCAL truncation with first-order impedance boundary; coarse diagnostic only; no exact outgoing mutual coupling',
        'side':side,'f_GHz':args.f_GHz,'h_max_mm':args.h_mm,'device_certificate':'NOT_CLOSED'}
def write(): (args.out/'status.json').write_text(json.dumps(report,indent=2)+'\n')
write(); gmsh.initialize()
try:
    gmsh.model.add('original_O_'+side); o=gmsh.model.occ
    sphere=(3,o.addSphere(0,0,0,100)); outer=(3,o.addTorus(0,0,0,50,15)); inner=(3,o.addTorus(0,0,0,50,14))
    wall,_=o.cut([outer],[inner],removeObject=True,removeTool=False)
    apertures=[(3,o.addSphere(*c,3)) for c in holes]
    metal,_=o.cut(wall,apertures,removeObject=True,removeTool=True)
    vac,_=o.cut([sphere],metal+[inner],removeObject=True,removeTool=False)
    o.remove(metal,recursive=True)
    balls=[(3,o.addSphere(*c,.5)) for c,_ in ports]
    inp=[inner]+vac; _,maps=o.fragment(inp,balls,removeObject=True,removeTool=True);o.synchronize()
    tagset=lambda seq:{t for d,t in seq if d==3}
    source=[tagset(maps[len(inp)+j]) for j in range(2)]
    allsrc=set.union(*source); cavity=tagset(maps[0])-allsrc
    vacuum=set.union(*(tagset(m) for m in maps[1:len(inp)]))-allsrc-cavity
    groups={'cavity':cavity,'vacuum':vacuum,'source0':source[0],'source1':source[1]}
    assert all(groups.values()) and sum(map(len,groups.values()))==len(set.union(*groups.values()))
    assert set.union(*groups.values())=={t for _,t in gmsh.model.getEntities(3)}
    for name,ts in groups.items(): gmsh.model.addPhysicalGroup(3,sorted(ts),name=name)
    counts={}
    for ts in groups.values():
        for t in ts:
            for d,s in gmsh.model.getBoundary([(3,t)],combined=False,oriented=False):
                if d==2: counts[s]=counts.get(s,0)+1
    faces={'interface':[],'pec':[],'outer':[]}
    for s,cnt in counts.items():
        assert cnt in (1,2)
        box=gmsh.model.getBoundingBox(2,s)
        kind='interface' if cnt==2 else ('outer' if min(box[j+3]-box[j] for j in range(3))>190 else 'pec')
        faces[kind].append(s)
    assert all(faces.values())
    for name,ss in faces.items(): gmsh.model.addPhysicalGroup(2,ss,name=name)
    report.update({'CAD_volume_tags':{k:sorted(v) for k,v in groups.items()},'CAD_surface_tags':faces,'CAD_only':args.cad_only})
    gmsh.write(str(args.out/'domain.brep'));write()
    if args.cad_only: raise SystemExit(0)
    gmsh.option.setNumber('Mesh.MeshSizeMin',.15);gmsh.option.setNumber('Mesh.MeshSizeMax',args.h_mm)
    for ss in source:
        points=gmsh.model.getBoundary([(3,t) for t in ss],combined=False,oriented=False,recursive=True)
        gmsh.model.mesh.setSize([(d,t) for d,t in points if d==0],.2)
    gmsh.option.setNumber('Mesh.MshFileVersion',2.2);gmsh.option.setNumber('Mesh.Binary',0)
    gmsh.model.mesh.generate(3);gmsh.write(str(args.out/'domain.msh'))
finally: gmsh.finalize()
mesh=ng.Mesh(ReadGmsh(str(args.out/'domain.msh')));ng.SetNumThreads(2)
assert {'pec','outer','interface'}.issubset(set(mesh.GetBoundaries()))
assert set(groups).issubset(set(mesh.GetMaterials()))
fes=ng.HCurl(mesh,order=1,complex=True,dirichlet='pec');report.update({'dofs':fes.ndof,'tetrahedra':mesh.ne,'materials':list(mesh.GetMaterials()),'boundaries':list(mesh.GetBoundaries())});write()
if fes.ndof>args.max_dofs:
    report['diagnostic']='SKIPPED_DOF_CAP';write();raise SystemExit(0)
u,v=fes.TnT(); om=2*np.pi*args.f_GHz*1e9; c=299792458.; mu=4*np.pi*1e-7; eps=1/(mu*c*c); scale=.001
k=om/c*scale; e=1+1j*.01/(om*eps)
epsc=mesh.MaterialCF({'cavity':e,'source0':e,'source1':e},default=1)
a=ng.BilinearForm(fes);a+=(ng.InnerProduct(ng.curl(u),ng.curl(v))-k*k*epsc*ng.InnerProduct(u,v))*ng.dx
# Approximate first-order outgoing condition, not exact DtN.
a+=-1j*k*ng.InnerProduct(u.Trace(),v.Trace())*ng.ds('outer');a.Assemble()
I8=sum((-1)**j*math.comb(8,j)/(2*j+3) for j in range(9))
Q=[]
for center,d in ports:
    rad2=(ng.x-center[0])**2+(ng.y-center[1])**2+(ng.z-center[2])**2
    Q.append((.001/(4*np.pi*.5**3*I8))*(1-rad2/.25)**8*ng.CoefficientFunction(d))
inv=a.mat.Inverse(fes.FreeDofs(),inverse='umfpack'); ids=np.array(list(fes.FreeDofs()),dtype=bool)
Z=np.zeros((2,2),complex); residual=[]
for j in range(2):
    rhs=ng.LinearForm(fes);rhs+=(1j*om*mu/scale)*ng.InnerProduct(Q[j],v)*ng.dx('source'+str(j),bonus_intorder=20);rhs.Assemble()
    E=ng.GridFunction(fes);E.vec.data=inv*rhs.vec
    rr=rhs.vec.CreateVector();rr.data=rhs.vec-a.mat*E.vec
    residual.append(float(np.linalg.norm(rr.FV().NumPy()[ids])/np.linalg.norm(rhs.vec.FV().NumPy()[ids])))
    for i in range(2): Z[i,j]=-ng.Integrate(ng.InnerProduct(Q[i],E),mesh,definedon=mesh.Materials('source'+str(i)),order=22)
report.update({'diagnostic':'COMPUTED_UNCERTIFIED_LOCAL','relative_free_dof_residual':residual,'local_Z_ohm_real':Z.real.tolist(),'local_Z_ohm_imag':Z.imag.tolist(),'nominal_k_h_max':k*args.h_mm,'two_centre_transfer':None,'continuous_residual':None});write()
print(json.dumps(report,indent=2))

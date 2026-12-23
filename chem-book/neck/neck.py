"""Peak field in the 3D square neck (slabs 1x1x1/4, neck 1/2x1/2x1/2) with every neck edge rounded to radius r. P2 finite elements."""
import gmsh,numpy as np,sys,json,time
from skfem import *;from skfem.models.poisson import laplace
import scipy.sparse.linalg as sl,pyamg
r=float(sys.argv[1]);k=float(sys.argv[2]);t0=time.time()   # k = elements per fillet radius
gmsh.initialize();gmsh.option.setNumber('General.Terminal',0);o=gmsh.model.occ
# one eighth: 0<x,y<1/2, 0<z<1/2 (z=0 mid-plane u=0, z=1/2 electrode)
a=.25
slab=o.addBox(0,0,a,.5,.5,.25);neck=o.addBox(0,0,0,a,a,a+.01);b,_=o.fuse([(3,slab)],[(3,neck)]);o.synchronize()
v=b[0][1];E=[]
for d,e in gmsh.model.getEntities(1):
    x0,y0,z0,x1,y1,z1=gmsh.model.getBoundingBox(1,e);n=lambda p,q:abs(p-q)<1e-4
    vert=n(x0,a) and n(x1,a) and n(y0,a) and n(y1,a) and z1-z0>.1
    h1=n(z0,a) and n(z1,a) and ((n(x0,a) and n(x1,a) and y0<.01 and n(y1,a)) or (n(y0,a) and n(y1,a) and x0<.01 and n(x1,a)))
    if vert or h1:E.append(e)
print('edges',E,flush=True);assert len(E)==3
o.fillet([v],E,[r]);o.synchronize()
F=[s for _,s in gmsh.model.getEntities(2) if gmsh.model.getType(2,s)!='Plane'];print('fillet faces',[(s,gmsh.model.getType(2,s)) for s in F],'vol',o.getMass(3,gmsh.model.getEntities(3)[0][1]),flush=True)
m=gmsh.model.mesh;fd=m.field.add('Distance');m.field.setNumbers(fd,'SurfacesList',F);m.field.setNumber(fd,'Sampling',200)
th=m.field.add('Threshold')
for q,w in (('InField',fd),('SizeMin',r/k),('SizeMax',.05),('DistMin',r*.3),('DistMax',.35)):m.field.setNumber(th,q,w)
m.field.setAsBackgroundMesh(th)
for q in('MeshSizeExtendFromBoundary','MeshSizeFromPoints','MeshSizeFromCurvature'):gmsh.option.setNumber('Mesh.'+q,0)
m.generate(3);m.setOrder(2);m.optimize('HighOrder')
tg,X,_=m.getNodes();idx=np.zeros(int(tg.max())+1,int);idx[tg.astype(int)]=np.arange(len(tg));X=X.reshape(-1,3).T
et,_,nt=m.getElements(3);T=idx[nt[list(et).index(11)].astype(int)].reshape(-1,10).T;gmsh.finalize()
T=T[[0,1,2,3,4,5,6,7,9,8]]  # gmsh -> skfem edge order (01,12,02,03,13,23)
used=np.unique(T);mp=np.full(X.shape[1],-1);mp[used]=np.arange(len(used));X=X[:,used];T=mp[T]
M=MeshTet2(X,T);print('tets',T.shape[1],'t',round(time.time()-t0),flush=True)
B=Basis(M,ElementTetP2(),intorder=4);K=laplace.assemble(B);D=B.doflocs
lo=np.where(abs(D[2])<1e-9)[0];hi=np.where(abs(D[2]-.5)<1e-9)[0];u=np.zeros(B.N);u[hi]=.5
I=np.setdiff1d(np.arange(B.N),np.r_[lo,hi]);A=K[I][:,I].tocsr();rhs=-(K[I]@u)
ml=pyamg.smoothed_aggregation_solver(A,max_coarse=500);c=[0]
x,info=sl.cg(A,rhs,rtol=1e-11,maxiter=800,M=ml.aspreconditioner(),callback=lambda _:c.__setitem__(0,c[0]+1));u[I]=x
E_=float(u@(K@u))*8;print('cg',info,c[0],'C',E_/1.0,flush=True)
# recovered gradient by patch averaging at vertices, and raw element values
P=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]],float).T;bs=Basis(M,ElementTetP2(),quadrature=(P,np.ones(4)/24));gr=bs.interpolate(u).grad
cg=np.asarray(gr);N=T[:4].T;W=np.zeros((3,X.shape[1]));cnt=np.zeros(X.shape[1])
for j in range(4):
    for d in range(3):np.add.at(W[d],N[:,j],cg[d][:,j])
    np.add.at(cnt,N[:,j],1)
ok=cnt>0;W=W[:,ok]/cnt[ok];mag=np.sqrt((W**2).sum(0));i=int(mag.argmax());raw=np.sqrt((cg**2).sum(0))
print('RESULT',json.dumps(dict(r=r,k=k,tets=int(T.shape[1]),dofs=int(B.N),C=E_,peak=float(mag[i]),peak_raw=float(raw.max()),at=X[:,ok][:,i].tolist(),mean_neck=E_/.25,sec=round(time.time()-t0))),flush=True)

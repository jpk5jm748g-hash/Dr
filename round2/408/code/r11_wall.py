"""Direct polygonal bore-wall P1 FEM and axial plug-flow coupling, not full 3D CFD."""
import json
import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
import r10_plant as p
D=p.DATA; F=p.FIG; centers=np.array([[50,50],[150,50],[250,50],[350,50]],float); R=.15

def kernel(nring,far,steps,layered=False):
    rad=R*np.geomspace(1,40/R,19 if nring<=32 else 27); theta=np.arange(nring)*2*np.pi/nring
    pts=np.concatenate([(c+rad[:,None,None]*np.stack((np.cos(theta),np.sin(theta)),axis=1)[None,:,:]).reshape(-1,2) for c in centers])
    gx,gy=np.meshgrid(np.linspace(0,400,round(400/far)+1),np.linspace(0,100,round(100/far)+1)); outer=np.stack([gx.ravel(),gy.ravel()],axis=1)
    dist=np.linalg.norm(outer[:,None,:]-centers[None,:,:],axis=2).min(axis=1); x=np.vstack([pts,outer[dist>=40.1]])
    tri=Delaunay(x).simplices; cc=x[tri].mean(1); tri=tri[(np.linalg.norm(cc[:,None,:]-centers[None,:,:],axis=2)>R*np.cos(np.pi/nring)).all(1)]
    xy=x[tri]; a=xy[:,1]-xy[:,0];b=xy[:,2]-xy[:,0];areas=np.abs(a[:,0]*b[:,1]-a[:,1]*b[:,0])/2; assert areas.min()>0
    ed,cnt=np.unique(np.sort(np.concatenate([tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]]]),axis=1),axis=0,return_counts=True); boundary=ed[cnt==1]; assert cnt.max()==2
    outer=(np.isclose(x[:,0],0)|np.isclose(x[:,0],400)|np.isclose(x[:,1],0)|np.isclose(x[:,1],100)); B=np.zeros((len(x),4));covered=np.all(outer[boundary],axis=1);perims=[]
    for j,c in enumerate(centers):
        mask=np.all(np.isclose(np.linalg.norm(x[boundary]-c,axis=2),R,rtol=0,atol=1e-8),axis=1);be=boundary[mask];assert len(be)==nring,(j,len(be));covered|=mask
        ll=np.linalg.norm(x[be[:,0]]-x[be[:,1]],axis=1);perims.append(float(ll.sum()))
        for k in [0,1]:np.add.at(B[:,j],be[:,k],ll/(2*ll.sum()))
    assert covered.all() and np.allclose(B.sum(0),1)
    grad=np.stack([xy[:,[1,2,0],1]-xy[:,[2,0,1],1],xy[:,[2,0,1],0]-xy[:,[1,2,0],0]],axis=-1)/(2*areas[:,None,None]); kval=np.where(xy.mean(1)[:,1]<50,1.8,3.6) if layered else np.full(len(tri),2.7)
    kl=areas[:,None,None]*kval[:,None,None]*np.einsum('tik,tjk->tij',grad,grad);K=coo_matrix((kl.ravel(),(np.repeat(tri,3,axis=1).ravel(),np.tile(tri,(1,3)).ravel())),shape=(len(x),len(x))).tocsc()
    mass=np.bincount(tri.ravel(),weights=np.repeat(areas*2.4e6/3,3),minlength=len(x));free=(~outer)&(mass>0);assert not np.any(B[~free]);K=K[free][:,free];Bf=B[free];C=mass[free]/(30*p.YEAR/steps); A=K+diags(C);lu=splu(A.tocsc());u=np.zeros_like(Bf);g=np.zeros((steps+1,4,4));res=0.;energy=0.
    for i in range(steps):
        rhs=C[:,None]*u+Bf;v=lu.solve(rhs);res=max(res,float(np.max(np.abs(A@v-rhs))));g[i+1]=Bf.T@v;energy=max(energy,float(np.max(np.abs(np.sum(C[:,None]*(v-u),axis=0)+np.sum(K@v,axis=0)-1))));u=v
    expected=400*100-4*nring*R*R*np.sin(2*np.pi/nring)/2;recip=float(np.max(np.abs(g-g.transpose(0,2,1))));assert abs(areas.sum()-expected)<1e-6 and res<1e-7 and energy<1e-6 and recip<1e-9
    meta=dict(nodes=int(free.sum()),triangles=len(tri),nring=nring,far_m=far,steps=steps,layered=layered,area_m2=float(areas.sum()),perimeters=perims,max_linear_residual=res,max_energy_balance_W_m=energy,reciprocity_error=recip,final_self=float(g[-1,1,1]),final_interference=float(g[-1,1,2]));return g,meta,x,tri,u,free

def main():
    old=p.unbounded;rows=[];hist=[];meta=[]
    for nr,far,steps,layered in [(32,5,120,False),(48,3,240,False),(64,2.5,240,False),(48,3,240,True)]:
        g,a,x,tri,u,free=kernel(nr,far,steps,layered);label=f'wall_{nr}_{steps}'+('_layered' if layered else '')
        p.unbounded=lambda st,k,cv:(g,0.);result,h=p.run(label,steps=steps,ax=16,m=14,ret=330.15,cap_W=550000);rows.append(result);hist.extend(h);meta.append(a);np.savez_compressed(D/(label+'.npz'),G=g,x=x,tri=tri,last_u=u,free=free);print(label,a['nodes'],result['heat_surface_kW'],result['net_kW'],flush=True)
    p.unbounded=old;p.writecsv('r11_wall_cases.csv',rows);p.writecsv('r11_wall_history.csv',hist);(D/'r11_wall_meta.json').write_text(json.dumps(meta,indent=2))
    import matplotlib.pyplot as plt
    import matplotlib.tri as mt
    vv=np.zeros(len(x));vv[free]=u.sum(1)*40
    fig,ax=plt.subplots(figsize=(8,3.5));pc=ax.tripcolor(mt.Triangulation(x[:,0],x[:,1],tri),vv,shading='gouraud');fig.colorbar(pc,ax=ax,label='Temperature deficit (K), 40 W/m per bore');ax.set(xlabel='Transverse coordinate (m)',ylabel='Vertical coordinate (m)',aspect='equal',title='Layered rock: 30-year cross-section response');fig.tight_layout();fig.savefig(F/'r11_wall.pdf');plt.close(fig)
if __name__=='__main__':main()

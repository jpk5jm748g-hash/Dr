"""Two-dimensional heat flow under one heater (per unit length of guide), finite volumes on a graded grid. Silicon substrate on a carrier at fixed temperature."""
import numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sla,sys
KS,KO,KA,KM=148.,1.38,.026,20.     # silicon, silica, air, heater metal (W/mK)
def grid(br,h):
    o=[br[0]]
    for a,b,d in zip(br[:-1],br[1:],h): n=max(1,int(round((b-a)/d))); o+=list(a+(b-a)*np.arange(1,n+1)/n)
    return np.array(o)
def run(wh=3.,box=4.,clad=2.5,core_y=0.,gap=1.6,trench=None,under=0.,sub=525.,P=250.):
    # y=0: middle of the guide; oxide from -box to clad ; heater bottom at gap ; trench=(inner half distance, width)
    t=trench or (6.,10.); x=grid([0,wh/2,t[0],t[0]+t[1],40,P/2],[.1,.2,.5,1.5,5]) if P>90 else grid([0,wh/2,t[0],t[0]+t[1],P/2],[.1,.2,.5,.5]); X=np.concatenate([-x[::-1],x[1:]]); X=np.concatenate([X,X[1:]+P]) ; X=np.concatenate([[-3000],[-1500],[-700],[-300],X,[P+300],[P+700],[P+1500],[P+3000]]) ; X=np.unique(X)
    y=grid([-box-sub,-box-60,-box-20,-box,0,gap,gap+.3,clad,clad+20,clad+200],[30,4,1,.2,.1,.1,.2,1.5,20]); cx=(X[1:]+X[:-1])/2; cy=(y[1:]+y[:-1])/2; dx=np.diff(X); dy=np.diff(y); XX,YY=np.meshgrid(cx,cy); K=np.where(YY<-box,KS,np.where(YY<clad,KO,KA))
    for c in (0.,P):
        r=abs(XX-c)
        if trench: K=np.where((r>t[0])&(r<t[0]+t[1])&(YY>-box-under)&(YY<clad),KA,K); K=np.where((r<t[0]+t[1])&(YY<-box)&(YY>-box-under),KA,K) if under else K
        K=np.where((r<wh/2)&(YY>gap)&(YY<gap+.3),KM,K)
    ny,nx=K.shape; idx=np.arange(nx*ny).reshape(ny,nx); gx=1/((dx[:-1]/2/K[:,:-1]+dx[1:]/2/K[:,1:])/dy[:,None]); gy=1/((dy[:-1,None]/2/K[:-1]+dy[1:,None]/2/K[1:])/dx[None]); I=[];J=[];V=[]
    for a,b,g in ((idx[:,:-1],idx[:,1:],gx),(idx[:-1],idx[1:],gy)): a,b,g=a.ravel(),b.ravel(),g.ravel(); I+=[a,b,a,b]; J+=[b,a,a,b]; V+=[-g,-g,g,g]
    A=sp.csr_matrix((np.concatenate(V),(np.concatenate(I),np.concatenate(J)))).tolil(); bot=2*K[0]*dx/dy[0]; A=A.tocsr()+sp.diags(np.concatenate([bot,np.zeros(nx*(ny-1))])); H=(abs(XX)<wh/2)&(YY>gap)&(YY<gap+.3); q=np.where(H,1.,0)*np.outer(dy,dx); q/=q.sum(); T=sla.spsolve(A.tocsc(),q.ravel()).reshape(ny,nx)   # 1 W/m
    at=lambda a,b:float(T[np.argmin(abs(cy-b)),np.argmin(abs(cx-a))]); return dict(guide=at(0,0.),neighbour=at(P,0.),substrate=at(0,-box-under-1.),heater=float(T[H].mean()))
if __name__=='__main__':
    for nm,kw in (('oxide only',{}),('trenches',dict(trench=(4.,10.))),('trenches and undercut 20 um',dict(trench=(4.,10.),under=20.)),('undercut, narrow',dict(trench=(3.,12.),under=20.)),('exchange element: arms 40.8 um apart',dict(trench=(4.,10.),under=20.,P=40.8)),('coarse check substrate 300',dict(sub=300.))): r=run(**kw); print('HEAT',nm,{k:round(v,5) for k,v in r.items()},'K per W/m; crosstalk %.2e'%(r['neighbour']/r['guide']))

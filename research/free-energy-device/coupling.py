# exact flux linkage of a round loop with a 20x20x10 mm block magnet (B_r=1.2 T): two charged square faces
import json,numpy as np
Br=1.2;a=.01;L=.01
def face(x,y,z): # B_z of a square sheet of unit "charge" Br, side 2a
    s=0
    for sx in(1,-1):
        for sy in(1,-1):
            X=x+sx*a;Y=y+sy*a;s=s+sx*sy*np.arctan2(X*Y,z*np.sqrt(X*X+Y*Y+z*z))
    return Br/4/np.pi*s
gr,wr=np.polynomial.legendre.leggauss(60);gp=(np.arange(128)+.5)*2*np.pi/128
def flux(rc,zf): # zf distance from the near face
    r=rc*(gr+1)/2;w=wr*rc/2;R,P=np.meshgrid(r,gp,indexing='ij');X,Y=R*np.cos(P),R*np.sin(P)
    return ((face(X,Y,zf)-face(X,Y,zf+L))*R).mean(1)@w*2*np.pi
K=lambda rc,zf,N=300:-N*(flux(rc,zf+1e-5)-flux(rc,zf-1e-5))/2e-5
if __name__=='__main__':
    z=np.array([1,2,3,4,5,6,8,10,12,15,20])*1e-3
    out=dict(check_axis=float(face(0,0,.015)-face(0,0,.025)),K_r10={'%g'%(q*1e3):float(K(.01,q)) for q in z},linkage_mWb={'%g'%(q*1e3):float(300*flux(.01,q)*1e3) for q in z},far_ratio=float(K(.01,.2)/(300*np.pi*1e-4*3*2e-7*(Br/(4e-7*np.pi)*4e-6)/.205**4)))
    out['K_stroke']={'%g'%y:float(K(.01,.015+y*1e-3)) for y in(-1.5,0,1.5)}
    from scipy.optimize import brentq
    out['z_face_for_1.35_mm']=float(brentq(lambda q:K(.01,q)-1.35,.002,.015)*1e3)
    json.dump(out,open('coupling.json','w'),indent=1);print(json.dumps(out,indent=1))

"""Static conditions (35.32), (35.33) of Theorem 35.19 for the ten-tonne device.
Fields of the DC anti-Helmholtz pair and of the eight poloidal packs, Biot-Savart, SI units.
usage: static_check.py NR NPHI NZ NSEG [turn_stride]"""
import sys,json,numpy as np
NR,NP,NZ,NS=map(int,sys.argv[1:5]);ST=int(sys.argv[5]) if len(sys.argv)>5 else 1
assert ST%2,'use an odd stride: the turns are stored in mirror pairs'
mu0=1.257e-6;Br=1.315;Mr=Br/mu0;a=.5964668193;zc=.25;chi=.05;V=2*np.pi*a**3
Iu,Il=219.267137,-59.677896            # Theorem 29.6 (mid values); the physical lower current is -Il
Rt=1.1396076048136712;rt=.2279215209627342
def loops(X,cen,e1,e2,R,I):            # circular loops: field and gradient dB_i/dx_j at X
    t=2*np.pi*(np.arange(NS)+.5)/NS;B=np.zeros((len(X),3));G=np.zeros((len(X),3,3));w=2*np.pi/NS*mu0/(4*np.pi)
    for c,p,q,r,i in zip(cen,e1,e2,R,I):
        P=c+r*(np.cos(t)[:,None]*p+np.sin(t)[:,None]*q);dl=r*(-np.sin(t)[:,None]*p+np.cos(t)[:,None]*q)*w*i
        for s in range(0,len(X),4096):
            d=X[s:s+4096,None]-P[None];r2=(d*d).sum(2);r3=r2**-1.5;c_=np.cross(np.broadcast_to(dl,d.shape),d)
            B[s:s+4096]+=np.einsum('nk,nki->ni',r3,c_)
            G[s:s+4096]-=3*np.einsum('nk,nki,nkj->nij',r3/r2,c_,d)
            K=np.einsum('nk,kl->nl',r3,dl)          # dl x e_j
            for j in range(3):G[s:s+4096,:,j]+=np.cross(K,np.eye(3)[j])
    return B,G
ex,ey,ez=np.eye(3)
def AH(X):
    B=0;G=0
    for sg,I in((1,Iu),(-1,-Il)):
        c,R=[],[]
        for j in range(-15,16):
            for k in range(-15,16):c.append((0,0,sg*(.88+.17*k/15)));R.append(1.1+.17*j/15)
        b,g=loops(X,np.array(c),[ex]*len(c),[ey]*len(c),R,[I]*len(c));B=B+b;G=G+g
    return B,G
T=np.load('pack_turns.npy')[::ST]
def packs(X,amp):                      # amp[j]: current of pack j, poloidal loops at toroidal angle j pi/4
    B=0;G=0
    for j,A in enumerate(amp):
        if abs(A)<1e-12:continue
        ph=j*np.pi/4;er=np.array([np.cos(ph),np.sin(ph),0]);c=[Rt*er+dz*0*ez for _,dz in T]
        # concentric poloidal loops: minor radius rt+dx, displaced toroidally by dy
        et=np.array([-np.sin(ph),np.cos(ph),0]);c=[Rt*er+dy*et for dx,dy in T];R=[rt+dx for dx,dy in T]
        b,g=loops(X,c,[er]*len(T),[ez]*len(T),R,[A*ST]*len(T));B=B+b;G=G+g
    return B,G
gr,wr=np.polynomial.legendre.leggauss(NR);gz,wz=np.polynomial.legendre.leggauss(NZ)
r=a*(gr+1)/2;ph=2*np.pi*(np.arange(NP)+.5)/NP;z=a*gz
X=np.array([(ri*np.cos(p),ri*np.sin(p),zi) for ri in r for p in ph for zi in z])
W=np.array([wi*a/2*ri*2*np.pi/NP*wj*a for ri,wi in zip(r,wr) for p in ph for wj in wz])
Y=X+zc*ez;I=lambda f:(W*f).sum()
B,G=AH(Y);phj=np.arange(8)*np.pi/4
def change(B,G,dx,om):                 # change of the applied field in body axes
    v=dx+np.cross(om,X);return np.einsum('nij,nj->ni',G,v)-np.cross(om,B)
out=dict(volume=I(1+0*W),Fz=Mr*I(G[:,2,2]))
res={}
for nm,amp in(('sin',np.sin(phj)),('cos',np.cos(phj))):
    b,g=packs(Y,amp);res[nm]=(b,g)
    out['F_'+nm]=[Mr*I(change(b,g,d,0*ez)[:,2]) for d in(ex,ey)]+[Mr*I(change(b,g,0*ex,d)[:,2]) for d in(ex,ey)]
# plane of displacement x and tilt about y; use the port that drives it
port=max(res,key=lambda n:abs(out['F_'+n][0]));b,g=res[port];Fx,Fb=out['F_'+port][0],out['F_'+port][3]
U=[change(B,G,ex,0*ex),change(B,G,0*ex,ey)]
h=1e-3
def W1(x,be):                          # interaction energy -Mr int B_z' for a finite displacement (second differences)
    R=np.array([[np.cos(be),0,np.sin(be)],[0,1,0],[-np.sin(be),0,np.cos(be)]]);P=X@R.T+zc*ez+x*ex;q,_=AH(P);return -Mr*I(q@(R@ez))
E={(i,j):W1(i*h,j*h) for i in(-1,0,1) for j in(-1,0,1)}
S=np.array([[E[1,0]-2*E[0,0]+E[-1,0],(E[1,1]-E[1,-1]-E[-1,1]+E[-1,-1])/4],[0,E[0,1]-2*E[0,0]+E[0,-1]]])/h**2;S[1,0]=S[0,1]
S0=np.array([[-10.,35755],[35755,158327]]);F=np.array([Fx,Fb]);out.update(S=S.tolist(),S_book=S0.tolist(),F=F.tolist(),F_book=[22.108,-48.372])
for Le in(.03,.01):
    k=1/Le;D=[U[i]-k*F[i]*b for i in(0,1)];Q=chi/mu0*np.array([[I((D[i]*D[j]).sum(1)) for j in(0,1)] for i in(0,1)])
    A=S+k*np.outer(F,F);L=np.linalg.inv(np.linalg.cholesky(A));out[f'L_total={Le}']=dict(stiffness=A.tolist(),softening=Q.tolist(),largest_ratio=float(np.linalg.eigvalsh(L@Q@L.T)[-1]),
        rms_T_per_m=float(np.sqrt(Q[0,0]*mu0/chi/V)),rms_T_per_rad=float(np.sqrt(Q[1,1]*mu0/chi/V)))
# shielding inductance: uniform-field estimate from the port field in the body
out['port_field_rms_T_per_A']=float(np.sqrt(I((b*b).sum(1))/V));out['shielding_estimate_H']=float(1.5*I((b*b).sum(1))/mu0)
out['condition_35.33_holds']=all(out[f'L_total={L}']['largest_ratio']<1 for L in(.03,.01))
print(json.dumps(out,indent=1));json.dump(out,open(f'static_{NR}_{NP}_{NZ}_{NS}_{ST}.json','w'),indent=1)

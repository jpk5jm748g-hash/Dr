"""Mesh with imperfect couplers.  The 70 elements that exchange two guides completely (T_00 = 0) get a third coupler and a second inner heater instead of the
phase heater, whose phase is carried by the following elements.  The other 86 elements keep two couplers, inner heater and phase heater."""
import numpy as np,math,cmath,sys
from tolerance import E,D,BS,ref
from reconfigure import rowerr,C0
N=len(E); swap=[abs(G[0,0])<1e-6 for _,_,G in E]; ph=lambda c:c/abs(c); P=lambda t:np.diag([cmath.exp(1j*t),1])
rest=sorted(abs(G[0,0]) for (_,_,G),s in zip(E,swap) if not s)
def exchange(d1,d2,d3):
    """angles (t1,t2) with (B3 P(t2) B2 P(t1) B1)_00 = 0"""
    b=BS(d3)[0]; a=BS(d1)[:,0]; M=BS(d2)     # sum b_i e^{i t2 (i=0)} M_ij e^{i t1 (j=0)} a_j = 0  ->  |row vector . a|=0
    # b0 z2 (M00 z1 a0 + M01 a1) = -b1 (M10 z1 a0 + M11 a1): moduli fix z1, phase fixes z2
    f=lambda t:abs(b[0])**2*abs(M[0,0]*cmath.exp(1j*t)*a[0]+M[0,1]*a[1])**2-abs(b[1])**2*abs(M[1,0]*cmath.exp(1j*t)*a[0]+M[1,1]*a[1])**2
    # f = c0 + c1 cos(t - t0)
    c0=(f(0)+f(math.pi))/2; A=(f(0)-f(math.pi))/2; B=f(math.pi/2)-c0; r=math.hypot(A,B); 
    if abs(c0)>r: return None
    t1=math.atan2(B,A)+math.acos(-c0/r); z1=cmath.exp(1j*t1); t2=cmath.phase(-b[1]*(M[1,0]*z1*a[0]+M[1,1]*a[1])/(b[0]*(M[0,0]*z1*a[0]+M[0,1]*a[1]))); return t1%(2*math.pi),t2%(2*math.pi)
def build(dl,bits=None,ref_only=False):
    X=np.eye(28,4,dtype=complex); d=D.copy(); q=(lambda t:round(t/(2*math.pi)*2**bits)/2**bits*2*math.pi) if bits else (lambda t:t); S=[]
    for n,(i,j,G) in enumerate(E):
        A=G@np.diag([d[i],d[j]])      # wanted element, outer phases included; d: phases still to be applied to the guides
        if swap[n]:
            s=exchange(*dl[n])
            if s is None: return None,None
            M=BS(dl[n][2])@P(q(s[1]))@BS(dl[n][1])@P(q(s[0]))@BS(dl[n][0]); d[i]=A[0,1]/abs(A[0,1])/ph(M[0,1]); d[j]=A[1,0]/abs(A[1,0])/ph(M[1,0]); S.append(s)
        else:
            s=abs(A[0,0]); f=lambda t:abs((BS(dl[n][1])@P(t)@BS(dl[n][0]))[0,0]); a,b=0.,math.pi
            if not f(0)<=s<=f(math.pi): return None,None
            for _ in range(60): m=(a+b)/2; a,b=(m,b) if f(m)<s else (a,m)
            Z=BS(dl[n][1])@P(q(a))@BS(dl[n][0]); x=ph(A[0,1])/ph(Z[0,1]); p=ph(A[0,0])/ph(Z[0,0])/x; y=ph(A[1,0])/ph(Z[1,0])/p; M=Z@P(q(cmath.phase(p)%(2*math.pi))); d[i],d[j]=x,y; S.append((a,cmath.phase(p)%(2*math.pi)))
        X[[i,j]]=M@X[[i,j]]
    return X,S
if __name__=='__main__':
    print('ELEMENTS',N,'exchange',sum(swap),'other |T00| from %.4f to %.4f'%(rest[0],rest[-1])); X,S=build(np.zeros((N,3))); print('ROBUST ideal couplers: row error',rowerr(X),'exchange settings',{(round(a,4),round(b,4)) for (a,b),s in zip(S,swap) if s})
    rng=np.random.default_rng(5)
    for com in (0,.05,-.05,.08,-.08,.1,-.1,.12,-.12,.15):
        for ind in (.01,.02):
            r=[];r16=[];bad=0
            for _ in range(50):
                dl=com+rng.normal(0,ind,(N,3)); X,S=build(dl)
                if X is None: bad+=1; continue
                r.append(rowerr(X)); r16.append(rowerr(build(dl,16)[0]))
            print('ROBUST common %.2f individual %.2f rad: not reachable in %d of 50; row error %.1e, with 16-bit settings %.1e'%(com,ind,bad,max(r+[0]),max(r16+[0])),flush=True)

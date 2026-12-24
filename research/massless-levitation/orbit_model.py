import numpy as np
from fractions import Fraction as R
from scipy.linalg import solve_continuous_are as care, eigvals, expm
cases={'28.18 spin0':(R(1,7),R(1,16),R(20),R(0)),'28.18 sync':(R(1,7),R(1,16),R(20),R(6,7)),'28.40 spin0':(R(-1,7),R(19,100),R(49,2),R(0)),'28.40 sync':(R(-1,7),R(19,100),R(49,2),R(8,7))}
def rat(k,u,v,ka): # coordinates (x sv, y sv, z/su, tilts)
    A=[[2,0,0,-u/6,0],[0,0,u,0,-u/3],[0,1/v,0,0,-1],[-u/(6*v),0,0,1+3*k+u/2-ka,0],[0,-u/(3*v),-u,0,1-3*k+u/2-ka]]
    G=[[0,2,0,0,0],[-2,0,0,0,0],[0]*5,[0,0,0,0,2-ka],[0,0,0,ka-2,0]]
    H=[[R(int(j==i+5)) for j in range(10)] for i in range(5)]+[[R(x) for x in a+g] for a,g in zip(A,G)]
    return H,[R(0)]*7+[R(1),R(0),-u/2]
def det(M):
    M=[r[:] for r in M];d=R(1);n=len(M)
    for i in range(n):
        p=next((r for r in range(i,n) if M[r][i]!=0),None)
        if p is None:return R(0)
        if p!=i:M[i],M[p]=M[p],M[i];d=-d
        d*=M[i][i]
        for r in range(i+1,n):
            f=M[r][i]/M[i][i];M[r]=[a-f*b for a,b in zip(M[r],M[i])]
    return d
if __name__=='__main__':
  for nm,c in cases.items():
    H,B=rat(*c);K=[B]
    for _ in range(9):K.append([sum(a*b for a,b in zip(r,K[-1])) for r in H])
    d=det([list(x) for x in zip(*K)]);print(nm,'ctrb det',float(d),'detH',float(det(H)))
    k,u,v,ka=map(float,c);su,sv=u**.5,v**.5;S=np.diag([1/sv,1/sv,su,1,1]*2)
    Hn=S@np.array(H,float)@np.linalg.inv(S);Bn=(S@np.array(B,float)/su).reshape(10,1)
    E=np.vstack([np.zeros((5,5)),np.eye(5)]);C=np.hstack([np.eye(5),np.zeros((5,5))]);print(' max Re',eigvals(Hn).real.max())
    def feas(g,rho):
        try:P=care(Hn,np.hstack([Bn,E]),C.T@C,np.diag([rho]+[-g*g]*5))
        except Exception:return None
        if np.linalg.eigvalsh((P+P.T)/2).min()<=0:return None
        Kf=(Bn.T@P)/rho
        return None if eigvals(Hn-Bn@Kf).real.max()>=0 else Kf
    for rho in(1.,1e-2,1e-4,1e-6):
        lo,hi=.1,1e6
        for _ in range(45):
            m=(lo*hi)**.5
            if feas(m,rho) is None:lo=m
            else:hi=m
        Kf=feas(hi*1.1,rho)
        if Kf is None:print(rho,'fail',hi);continue
        cl=Hn-Bn@Kf;g=max(np.linalg.norm(C@np.linalg.solve(1j*x*np.eye(10)-cl,E.astype(complex)),2) for x in np.linspace(0,8,3001))
        print('  rho',rho,'gamma',round(hi,3),'achieved',round(g,3),'|K|',round(np.linalg.norm(Kf),2),'decay',round(-eigvals(cl).real.max(),4))

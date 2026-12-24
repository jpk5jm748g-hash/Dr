from orbit_model import *
from fractions import Fraction as F
import json
S=lambda s:[F(x) for x in s.split()]
Ks={'28.18 spin0':S('72.6 -3.53 6.78 -111 -9.62 3.12 40.8 0.826 5.88 -93.1'),'28.18 sync':S('-104 4.75 4.76 -219 104 -4.79 -50.6 -0.851 -144 -150'),'28.40 spin0':S('47 -2.78 7.17 -58.1 21.7 5.04 25.4 -1.47 -31.6 -67.2'),'28.40 sync':S('-53.4 2.25 4.37 -34.9 -38.9 -2.39 -26.2 -1.61 22.8 -55.3')}
def pd(M):
    M=[r[:] for r in M];n=len(M)
    for i in range(n):
        if M[i][i]<=0:return False
        for r in range(i+1,n):
            f=M[r][i]/M[i][i];M[r]=[a-f*b for a,b in zip(M[r],M[i])]
    return True
mm=lambda X,Y:[[sum((a*b for a,b in zip(r,c)),F(0)) for c in zip(*Y)] for r in X]
gs={'28.18 spin0':37,'28.18 sync':66,'28.40 spin0':26,'28.40 sync':67};res={}
for nm,c in cases.items():
    H,B=rat(*c);u,v=c[1],c[2];Kr=Ks[nm];CC=[1/v,1/v,u,F(1),F(1)]+[F(0)]*5;EE=[F(0)]*5+[v,v,1/u,F(1),F(1)];g=F(gs[nm])
    Ac=[[H[i][j]-B[i]*Kr[j] for j in range(10)] for i in range(10)];cl=np.array(Ac,float)
    for eps in(1e-3,3e-4,1e-4):
        try:P=care(cl,np.diag(np.sqrt(np.array(EE,float))),np.diag(np.array(CC,float))+eps*np.eye(10),-float(g)**2*np.eye(10));break
        except Exception as e:P=None
    P=(P+P.T)/2;Pr=[[F(float(P[min(i,j),max(i,j)])).limit_denominator(10**6) for j in range(10)] for i in range(10)]
    def lmi(d):
        PA=mm(Pr,Ac);PE=[[Pr[i][j]*EE[j] for j in range(10)] for i in range(10)];X=mm(PE,Pr)
        return pd([[-(PA[i][j]+PA[j][i]+2*d*Pr[i][j]+(CC[i] if i==j else 0)+X[i][j]/g**2) for j in range(10)] for i in range(10)])
    d=max([F(x) for x in('0','1/10000','1/5000','1/2000','1/1000','1/500','1/200') if pd(Pr) and lmi(F(x))],default=None)
    Om={'28.18':55.50351437,'28.40':34.30277655823}[nm[:5]]
    print(nm,'eps',eps,'certified weight delta',d,'spectral decay',-eigvals(cl).real.max(),'rate/s',-eigvals(cl).real.max()*Om,'1/g',1/float(g),'N/m',1e4*Om**2/float(g))
    K=[B]
    for _ in range(9):K.append([sum(a*b for a,b in zip(r,K[-1])) for r in H])
    print('  exact ctrb det (rational coords)',det([list(x) for x in zip(*K)]))

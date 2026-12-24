"""spin model of study 1.2: two conformations, eight nuclei (or a subset). All rates in 1/us, fields in mT."""
import numpy as np
GE=176.0859628;MU0=4e-7*np.pi;HB=1.054571817e-34
GN={'H':2*np.pi*42.57748e-3,'N':2*np.pi*3.0766e-3}   # rad/us per mT
T=[('A','N',1,(-.0925,-.0875,1.7569,.0029,0,0),.8,(0,0,1)),('A','N',1,(-.0149,-.0237,.6046,-.0021,0,0),-.5,(1,0,1)),('A','H',.5,(-.2009,-.5271,-.4336,-.0328,0,0),0,None),
('B','N',1,(-.0336,.3303,.6680,.0924,-.1354,-.5318),1.2,(1,1,1)),('B','H',.5,(-.9920,-.2631,-.5398,-.2091,-.2003,.2803),0,None),('B','H',.5,(-.5596,-.4020,-.5021,-.1956,-.1657,.0762),0,None),
('B','H',.5,(-.4355,-.2777,-.3770,-.1541,-.1239,.0864),0,None),('B','H',.5,(1.5808,1.5575,1.6752,-.0453,-.0506,.0988),0,None)]
def spin(s):
    n=int(2*s+1);m=s-np.arange(n);Sp=np.zeros((n,n));
    for i in range(1,n):Sp[i-1,i]=np.sqrt(s*(s+1)-m[i]*(m[i]+1))
    return [(Sp+Sp.T)/2+0j,(Sp-Sp.T)/2j,np.diag(m)+0j]
class Sys:
    def __init__(s,sel=range(8),quad=1,J1=5.,dip=1):
        s.N=[T[i] for i in sel];s.dims=[2,2]+[int(2*n[2]+1) for n in s.N];s.d=int(np.prod(s.dims));s.quad=quad;s.J1=J1;s.dip=dip
        s.loc=[spin(.5),spin(.5)]+[spin(n[2]) for n in s.N]
    def op(s,fac):
        """product operator given as {site:matrix}"""
        M=np.ones((1,1))
        import scipy.sparse as sp
        M=sp.identity(1,format='csr')
        for k,n in enumerate(s.dims):M=sp.kron(M,sp.csr_matrix(fac[k]) if k in fac else sp.identity(n),format='csr')
        return M
    def H(s,c,B):
        r=[1.8,2.0][c]*1e-9;J=[0.,s.J1][c];sc=[1.,1.01][c];S=s.loc;h=0
        D=MU0/(4*np.pi)*(GE*1e9)**2*HB/r**3*1e-6*s.dip   # rad/us
        for a in range(3):h=h+(D*(1-3*(a==2))+J)*s.op({0:S[0][a],1:S[1][a]})
        for a in range(3):h=h+GE*B[a]*(s.op({0:S[0][a]})+s.op({1:S[1][a]}))
        for k,(rad,el,I,A,q,u) in enumerate(s.N):
            e=0 if rad=='A' else 1;Am=np.array([[A[0],A[3],A[4]],[A[3],A[1],A[5]],[A[4],A[5],A[2]]])*GE*sc
            for a in range(3):
                h=h-GN[el]*B[a]*s.op({k+2:S[k+2][a]})
                for b in range(3):
                    if Am[a,b]:h=h+Am[a,b]*s.op({e:S[e][a],k+2:S[k+2][b]})
            if q and s.quad:
                v=np.array(u,float);v/=np.linalg.norm(v);Iu=sum(v[a]*S[k+2][a] for a in range(3));h=h+q*(s.op({k+2:Iu@Iu})-2/3*s.op({}))
        return h
    def PS(s):
        S=s.loc;return .25*s.op({})-sum(s.op({0:S[0][a],1:S[1][a]}) for a in range(3))
KST=[(1.2,.7),(.9,1.1)];SW=(.8,.3)   # rate 0->1, 1->0

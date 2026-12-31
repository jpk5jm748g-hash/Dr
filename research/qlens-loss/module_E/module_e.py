"""Module E: explicit reference column b, its properties, exact rank proof modulo a prime."""
from core import *
def bvec(q=1/84**.5,r=1.5/84**.5):
    p=2*2**.5*q; w=np.exp(1j*np.pi/4); g=np.array([1,1j,1/w,w]); b=list(p*g); t=np.arange(4)
    F={(0,1):(0,0,0,0),(2,3):(0,0,0,0),(0,2):(-q,0,1j*r,0),(1,3):(-1j*q,0,-r,0),
       (0,3):(0,-q*w,0,r*1j*w),(1,2):(0,-q/w,0,r*w)}
    for i,j in itertools.combinations(range(4),2):
        b+=list(sum(F[i,j][m]*1j**(m*t) for m in range(4)))
    return np.array(b)
def rank_mod(prime=1000000009-0):
    # find p = 1 mod 8
    p=10**9+1
    def isp(n): return all(n%k for k in range(2,int(n**.5)+1))
    while not (p%8==1 and isp(p)): p+=1
    z=next(pow(h,(p-1)//8,p) for h in range(2,50) if pow(h,(p-1)//2,p)==p-1); I=pow(z,2,p); assert I*I%p==p-1
    inv2=pow(2,-1,p)
    # entries are sums of integer/2 * zeta8^k ; conjugation zeta -> zeta^-1
    def val(c,conj=False): return sum(n*inv2*pow(z,(-k if conj else k)%8,p) for n,k in c)%p
    rows=[]; gk=[0,2,7,1]
    for i in range(4): rows.append([[(2,0)] if j==i else [] for j in range(4)]+[[(4,gk[i])]])
    B={(0,2):[(-2,0,0),(3,2,2)],(1,3):[(-2,2,0),(-3,0,2)],(0,3):[(-2,1,1),(3,3,3)],(1,2):[(-2,7,1),(3,1,3)]}
    for i,j in itertools.combinations(range(4),2):
        for t in range(4):
            r=[[] for _ in range(5)]; r[i]=[(2,0)]; r[j]=[(2,2*t)]; r[4]=[(n,(k+2*m*t)%8) for n,k,m in B.get((i,j),[])]; rows.append(r)
    M=[[val(x[i],True)*val(x[j])%p for i in range(5) for j in range(5)] for x in rows]
    X=np.array([[sum(n/2*np.exp(1j*np.pi*k/4) for n,k in c) for c in x] for x in rows])
    rk=0
    for c in range(25):
        k=next((k for k in range(rk,28) if M[k][c]),None)
        if k is None: continue
        M[rk],M[k]=M[k],M[rk]; iv=pow(M[rk][c],-1,p); M[rk]=[v*iv%p for v in M[rk]]
        for k in range(28):
            if k!=rk and M[k][c]: f=M[k][c]; M[k]=[(u-f*v)%p for u,v in zip(M[k],M[rk])]
        rk+=1
    return p,rk,X
if __name__=='__main__':
    b=bvec(); print('norm',np.linalg.norm(b),'orthogonal to C',np.abs(C.conj().T@b).max())
    p,rk,X=rank_mod(); scale=np.r_[np.full(4,7**.5),np.full(24,14**.5)]
    print('integer model equals design:',np.abs(np.column_stack([C,b*6**.5])*scale[:,None]-X).max())
    print('exact rank modulo prime',p,':',rk)
    s=np.linalg.svd(R(np.column_stack([C,b])),compute_uv=False); print('smallest singular value',s[-1],'largest',s[0])
    bo=np.load('b.npy'); print('numerical optimum trace',np.trace(np.linalg.inv(R(np.column_stack([C,bo])).T@R(np.column_stack([C,bo])))),'closed form',np.trace(np.linalg.inv(R(np.column_stack([C,b])).T@R(np.column_stack([C,b])))))

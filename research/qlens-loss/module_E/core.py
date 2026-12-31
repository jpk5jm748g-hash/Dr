import numpy as np, itertools, math
C=[np.eye(4)[i]/np.sqrt(7)+0j for i in range(4)]
for i,j in itertools.combinations(range(4),2):
    for t in range(4):
        v=np.zeros(4,complex); v[i]=1; v[j]=1j**t; C.append(v/np.sqrt(14))
C=np.array(C); P=np.eye(28)-C@C.conj().T
def basis(d):
    B=[]
    for i in range(d):
        for j in range(i,d):
            for ph in ([1] if i==j else [1,1j]):
                E=np.zeros((d,d),complex); E[i,j]=ph; E=E+E.conj().T; B.append(E/np.linalg.norm(E))
    return np.array(B)
B5=basis(5); B4=basis(4)
def R(X,B=B5): return np.einsum('ki,aij,kj->ka',X.conj(),B,X).real   # J_k = sum conj(x_i) a_i^+ x_j a_j
# signal Fock space with at most N photons
def fock(N,d=4):
    S=[s for n in range(N+1) for s in sorted(itertools.product(range(n+1),repeat=d),reverse=True) if sum(s)==n]
    ix={s:i for i,s in enumerate(S)}; a=np.zeros((d,len(S),len(S)))
    for s in S:
        for i in range(d):
            if s[i]: t=list(s); t[i]-=1; a[i,ix[tuple(t)],ix[s]]=math.sqrt(s[i])
    return S,ix,a

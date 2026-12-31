# cost of Theorem 55 for the module E of the chip: all elements with at most 2 photons from gates with exactly 2 counts
import sys; sys.path.insert(0,'../module_E' if len(sys.argv)<2 else sys.argv[1])
import numpy as np, itertools
from math import factorial
from module_e import *
b=bvec(); S,ix,a=fock(2); D=len(S); X5=lambda al:np.hstack([C,b[:,None]])
def run(al,eta):
    X=np.sqrt(eta)*np.hstack([C,b[:,None]]); print('isometry error of (C,b):',abs(X.conj().T@X-eta*np.eye(5)).max() if False else round(abs((X.conj().T@X/eta-np.eye(5))).max(),12),end=' ')
    A=np.array([np.outer(x.conj(),x).reshape(25) for x in X]); d=np.linalg.pinv(A)              # d[ij,k]
    assert abs(d@A-np.eye(25)).max()<1e-9
    # light behind the loss: state rho_eta with <=2 photons, amplitudes c=sqrt(eta)a
    Y=np.hstack([C,b[:,None]]); op=[sum(Y[k,i]*a[i] for i in range(4))+Y[k,4]*np.sqrt(eta)*al*np.eye(D) for k in range(28)]
    nn=np.array([sum(s) for s in S]); E=np.diag((nn==0)*1.)*np.exp(-eta*abs(al)**2); d=d*eta      # now for the operators c
    be=np.sqrt(eta)*al; W=np.zeros((D,D),complex); mean=np.zeros((D,D,D,D),complex)
    idx=[[i for i in range(4) for _ in range(s[i])] for s in S]
    for k in range(28):
        for l in range(k,28):
            F=np.zeros((D,D),complex)
            for m in range(D):
                for q in range(D):
                    cc=idx[q]+[4]*(2-nn[q]); e=idx[m]+[4]*(2-nn[m]); f=0
                    u,v=5*cc[0]+e[0],5*cc[1]+e[1]
                    f=(d[u,k]*d[v,l]+d[u,l]*d[v,k]) 
                    F[m,q]=f*np.exp(eta*abs(al)**2)/np.sqrt(np.prod([factorial(x) for x in S[m]+S[q]]))/(np.conj(be)**(2-nn[q])*be**(2-nn[m]))
            P=op[k]@op[l]; P=P.conj().T@E@P/(2 if k==l else 1); W+=np.linalg.norm(F)**2*P; mean+=np.einsum('mq,ab->mqab',F,P)
    # unbiased: Tr(rho P) summed gives rho[m,q] for hermitian rho -> mean[m,q,a,b]=delta_{b m}delta_{a q}
    T=np.einsum('bm,aq->mqab',np.eye(D),np.eye(D)); return np.linalg.eigvalsh(W)[-1],abs(mean-T).max(),W[ix[(0,0,0,0)],ix[(0,0,0,0)]].real
for eta in(1.,.784**2*.9):
    for al in(.8,1.,1.2,1.4): s,e,v=run(al,eta); print('eta %.3f alpha %.1f: largest sigma^2 %.0f, for vacuum %.0f, unbiased to %.1e, gates for rms error 0.01: %.1e'%(eta,al,s,v,e,s/1e-4))

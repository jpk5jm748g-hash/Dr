"""Worst-case second moment sigma^2 of the unbiased one-gate estimator F of the whole state (at most 2 photons)."""
from module_e import *
import sys
def herm_basis(D):
    B=basis(D); return B
def setup(alpha,eta=1.0,M=None,N=2):
    X=(C if M is None else C@M); b=bvec(); S,ix,a=fock(N); D=len(S)
    Ak=np.sqrt(eta)*(np.einsum('ki,iab->kab',X,a)+alpha*b[:,None,None]*np.eye(D))
    pr=[(k,l) for k in range(28) for l in range(k,28)]; k,l=np.array(pr).T
    A2=np.einsum('nab,nbc->nac',Ak[k],Ak[l])
    return S,D,Ak,A2,k,l
def estimator(alpha,eta=1.0,M=None,w0=None):
    S,D,A1,A2,k,l=setup(alpha,eta,M); n1,n2=28,len(k)
    H=herm_basis(D)
    # means of the statistics (1, m_k, m^(kl)) as linear functions of rho
    O=np.concatenate([np.eye(D)[None],np.einsum('nba,nbc->nac',A1.conj(),A1),np.einsum('nba,nbc->nac',A2.conj(),A2)])
    Mm=np.einsum('nab,hba->nh',O,H).real
    rho0=np.eye(D)/D if w0 is None else w0
    sq=np.sqrt(np.diag(rho0))
    # second moments under rho0 by normal ordering
    def nrm(P,Q): # || P_a Q_b sqrt(rho0) ||^2
        T=np.einsum('axy,byz->abxz',P,Q*sq[None,None,:],optimize=True); return np.einsum('abxz,abxz->ab',T,T.conj()).real
    s1=np.einsum('nxz,nxz->n',A1*sq,(A1*sq).conj()).real; s2=np.einsum('nxz,nxz->n',A2*sq,(A2*sq).conj()).real
    K=np.zeros((1+n1+n2,)*2); K[0,0]=1; K[0,1:1+n1]=K[1:1+n1,0]=s1; K[0,1+n1:]=K[1+n1:,0]=s2
    K[1:1+n1,1:1+n1]=nrm(A1,A1)+np.diag(s1)
    d1=(k[:,None]==np.arange(28))*1.+(l[:,None]==np.arange(28))
    c=nrm(A2,A1)+d1*s2[:,None]; K[1+n1:,1:1+n1]=c; K[1:1+n1,1+n1:]=c.T
    Z=np.zeros((n2,n2))
    for i in range(0,n2,58): Z[i:i+58]=nrm(A2[i:i+58],A2)
    tri=np.zeros((28,28,28)); t=nrm(A2,A1); tri[k,l]=t; tri[l,k]=t
    for (u,v,uo,vo) in ((k,k,l,l),(k,l,l,k),(l,k,k,l),(l,l,k,k)): # matched index u=v, others remain
        e=(u[:,None]==v[None,:]); Z+=e*tri[u[:,None],uo[:,None],vo[None,:]]
    Z+=((k[:,None]==k)&(l[:,None]==l))*s2[:,None]+((k[:,None]==l)&(l[:,None]==k))*s2[:,None]
    K[1+n1:,1+n1:]=Z
    Ki=np.linalg.inv(K+1e-13*np.trace(K)/len(K)*np.eye(len(K))) if False else np.linalg.pinv(K,rcond=1e-12,hermitian=True)
    G=np.linalg.solve(Mm.T@Ki@Mm,Mm.T@Ki)            # F coefficients in H, unbiased: G Mm = 1
    G=G+np.linalg.pinv(Mm)-G@Mm@np.linalg.pinv(Mm)   # remove rounding bias
    return dict(S=S,D=D,A1=A1,A2=A2,k=k,l=l,H=H,G=G,Mm=Mm,K=K)
def W(e):
    """operator W with Tr(rho W)=E||F||_F^2"""
    G,A1,A2,k,l,D=e['G'],e['A1'],e['A2'],e['k'],e['l'],e['D']; g=G.T@G
    o1=np.einsum('nba,nbc->nac',A1.conj(),A1); o2=np.einsum('nba,nbc->nac',A2.conj(),A2)
    g00=g[0,0]; g01=g[0,1:29]; g02=g[0,29:]; g11=g[1:29,1:29]; g12=g[1:29,29:]; g22=g[29:,29:]
    w=g00*np.eye(D)+2*np.einsum('n,nac->ac',g01,o1)+2*np.einsum('n,nac->ac',g02,o2)
    w=w+np.einsum('nba,nbc,ncd->ad',A1.conj(),np.einsum('nm,mbc->nbc',g11,o1),A1)+np.einsum('n,nac->ac',np.diag(g11),o1)
    w=w+2*np.einsum('nba,nbc,ncd->ad',A1.conj(),np.einsum('nm,mbc->nbc',g12,o2),A1)
    n2=len(k); d1=(k[:,None]==np.arange(28))*1.+(l[:,None]==np.arange(28))
    w=w+2*np.einsum('m,mac->ac',np.einsum('nm,mn->m',g12,d1),o2)
    w=w+np.einsum('nba,nbc,ncd->ad',A2.conj(),np.einsum('nm,mbc->nbc',g22,o2),A2)
    # single contractions: normal ordered triple J_u J_x J_y
    full=np.zeros((28,28,28))
    for (u,v,uo,vo) in ((k,k,l,l),(k,l,l,k),(l,k,k,l),(l,l,k,k)):
        I,J=np.nonzero(u[:,None]==v[None,:]); np.add.at(full,(u[I],uo[I],vo[J]),g22[I,J])
    oo=np.einsum('xba,ybc->xyac',A1.conj(),A1) # not used directly
    A11=np.einsum('xab,ybc->xyac',A1,A1); O2=np.einsum('xyba,xybc->xyac',A11.conj(),A11)
    w=w+np.einsum('uba,ubc,ucd->ad',A1.conj(),np.einsum('uxy,xybc->ubc',full,O2),A1)
    dbl=np.diag(g22)*(1+(k==l)); w=w+np.einsum('n,nac->ac',dbl,o2)
    return (w+w.conj().T)/2
if __name__=='__main__':
    for al2 in map(float,sys.argv[1].split(',')):
        e=estimator(al2**.5); w=np.linalg.eigvalsh(W(e))
        print('|alpha|^2=%.2f  bias %.1e  sigma^2 worst %.0f  average %.0f'%(al2,abs(e['G']@e['Mm']-np.eye(225)).max(),w[-1],w.mean()),flush=True)

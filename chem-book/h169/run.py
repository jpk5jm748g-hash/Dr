"""Methyl benzoate + water, neutral hydrolysis: descend from the published transition state along +/- the imaginary mode.
Fragment assignment of both ends; wB97X-D3(BJ)/def2-SVP, SMD water, density fitting."""
import re,sys,time,json,numpy as np
from pyscf import gto,dft,lib
sg=float(sys.argv[1]);TL=float(sys.argv[2]);t0=time.time();lib.num_threads(4)
T=open('freq.log').read();b=T[T.rindex('Standard orientation'):].split('-----\n')[2]
Z,X=[],[]
for l in b.splitlines():
    w=l.split()
    if len(w)==6:Z.append(int(w[1]));X.append([float(v) for v in w[3:]])
X=np.array(X);n=len(Z);q=T[T.index('and normal coordinates'):];q=q[q.index('Atom  AN'):].splitlines()[1:n+1]
D=np.array([[float(v) for v in l.split()[2:5]] for l in q])
sym={1:'H',6:'C',8:'O'};M=np.array([{1:1.00783,6:12.,8:15.99491}[z] for z in Z]);B=.529177210544
print('atoms',n,'largest mode displacements',sorted([(round(float(np.linalg.norm(D[i])),2),sym[Z[i]]+str(i)) for i in range(n)])[-4:])
rc={1:.31,6:.76,8:.66}
def bonds(X,f=1.25):return sorted((i,j) for i in range(n) for j in range(i) if np.linalg.norm(X[i]-X[j])<f*(rc[Z[i]]+rc[Z[j]]))
def frags(X,f=1.25):
    p=list(range(n))
    def r(i):
        while p[i]!=i:i=p[i]
        return i
    for i,j in bonds(X,f):p[r(i)]=r(j)
    g={}
    for i in range(n):g.setdefault(r(i),[]).append(i)
    return sorted(''.join(f'{s}{c}' for s in('C','H','O') if (c:=sum(sym[Z[i]]==s for i in v))) for v in g.values())
dm=None
def eg(X):
    global dm
    m=gto.M(atom=[(sym[z],x) for z,x in zip(Z,X)],basis='def2-svp',verbose=0);mf=dft.RKS(m,xc='wb97x-d3bj').density_fit().SMD();mf.with_solvent.solvent='water';mf.grids.level=2;mf.conv_tol=1e-7
    e=mf.kernel(dm0=dm);dm=mf.make_rdm1();g=mf.nuc_grad_method().kernel();return e,np.array(g),mf.converged
sq=np.sqrt(M)[:,None]
e0,g0,_=eg(X);print('TS energy',e0,'max gradient',abs(g0).max(),round(time.time()-t0),flush=True)
v=D*sq;v/=np.linalg.norm(v);x=X/B+sg*.35*v/sq;h=.12;gp=None;xp=None;k=0;tr=[]
# phase 1: mass-weighted steepest descent; phase 2: L-BFGS with capped steps
S,Y=[],[];mode=0;elast=e0
while time.time()-t0<TL:
    e,g,c=eg(x*B);gm=(g/sq).ravel();nr=np.linalg.norm(gm);tr.append(e);k+=1
    print(k,mode,f'E {627.5095*(e-e0):.3f} kcal/mol gmax {abs(g).max():.5f}',frags(x*B),round(time.time()-t0),flush=True)
    if abs(g).max()<6e-4:print('stationary');break
    y=(x*sq).ravel()
    if mode==0:
        if k>1 and e>elast:h*=.5
        st=-gm/nr*min(h,nr*40)
        if 627.5095*(e-e0)<-12 or k>18:mode=1;S,Y=[],[];st=-gm/nr*min(h,nr*40)
    else:
        S.append(y-yp);Y.append(gm-gmp)
        if S[-1]@Y[-1]<1e-10:S.pop();Y.pop()
        S,Y=S[-12:],Y[-12:];qv=gm.copy();al=[]
        for s_,y_ in zip(S[::-1],Y[::-1]):a=s_@qv/(s_@y_);al.append(a);qv-=a*y_
        if S:qv*=S[-1]@Y[-1]/(Y[-1]@Y[-1])
        for (s_,y_),a in zip(zip(S,Y),al[::-1]):qv+=s_*(a-y_@qv/(s_@y_))
        st=-qv;ln=np.linalg.norm(st);st*=min(1,.45/ln)
        if st@gm>0:st=-gm/nr*.1;S,Y=[],[]
    yp,gmp=y,gm;elast=e;x=(y+st).reshape(n,3)/sq
print('RESULT',json.dumps(dict(sign=sg,E0=e0,E=tr[-1],dE_kJ=2625.4996*(tr[-1]-e0),steps=k,frag={str(f):frags(x*B,f) for f in(1.15,1.2,1.25)},broken_formed=[[list(b) for b in set(bonds(X,1.25))-set(bonds(x*B,1.25))],[list(b) for b in set(bonds(x*B,1.25))-set(bonds(X,1.25))]],elements=''.join(sym[z] for z in Z),xyz=(x*B).round(5).tolist())))

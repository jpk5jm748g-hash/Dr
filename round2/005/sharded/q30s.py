#!/usr/bin/env python3
"""005, Q30 rows: verified count of natural poles with nonuniform loss (relaxed a_r, strict a_s=1/500).
A~(z) = (z+a_s)/z * A(z) = K' + h_s(z) C' + (z+a_s) g Ports + alpha(z) Kr' + beta(z) Cr',
K',C' = uniform-form matrices (relaxed L/sc, C*sc), Kr',Cr' = relaxed-only parts (supported on 480 nodes).
Eigen-congruence Y^T A~ Y = D(z) + P^T W(z) P + E1 + h E2, P = rows of Y on the 484 relaxed+port nodes.
det(D+P^T W P) = prod d_j * det S(z), S = I + W P D^{-1} P^T (484x484).
Winding of det S by trace-log increments with rigorous remainder; Rouche homotopy for E.
Rigour model: IEEE binary64 round-to-nearest with a-priori bounds (as for the Q500 certificate);
root locations of d_j in exact rationals.  usage: q30.py sc ar r   (e.g. 21/20 1/30 0.014)"""
import sys,time,json,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))   # part-1 p005_build.py, net.py
import numpy as np, scipy.sparse as sp, scipy.linalg as sl
from fractions import Fraction as F
from p005_build import matrices
from net import build,bdist
import hashlib
DR=os.environ.get('DR','0')=='1'      # directed-rounding replay: no 1e-8 eigensolver margin, no 1e-14 EPS (dr005.py)
if DR:
    sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
    import dr005
u=2.0**-53
DEADLINE=float(os.environ.get('DEADLINE','1e30'))   # seconds after start; stop cleanly and record the s reached
def gam(n): return n*u/(1-n*u)
t0=time.time()
SC=F(sys.argv[1]); AR=F(sys.argv[2]); RAD=float(sys.argv[3]); EDGE=int(sys.argv[4]) if len(sys.argv)>4 else -1
SA=float(F(sys.argv[5])) if len(sys.argv)>5 else 0.0; SB=float(F(sys.argv[6])) if len(sys.argv)>6 else 1.0
K,C,N=matrices(SC)
# relaxed-only stamps, same scaling
parts=build()
Kr=[dict() for _ in range(N)]; Cr=[dict() for _ in range(N)]
def st(M,i,j,w):
    if j<0: M[i][i]=M[i].get(i,0)+w; return
    for (p,q,s) in ((i,i,1),(j,j,1),(i,j,-1),(j,i,-1)): M[p][q]=M[p].get(q,0)+s*w
relnodes=set()
for k,i,j,a in parts:
    if bdist(i,j)>9:
        relnodes.add(i); 
        if j>=0: relnodes.add(j)
        if k=='C': st(Cr,i,j,a*SC)
        else: st(Kr,i,j,a/SC)
Ridx=sorted(relnodes)+[2688,2689,2690,2691]; nR=len(Ridx); pos={v:k for k,v in enumerate(Ridx)}
def tosp(M):
    r=[];c=[];v=[]
    for i in range(N):
        for j,x in M[i].items():
            if x!=0: r.append(i);c.append(j);v.append(float(x))
    return sp.csr_matrix((v,(r,c)),shape=(N,N))
def restrict(M):
    A=np.zeros((nR,nR))
    for i in range(N):
        for j,x in M[i].items():
            if x!=0: A[pos[i],pos[j]]=float(x)   # every relaxed stamp lies inside Ridx x Ridx
    return A
Ks=tosp(K); Cs=tosp(C)
KrR=restrict(Kr); CrR=restrict(Cr)
nKr=np.linalg.norm(KrR,'fro')*(1+4*u)*(1+u); nCr=np.linalg.norm(CrR,'fro')*(1+4*u)*(1+u)
# spectral norms (symmetric eigensolver, backward stable): margin 1e-8*Frobenius
nKr2=np.abs(np.linalg.eigvalsh(KrR)).max()+1e-8*nKr; nCr2=np.abs(np.linalg.eigvalsh(CrR)).max()+1e-8*nCr
if DR:   # verified spectral norms of the float matrices KrR, CrR; the restriction rounding is inside nKr, nCr's (1+4u)
    nKr2=dr005.vnorm2_sym(KrR,4*u*nKr); nCr2=dr005.vnorm2_sym(CrR,4*u*nCr)
cache=os.environ.get('EIGCACHE_DIR','.')+'/eig_sc%s.npz'%str(SC).replace('/','_')
m=max(np.diff(Ks.indptr).max(),np.diff(Cs.indptr).max())
if os.path.exists(cache):
    zz=np.load(cache); lam=zz['lam']; Y=zz['Y']
else:
    assert os.environ.get('EIG_MUST_EXIST','0')!='1', 'shared eigen-cache missing: '+cache
    lam,Y=sl.eigh(Ks.toarray(),Cs.toarray()); np.savez(cache,lam=lam,Y=Y)
# Every shard of one contour must use the SAME (lam, Y): the arg-increments of det S on different arcs only add
# up to the winding of one function if S is built from one congruence. The hash goes into the shard json.
EIGHASH=hashlib.sha256(np.ascontiguousarray(lam).tobytes()+np.ascontiguousarray(Y).tobytes()).hexdigest()
if os.environ.get('EIG_ONLY')=='1': print('eig cache',cache,EIGHASH); sys.exit(0)
def resid(Ms,target):
    Fm=Ms@Y; G=Y.T@Fm; Ef=G-target
    absM=abs(Ms); nY=np.linalg.norm(Y,'fro'); nF=np.linalg.norm(Fm,'fro')
    rowsum=np.asarray(absM.sum(axis=1)).ravel().max()
    b=(u*(1+u)+gam(m))*nY*rowsum*nY*(1+gam(m)) + gam(N)*nY*nF + u*np.linalg.norm(G,'fro')
    return (np.linalg.norm(Ef,'fro')+b)*(1+1e-6)
E1=resid(Ks,np.diag(lam)); E2=resid(Cs,np.eye(N)); assert E2<0.5
print('||E1||<=%.3e ||E2||<=%.3e nR=%d (%.1fs)'%(E1,E2,nR,time.time()-t0),flush=True)
as_=1/500; asF=F(1,500); ar=float(AR); g=4/25
# Bordered determinant (from the G3 deflated code q30d.py): env LAMSTAR = comma list of eigenvalues lambda_j (j in J)
# kept explicitly.  T = [[I + W P' D'^{-1} P'^T, W P_J], [-P_J^T, D_J]],  det T = prod_{j in J}(lambda_j+h) det S.
# Each LAMSTAR value must match exactly one lambda of the shared eigen-cache within 1e-9 (the matched floats are
# recorded in the json; the merger subtracts the exact arg change of the explicit factors).
lamall=lam
LS=[float(x) for x in os.environ.get('LAMSTAR','').split(',') if x.strip()]
Jm=np.zeros(len(lam),bool)
for l0 in LS:
    hit=np.abs(lam-l0)<1e-9; assert hit.sum()==1,('LAMSTAR value does not match exactly one eigenvalue',l0,hit.sum()); Jm|=hit
assert Jm.sum()==len(LS); nJ=int(Jm.sum())
lamJ=lam[Jm]; Pfull=Y[Ridx,:]; PJ=Pfull[:,Jm]; P=Pfull[:,~Jm]; lam=lam[~Jm]
Pn2=(P**2).sum(axis=0)*(1+(nR+2)*u)          # ||p_j||^2 upper
if nJ:
    nPJF=np.linalg.norm(PJ,'fro')*(1+u*nR); nPJ2=np.linalg.norm(PJ,2)+1e-8*nPJF
    if DR: nPJ2=dr005.vnorm2(PJ,nPJF)
nT=nR+nJ
print('bordered (deflated) modes',nJ,[repr(float(x)) for x in lamJ],'T size',nT,flush=True)
portmask=np.zeros(nR); portmask[-4:]=1
def h(z): return z*(z+as_)/(1+as_*z)
def alpha(z): return (as_-ar)/(z+ar)
def beta(z): return (as_-ar)*z*z*(z+as_)/((1+ar*z)*(1+as_*z))
EPS=1e-14                 # float evaluation error of h, alpha, beta, z+a_s (|z|<=1.02; few ops)
def evalerr(z,hz,a0,b0,zg):
    # DR: exact rational errors at this z (exact a_s=1/500, a_r=AR, g=4/25); else the a priori allowance EPS
    if DR: return dr005.eval_exact(z,hz,a0,b0,zg,asF,AR,F(4,25))
    return EPS,EPS,EPS,EPS*g
LH=2.1; LA=0.035; LB=0.106  # sup |h'|,|alpha'|,|beta'| on both squares (derived in report)
assert ar<=1/30+1e-15
def count_lambda(r):
    rF=F(str(r)); n=0; mg=1.0
    for l in lamall:               # all modes (the J modes are counted here too; det T / prod d_J = det S)
        L=F(l); disc=L-asF*asF*(1+L)**2/4
        if disc<=0: continue
        lo2=(1-rF)**2; hi2=(1+rF)**2
        assert disc!=lo2 and disc!=hi2 and asF*(1+L)/2<rF
        if lo2<disc<hi2: n+=1
        mg=min(mg,float(min(abs(disc-lo2),abs(disc-hi2))))
    return n,mg
gN=gam(N+4); gR=gam(2*nR+2*nJ+4)
def Sfun(z):
    hz=h(z); dj=np.abs(lam+hz)
    a0=alpha(z); b0=beta(z); zg=(z+as_)*g
    eh,ea,eb,ezg=evalerr(z,hz,a0,b0,zg)
    dlo=dj*(1-4*u)-eh-4*u*(1+np.abs(lam)); assert dlo.min()>0
    w=1/(lam+hz)
    Gf=(P*w.real)@P.T+1j*((P*w.imag)@P.T)
    ew=(eh+4*u*(1+np.abs(lam)))*1.01/dlo**2+8*u/dlo+2*gN/dlo
    errG=np.sum(Pn2*ew)
    Wf=a0*KrR+b0*CrR; Wf[-4,-4]+=zg; Wf[-3,-3]+=zg; Wf[-2,-2]+=zg; Wf[-1,-1]+=zg
    errW=(ea+3*u*abs(a0))*nKr+(eb+3*u*abs(b0))*nCr+(ezg+2*u*abs(zg))*2+4*u*np.linalg.norm(Wf,'fro')
    nW=np.linalg.norm(Wf,'fro')*(1+u*nR); nG=np.linalg.norm(Gf,'fro')*(1+u*nR)
    Sf=np.eye(nR)+Wf@Gf
    errS=(nW*errG+errW*nG+errW*errG+gR*nW*nG+u*np.linalg.norm(Sf,'fro'))*1.0001
    Wb=abs(a0)*nKr2+abs(b0)*nCr2+abs(zg)+errW     # >= ||W(z)||_2 exact
    if not nJ: return dict(S=Sf,errS=errS,dlo=dlo,h=hz,Wb=Wb,eh=eh)
    WPJ=Wf@PJ
    e12=(errW*nPJF+gR*nW*nPJF)*1.0001
    dJ=lamJ+hz; e22=np.sum(eh+4*u*(1+np.abs(lamJ)))
    T=np.zeros((nT,nT),complex); T[:nR,:nR]=Sf; T[:nR,nR:]=WPJ; T[nR:,:nR]=-PJ.T; T[nR:,nR:]=np.diag(dJ)
    return dict(S=T,Sc=Sf,errSc=errS,errS=errS+e12+e22,dlo=dlo,h=hz,Wb=Wb,eh=eh)
def inv_info(Q):
    Sf=Q['S']; R=np.linalg.inv(Sf); nRF=np.linalg.norm(R,'fro')*(1+u*nT); nSF=np.linalg.norm(Sf,'fro')*(1+u*nT)
    res=np.linalg.norm(R@Sf-np.eye(nT),'fro')
    eR=res+gR*nRF*nSF+nRF*Q['errS']
    assert eR<0.5
    nR2=dr005.vnorm2(R,nRF) if DR else np.linalg.norm(R,2)+1e-8*nRF
    Q['R']=R; Q['nSinv']=nR2/(1-eR); Q['nRF']=nRF; Q['nSinvF']=nRF/(1-eR)
    Q['ImSR']=(res+gR*nRF*nSF+Q['errS']*nRF)*np.sqrt(nT)   # >= ||I - R S0||_* (exact S0; res is the residual of R S0f - I)
    if nJ:   # S_c inverse bound (for the Rouche step, block inverse)
        Sc=Q['Sc']; Rc=np.linalg.inv(Sc); nRcF=np.linalg.norm(Rc,'fro')*(1+u*nR)
        eRc=np.linalg.norm(Rc@Sc-np.eye(nR),'fro')+gR*nRcF*np.linalg.norm(Sc,'fro')*(1+u*nR)+nRcF*Q['errSc']
        assert eRc<0.5
        Q['nScinv']=((dr005.vnorm2(Rc,nRcF) if DR else np.linalg.norm(Rc,2)+1e-8*nRcF))/(1-eRc)
    return Q
def lmax(c):
    # upper bound for lambda_max(P diag(c) P^T), c>0: symmetric eigensolver + rounding margins
    if DR:
        c=c*(1+2*u)                       # weights rounded up (lambda_max is monotone in positive weights)
        A=(P*c)@P.T
        # |fl(A) - P diag(c) P^T| <= gamma_{N+1} |P| diag(c) |P|^T, whose 2-norm is <= its trace = sum_j c_j ||p_j||^2
        return dr005.vlmax(A,gam(N+2)*float(np.sum(c*Pn2))*(1+gam(N+2)))
    A=(P*c)@P.T
    return (np.linalg.eigvalsh(A).max()+1e-8*np.trace(A))*(1+gam(N))
def segment(Q0,z0,z1,Q1=None):
    t=abs(z1-z0)+1e-12
    dmin=Q0['dlo']-LH*t
    if dmin.min()<=0: return None
    if 'PD0' not in Q0: Q0['PD0']=np.sqrt(lmax(1/Q0['dlo']**2))
    Gn=lmax(1/dmin); DP=np.sqrt(lmax(1/dmin**2))
    dW=(LA*nKr2+LB*nCr2+g)*t
    if not nJ:
        q=Q0['nSinv']*(dW*Gn+Q0['Wb']*LH*t*Q0['PD0']*DP)
        if q>0.5: return None
        # Rouche margin on the segment (Woodbury)
        nSz=Q0['nSinv']/(1-q)
        Minv=1/dmin.min()+DP**2*nSz*(Q0['Wb']+dW)
    else:
        dSc=dW*Gn+Q0['Wb']*LH*t*Q0['PD0']*DP
        q=Q0['nSinv']*(dSc+dW*nPJ2+LH*t)
        if q>0.5: return None
        qc=Q0['nScinv']*dSc
        if qc>0.5: return None
        # Rouche margin on the segment: block bound for ||M^{-1}|| (J-block Schur complement = block of T^{-1})
        nTz=Q0['nSinv']/(1-q); nScz=Q0['nScinv']/(1-qc); Wz=Q0['Wb']+dW
        Mcc=1/dmin.min()+DP**2*nScz*Wz
        Aab=DP*nScz*Wz*nPJ2
        Minv=Mcc+(1+Aab)**2*nTz
    hmax=abs(Q0['h'])+LH*t+Q0['eh']
    rho=Minv*(E1+hmax*E2)
    if rho>=0.5: return None
    if Q1 is None: Q1=Sfun(z1)
    dS=np.linalg.norm(Q1['S']-Q0['S'],'fro')*(1+2*u*nT)+Q0['errS']+Q1['errS']
    Xf=Q0['R']@Q1['S']-np.eye(nT)
    nXf=np.linalg.norm(Xf,'fro')
    nS1=np.linalg.norm(Q1['S'],'fro')*(1+u*nT)
    # ||X - Xf||_F, X = S0^{-1} S1 - I exact
    # (S0^-1 - R) S1 = (I - R S0)(I + X) with ||X||_2 <= q (G3 tightened form), or <= ||S0^-1|| ||I-RS0|| ||S1||: take the min
    cX=min(Q0['nSinv']*nS1*(1+1e-12), 1+q)
    dX=cX*Q0['ImSR']/np.sqrt(nT)+Q0['nRF']*Q1['errS']+gR*Q0['nRF']*nS1+u*nXf
    x1=min(nXf+dX, Q0['nSinvF']*dS)
    q2=min(q,x1)
    t1=np.trace(Xf); t2=np.sum(Xf*Xf.T)
    # |tr X - tr Xf| <= ||S0^{-1}|| ||I-S0R||_* ||S1|| + ||R||_F errS1 + rounding ;  |tr X^2 - tr Xf^2| <= dX(2 nXf + dX)
    e1=cX*Q0['ImSR']+Q0['nRF']*Q1['errS']+gR*Q0['nRF']*nS1+nT*u
    e2=dX*(2*nXf+dX)+gam(nT)*nXf*nXf
    T=t1-t2/2
    rem=q2*x1*x1/(3*(1-q2))
    terr=e1+e2/2
    return dict(theta=T.imag, err=rem+terr, q=q, rho=rho, x1=x1, Q1=Q1)
def wind(r):
    cs=[complex(-r,1-r),complex(r,1-r),complex(r,1+r),complex(-r,1+r),complex(-r,1-r)]
    tot=0.0; err=0.0; nseg=0; nev=0; qmax=0; rhomax=0
    edges=range(4) if EDGE<0 else [EDGE]
    for e in edges:
        A_,B_=cs[e],cs[e+1]; s=SA if EDGE>=0 else 0.0; send=SB if EDGE>=0 else 1.0; step=1/256
        Q0=inv_info(Sfun(A_+(B_-A_)*s)); nev+=1
        while s<send-1e-15:
            st_=min(step,send-s)
            z0=A_+(B_-A_)*s; z1=A_+(B_-A_)*(s+st_) if s+st_<send-1e-15 else A_+(B_-A_)*send
            if send==1.0 and s+st_>=1-1e-15: z1=B_
            res=segment(Q0,z0,z1)
            nev+=1
            if time.time()-t0>DEADLINE:
                STOP['reason']='deadline'; break
            if res is None or res['err']>ERRSEG:
                step/=2
                if step<=MINSTEP: STOP['reason']='step underflow at s=%r'%s; break
                continue
            tot+=res['theta']; err+=res['err']; qmax=max(qmax,res['q']); rhomax=max(rhomax,res['rho'])
            Q0=inv_info(res['Q1']); s+=st_; nseg+=1; step=min(step*1.4,1/16)
            if nseg%25==0: print('  s=%.6f segs %d evals %d theta %.6f err %.2e q %.3f %.0fs'%(s,nseg,nev,tot,err,res['q'],time.time()-t0),flush=True)
        STOP['s_reached']=s
        print(' edge',e,'segs',nseg,'evals',nev,'theta',tot,'err',err,'reached s=%r'%s,STOP.get('reason','complete'),'%.0fs'%(time.time()-t0),flush=True)
    if EDGE>=0: return None,nseg,nev,qmax,rhomax,err,tot
    w=tot/(2*np.pi); W=int(round(w))
    assert abs(tot-2*np.pi*W)+err<np.pi*0.99, (tot,err)
    return W,nseg,nev,qmax,rhomax,err,tot
STOP={}
ERRSEG=float(os.environ.get('ERRSEG','5e-4'))
MINSTEP=float(os.environ.get('MINSTEP','1e-10'))
nl,mg=count_lambda(RAD)
print('lambda roots inside',nl,'min sq margin',mg,flush=True)
W,ns,nev,qm,rm,err,tot=wind(RAD)
assert EDGE>=0, 'sharded runner: give an edge and an arc'
sr=STOP['s_reached']; sr=SB if sr>=SB-1e-15 else sr     # the loop ends at exactly send when complete
out=dict(eig_sha256=EIGHASH,stop=STOP.get('reason','complete'),s_reached=sr,sa_req=SA,sb_req=SB,sa_str=sys.argv[5],sb_str=sys.argv[6],sc=str(SC),ar=str(AR),r=RAD,E1=E1,E2=E2,lambda_roots_inside=nl,min_sq_margin=mg,winding=W,count=(nl+W) if W is not None else None,edge=EDGE,sa=SA,sb=SB,
         segments=ns,evals=nev,qmax=qm,rhomax=rm,total_theta=tot,total_err=err,seconds=time.time()-t0)
print(out)
out['sb']=sr   # certified arc is [sa, s_reached]
# bordered arcs: total_theta is the arg change of det T; the merger subtracts the explicit factors' arg change
out['directed_rounding']=DR; out['deflated']=nJ; out['lamJ']=[repr(float(x)) for x in lamJ]
json.dump(out,open(os.environ.get('OUTJSON','q30s_e%d_%r_%r.json'%(EDGE,SA,SB)),'w'),indent=1)

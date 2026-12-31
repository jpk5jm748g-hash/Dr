"""Interval proof of the temperature range 20 to 80 C for the ten-tonne orbit.
The static recoil c runs through [0.05,0.0581]. The matrices are quadratic forms in the orbit constants (alpha,b,beta) with fixed coefficient
arrays (rounded to 14 digits). For every part of the interval
  1. the orbit constants are enclosed by the Krawczyk operator,
  2. X=-(Ac'P+P Ac+W1+lam W2+P(N1+N2/lam)P) at the middle and its derivative on the whole part are enclosed in outward rounded interval arithmetic,
  3. X>0 is proved by exact elimination on the midpoint minus the norm of the radius.
One matrix P is used for the whole interval if possible. Nothing is interpolated.
usage: wide_orbit_interval.py LA DA HA PARTS
"""
import sys,json,numpy as np,mpmath as mp
from fractions import Fraction as F
import wide_orbit as w,wide_orbit_range as r
from scipy.linalg import eigvals
iv=mp.iv;iv.prec=90
C0,C1=.05,.0581
la,da,ha=map(float,sys.argv[1:4]);NP=int(sys.argv[4])
# controller and P, as in wide_orbit_range.py
o,N1,W1,N2,W2,rt=r.forms(la,da,ha,.05);best=(1e9,None)
for lam in 10.**np.arange(-1,.6,.25):
    if r.ric(o,N1,W1,N2,W2,50.,lam) is None:continue
    lo,hi=1e-2,50.
    for _ in range(26):
        m=(lo*hi)**.5
        if r.ric(o,N1,W1,N2,W2,m,lam) is None:lo=m
        else:hi=m
    if hi<best[0]:best=(hi,lam)
g,lam=best;gu=max(g*1.05,min(.97,g*1.15));K,_=r.ric(o,N1,W1,N2,W2,gu,lam);K=np.array([[float('%.6g'%v) for v in K[0]]]);lam=round(lam,4)
w.sig*=1.162;CHI=.0581
def solveP(c,eps):
    o_,N1,W1,N2,W2,_=r.forms(la,da,ha,c,chi=CHI);Ac,Q1,Q2=r.closed(o_,K,W1,W2);E=np.zeros((11,11));E[5:10,5:10]=N1+N2/lam;Q=Q1+lam*Q2+eps*np.eye(11)
    v,V=np.linalg.eig(np.block([[Ac,E],[-Q,-Ac.T]]));k=np.argsort(v.real)[:11]
    if np.abs(v.real).min()<1e-9:return None
    P=np.real(V[11:,k]@np.linalg.inv(V[:11,k]));P=(P+P.T)/2;return P if np.linalg.eigvalsh(P).min()>0 else None
# coefficient arrays
a,L,d,h,J,l=o.a,o.L,o.d,o.h,o.J,o.l;V=w.M/w.rho;p=w.Br/w.mu0*V;q0=np.array([0,d,-h]);X,W=w.quad(a,L,(6,20,6));e=.02;E5=np.eye(5)
def BB(y,Z=X):R=w.rot(np.asarray(y)[3:]);return [f@R for f in w.basis(Z@R.T+q0+l*np.asarray(y)[:3])]
st={}
def S(*k):
    if k not in st:st[k]=BB(np.array(k,float)*e)
    return st[k]
def d1(j,q):
    v=lambda m:S(*[m*(i==j) for i in range(5)])[q];return (45*(v(1)-v(-1))-9*(v(2)-v(-2))+(v(3)-v(-3)))/60/e
def d2(i,j,q):
    if i==j:
        v=lambda m:S(*[m*(z==j) for z in range(5)])[q];return (270*(v(1)+v(-1))-27*(v(2)+v(-2))+2*(v(3)+v(-3))-490*v(0))/180/e**2
    v=lambda s,t:S(*[s*(z==i)+t*(z==j) for z in range(5)])[q];f=lambda m:(v(m,m)-v(m,-m)-v(-m,m)+v(-m,-m))/4/(m*e)**2;return (15*f(1)-6*f(2)+f(3))/10
F0=S(0,0,0,0,0);F1=[[d1(j,q) for j in range(5)] for q in range(3)];F2=[[[d2(min(i,j),max(i,j),q) for j in range(5)] for i in range(5)] for q in range(2)]
dot=lambda A,B:float((W[:,None]*A*B).sum());ez=lambda A:float((W*A[:,2]).sum())
Lz=np.array([[ez(F1[q][j]) for j in range(5)] for q in range(3)]);Hz=np.array([[[ez(F2[q][i][j]) for j in range(5)] for i in range(5)] for q in range(2)])
Dg=np.array([[[dot(F0[q],F1[s][j]) for j in range(5)] for s in range(3)] for q in range(3)])               # B0_q . B1_s,j
DD=np.array([[[[dot(F1[q][i],F1[s][j]) for j in range(5)] for i in range(5)] for s in range(2)] for q in range(2)])
D2=np.array([[[[dot(F0[q],F2[s][i][j]) for j in range(5)] for i in range(5)] for s in range(2)] for q in range(2)])
def quadform(Z,wt):                                                                        # T_j=al*t0_j+b*t1_j (j<5), T_5=beta*t2
    def B(y):R=w.rot(y[3:]);return [f@R for f in w.basis(Z@R.T+q0+l*y[:3])]
    T=[[None]*5,[None]*5]
    for j in range(5):
        v=[B(m*e*E5[j]) for m in(1,-1,2,-2,3,-3)]
        for q in(0,1):T[q][j]=(45*(v[0][q]-v[1][q])-9*(v[2][q]-v[3][q])+(v[4][q]-v[5][q]))/60/e
    t=[*T[0],*T[1],w.basis(Z+q0)[2]];return np.array([[float((wt[:,None]*x*y).sum()) for y in t] for x in t])
QV=quadform(X,W);R_=np.hypot(a,L/2);XE,WE=r.ball(R_);QE=quadform(XE,WE)
# vector potential in the minimizing polynomial gauge, linear in (alpha,b,beta)
tq,tw=np.polynomial.legendre.leggauss(8);tq=(tq+1)/2;tw=tw/2;As=[0]*11
for t,wt in zip(tq,tw):
    Xt=t*X;b0=lambda y:[ff@w.rot(y[3:]) for ff in w.basis(Xt@w.rot(y[3:]).T+q0+l*np.asarray(y[:3]))]
    for j in range(5):
        v=[b0(m*e*E5[j]) for m in(1,-1,2,-2,3,-3)]
        for q in(0,1):As[5*q+j]=As[5*q+j]+wt*t*np.cross((45*(v[0][q]-v[1][q])-9*(v[2][q]-v[3][q])+(v[4][q]-v[5][q]))/60/e,X)
    As[10]=As[10]+wt*t*np.cross(b0(np.zeros(5))[2],X)
Y=X/a;pw=lambda c_,n_:c_**n_ if n_>=0 else 0*c_;gs=[]
import itertools
for i,j,m in itertools.product(range(6),repeat=3):
    if 0<i+j+m<=5:gs.append(np.stack([i*pw(Y[:,0],i-1)*Y[:,1]**j*Y[:,2]**m,j*Y[:,0]**i*pw(Y[:,1],j-1)*Y[:,2]**m,m*Y[:,0]**i*Y[:,1]**j*pw(Y[:,2],m-1)],1))
sw=np.sqrt(W)[:,None];Gm=np.array([(sw*x).ravel() for x in gs]).T;Am=np.array([(sw*x).ravel() for x in As]).T;Am=Am-Gm@np.linalg.lstsq(Gm,Am,rcond=None)[0];QA=Am.T@Am
class Du:                                                                                  # interval value and derivative with respect to c
    __slots__=('v','d')
    def __init__(q,v,d=0):q.v=v;q.d=d
    def __add__(q,o):return Du(q.v+o.v,q.d+o.d) if isinstance(o,Du) else Du(q.v+o,q.d)
    __radd__=__add__
    def __neg__(q):return Du(-q.v,-q.d)
    def __sub__(q,o):return Du(q.v-o.v,q.d-o.d) if isinstance(o,Du) else Du(q.v-o,q.d)
    def __rsub__(q,o):return Du(o-q.v,-q.d)
    def __mul__(q,o):return Du(q.v*o.v,q.v*o.d+q.d*o.v) if isinstance(o,Du) else Du(q.v*o,q.d*o)
    __rmul__=__mul__
    def __truediv__(q,o):
        if isinstance(o,Du):r_=q.v/o.v;return Du(r_,(q.d-r_*o.d)/o.v)
        return Du(q.v/o,q.d/o)
    def __rtruediv__(q,o):r_=o/q.v;return Du(r_,-r_*q.d/q.v)
def dsqrt(x):
    if isinstance(x,Du):r_=iv.sqrt(x.v);return Du(r_,x.d/(2*r_))
    return iv.sqrt(x)
# interval helpers
I=lambda x:iv.mpf(repr(float('%.14g'%x)));ivm=lambda A:[[I(v) for v in row] for row in np.atleast_2d(A)]
Mz=iv.mpf(repr(float(w.Br)))/(4*iv.pi*iv.mpf('1e-7'));mu=4*iv.pi*iv.mpf('1e-7');Mg=I(w.M*w.g);IM=I(w.M);Id,Il,IJ=I(d),I(l),I(J);sg=I(w.sig);chi=iv.mpf(repr(float(CHI)))
lz,dg=[[I(v) for v in q] for q in Lz],[[[I(v) for v in s] for s in q] for q in Dg]
def grad(al,b,c,j):
    P_=(al,b);return Mz*(al*lz[0][j]+b*lz[1][j])+c/mu*sum(P_[q]*P_[s]*dg[q][s][j] for q in(0,1) for s in(0,1))
def eqs(al,b,c):return (grad(al,b,c,2)-Mg*Il,grad(al,b,c,4))
def jac(al,b,c):
    P_=(al,b);return [[Mz*lz[k][j]+c/mu*sum(P_[s]*(dg[k][s][j]+dg[s][k][j]) for s in(0,1)) for k in(0,1)] for j in(2,4)]
lo_=lambda x:float(mp.mp.make_mpf(x._mpi_[0]));hi_=lambda x:float(mp.mp.make_mpf(x._mpi_[1]));mid=lambda x:(lo_(x)+hi_(x))/2
def orbit_box(c0,c1):
    c=iv.mpf([repr(float(c0)),repr(float(c1))]);oc=w.Orbit(la,da,ha,chi=(c0+c1)/2);x0=[iv.mpf(repr(float(oc.al))),iv.mpf(repr(float(oc.b)))]
    Jm=np.array([[mid(v) for v in row] for row in jac(*x0,c)]);Yv=np.linalg.inv(Jm);Yi=[[iv.mpf(repr(float(v))) for v in row] for row in Yv];f=eqs(*x0,c)
    st_=[sum(Yi[i][k]*f[k] for k in(0,1)) for i in(0,1)];rr=[1.5*max(abs(lo_(s)),abs(hi_(s)))+1e-14 for s in st_]
    for _ in range(20):
        B=[x0[i]+iv.mpf([repr(float(-rr[i])),repr(float(rr[i]))]) for i in(0,1)];Jb=jac(*B,c)
        Kr=[x0[i]-st_[i]+sum(((1 if i==k else 0)-sum(Yi[i][m]*Jb[m][k] for m in(0,1)))*(B[k]-x0[k]) for k in(0,1)) for i in(0,1)]
        if all(Kr[i].a>B[i].a and Kr[i].b<B[i].b for i in(0,1)):return c,Kr,[mid(v) for v in x0]        # unique solution in the box
        rr=[2*v for v in rr]
    raise SystemExit('Krawczyk failed')
hz,dd_,d2_=[[[I(v) for v in row] for row in q] for q in Hz],[[[[I(v) for v in row] for row in s] for s in q] for q in DD],[[[[I(v) for v in row] for row in s] for s in q] for q in D2]
qv,qe,qa=ivm(QV),ivm(QE),ivm(QA);KI=[I(v) for v in K[0]];Lam=I(lam)
def form(q,al,b,be):                                                                       # 6x6 block of a quadratic form
    P_=(al,b);R=[[iv.mpf(0)]*6 for _ in range(6)]
    for i in range(5):
        for j in range(5):R[i][j]=sum(P_[x]*P_[y]*q[5*x+i][5*y+j] for x in(0,1) for y in(0,1))
        R[i][5]=R[5][i]=sum(P_[x]*be*q[5*x+i][10] for x in(0,1))
    R[5][5]=be*be*q[10][10];return R
def matrices(c,al,b):
    P_=(al,b);Om2=-grad(al,b,c,1)/(IM*Id*Il);Om=dsqrt(Om2);U=IM*Om2*IJ;be=IM*Om2*Il/I(p)
    H=[[(Mz*(al*hz[0][i][j]+b*hz[1][i][j])+c/mu*sum(P_[q]*P_[s]*(dd_[q][s][i][j]+d2_[q][s][i][j]) for q in(0,1) for s in(0,1)))/U for j in range(5)] for i in range(5)]
    f=[be*(Mz*lz[2][j]+c/mu*sum(P_[q]*(dg[2][q][j]+dg[q][2][j]) for q in(0,1)))/U for j in range(5)]
    ka=I(o.ka);kin=[iv.mpf(1),iv.mpf(1),iv.mpf(0),1-ka,1-ka];A=[[iv.mpf(0)]*11 for _ in range(11)]
    for i in range(5):
        A[i][5+i]=iv.mpf(1);A[5+i][10]=f[i]
        for j in range(5):A[5+i][j]=H[i][j]+(kin[i] if i==j else 0)
    A[5][6]=iv.mpf(2);A[6][5]=iv.mpf(-2);A[8][9]=2-ka;A[9][8]=ka-2
    for j in range(11):A[10][j]=A[10][j]-KI[j]
    th,ph=iv.mpf(2),iv.mpf('0.15');q=1/(1-2*chi)**2;FV,FE,FA=form(qv,al,b,be),form(qe,al,b,be),form(qa,al,b,be);co=chi/mu/U
    S_=[[((1+th)*FV[i][j]+(1+1/th)*iv.mpf('1.75')*FE[i][j])*q for j in range(6)] for i in range(6)];cP=iv.mpf('0.4273')*I((w.M/w.rho)**(1/3))
    Dm=[[sg*Om/U*FA[i][j] for j in range(6)] for i in range(6)];W2=[[(1+ph)*Dm[i][j]+(1+1/ph)*sg*Om/U*cP**2*chi**2*S_[i][j] for j in range(6)] for i in range(6)]
    n1=[[co*FV[i][j] for j in range(5)] for i in range(5)];w1=[[co*S_[i][j] for j in range(6)] for i in range(6)];n2=[row[:5] for row in Dm[:5]]
    return A,n1,w1,n2,W2,Om
def Xmat(P,c,al,b):
    A,n1,w1,n2,w2,Om=matrices(c,al,b);Pi=[[iv.mpf(repr(float('%.12g'%v))) for v in row] for row in (P+P.T)/2];z=iv.mpf(0);n=11
    s=[[z]*n for _ in range(6)];t=[[z]*n for _ in range(6)]
    for i in range(5):s[i][i]=iv.mpf(1);t[i][5+i]=iv.mpf(1)
    s[5][10]=iv.mpf(1);t[5]=[-v for v in KI]
    con=lambda s,W_:(lambda R:[[sum(s[k][i]*R[k][j] for k in range(6)) for j in range(n)] for i in range(n)])([[sum(W_[k][m]*s[m][j] for m in range(6)) for j in range(n)] for k in range(6)])
    PA=[[sum(Pi[i][k]*A[k][j] for k in range(n)) for j in range(n)] for i in range(n)];Nn=[[n1[i][j]+n2[i][j]/Lam for j in range(5)] for i in range(5)]
    PN=[[sum(Pi[i][5+k]*Nn[k][j] for k in range(5)) for j in range(5)] for i in range(n)];q1,q2=con(s,w1),con(t,w2)
    return [[-(PA[i][j]+PA[j][i]+q1[i][j]+Lam*q2[i][j]+sum(PN[i][k]*Pi[5+k][j] for k in range(5))) for j in range(n)] for i in range(n)],Pi,Om
def positive(Xi):
    n=11;Mx=[[0]*n for _ in range(n)];r2=F(0)
    for i in range(n):
        for j in range(n):
            m=F(repr(round((mid(Xi[i][j])+mid(Xi[j][i]))/2,13)));Mx[i][j]=m
    for i in range(n):
        for j in range(n):
            q=max(abs(lo_(Xi[i][j])-float(Mx[i][j])),abs(hi_(Xi[i][j])-float(Mx[i][j])))*(1+1e-9)+1e-15;r2+=F(q)**2
    rn=float(r2)**.5*1.000001
    for i in range(n):Mx[i][i]-=F(rn)
    lo=float(np.linalg.eigvalsh(np.array([[float(v) for v in row] for row in Mx])).min());return r.posdef(Mx)[0],rn,lo
def slope(c,Kr):                                                                           # alpha'(c), b'(c) from the implicit function theorem, enclosed
    al,b=Kr;P_=(al,b);J_=jac(al,b,c);Fc=[sum(P_[q]*P_[t]*dg[q][t][j] for q in(0,1) for t in(0,1))/mu for j in(2,4)]
    det=J_[0][0]*J_[1][1]-J_[0][1]*J_[1][0];return -(J_[1][1]*Fc[0]-J_[0][1]*Fc[1])/det,-(J_[0][0]*Fc[1]-J_[1][0]*Fc[0])/det
def certify(P,c0,c1):
    """X>0 on [c0,c1] for the fixed matrix P: value at the middle and enclosed derivative (mean value theorem)"""
    m=(c0+c1)/2;cm,Km,_=orbit_box(m,m);Xm=Xmat(P,cm,*Km)[0];c,Kr,_=orbit_box(c0,c1);da_,db=slope(c,Kr)
    Xd=Xmat(P,Du(c,iv.mpf(1)),Du(Kr[0],da_),Du(Kr[1],db))[0];ha_=iv.mpf([repr(-float(c1-c0)/2*(1+1e-9)),repr(float(c1-c0)/2*(1+1e-9))])
    Xi=[[Xm[i][j]+Xd[i][j].d*ha_ if isinstance(Xd[i][j],Du) else Xm[i][j] for j in range(11)] for i in range(11)];return positive(Xi)
if __name__=='__main__':
    o_,N1,W1,N2,W2,_=r.forms(la,da,ha,.054,chi=CHI);c,Kr,x0=orbit_box(.054,.054);A,n1,w1,n2,w2,Om=matrices(c,*Kr);Ac=r.closed(o_,K,W1,W2)[0]
    df=lambda U_,V_:float(np.abs(np.array([[mid(v) for v in row] for row in U_])-V_).max())
    print('CONSISTENT',json.dumps(dict(A=df(A,Ac),N1=df(n1,N1),W1=df(w1,W1),N2=df(n2,N2),W2=df(w2,W2),Om=abs(mid(Om)-o_.Om))),flush=True)
    done=False;P=None
    for eps in (3e-1,1e-1,3e-2,1e-2,3e-3):
        P=solveP((C0+C1)/2,eps)
        if P is None:continue
        test=[positive(Xmat(P,*(lambda q:(q[0],*q[1]))(orbit_box(x,x)))[0]) for x in(C0,(C0+C1)/2,C1)]
        print('SINGLE',json.dumps(dict(eps=eps,normP=float(np.linalg.norm(P,2)),points=test)),flush=True)
        if all(t[0] for t in test):done=True;break
    if not done:
        for eps in (1e-1,3e-2,1e-2,3e-3):
            P=solveP((C0+C1)/2,eps)
            if P is not None:break
    PF=[[F(repr(float('%.12g'%v))) for v in row] for row in (P+P.T)/2];print('P positive',r.posdef(PF)[0],flush=True)
    todo=[(C0+(C1-C0)*k/NP,C0+(C1-C0)*(k+1)/NP if k<NP-1 else C1,0) for k in range(NP)][::-1];ok=0;bad=0;wl=1e9;wr=0;kk=0
    while todo:
        c0,c1,dep=todo.pop()
        if not done:P=solveP((c0+c1)/2,eps)
        q,rn,lo=certify(P,c0,c1);kk+=1
        if kk%16==1:print('PART',json.dumps(dict(interval=[c0,c1],ok=q,radius=rn,lower=lo)),flush=True)
        if q:ok+=1;wl=min(wl,lo);wr=max(wr,rn);continue
        if dep>=6:bad+=1;print('FAILED',c0,c1,rn,lo,flush=True);
        else:m=(c0+c1)/2;todo+=[(m,c1,dep+1),(c0,m,dep+1)]
        if bad>4:break
    print('RESULT',json.dumps(dict(single_P=done,parts=ok,failed=bad,largest_radius=wr,smallest_lower_bound=wl,lam=lam,eps=eps)),flush=True)
    print('PMATRIX',json.dumps([[float('%.12g'%v) for v in row] for row in P]))

"""Rigorous check of stored cell certificates. Interval arithmetic with outward rounding on numpy arrays;
second-order interval jets in s bound the behaviour between grid points; positive definiteness by a
floating Cholesky factor with an a-posteriori residual bound."""
import json,pickle,sys,numpy as np
from sdp import net,H as Hf,DS,SV
U=2.0**-52
from fast import scale
class I:
    __slots__=('a','b')
    def __init__(s,a,b=None):s.a=np.asarray(a,float);s.b=s.a if b is None else np.asarray(b,float)
    def __add__(x,y):
        y=y if isinstance(y,I) else I(y);return I(np.nextafter(x.a+y.a,-np.inf),np.nextafter(x.b+y.b,np.inf))
    __radd__=__add__
    def __neg__(x):return I(-x.b,-x.a)
    def __sub__(x,y):return x+(-(y if isinstance(y,I) else I(y)))
    def __rsub__(x,y):return (-x)+y
    def __mul__(x,y):
        y=y if isinstance(y,I) else I(y);p=np.stack(np.broadcast_arrays(x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b));return I(np.nextafter(p.min(0),-np.inf),np.nextafter(p.max(0),np.inf))
    __rmul__=__mul__
    def inv(x):
        assert (x.a>0).all();return I(np.nextafter(1/x.b,-np.inf),np.nextafter(1/x.a,np.inf))
    def __truediv__(x,y):return x*(y if isinstance(y,I) else I(y)).inv()
    def mag(x):return np.maximum(abs(x.a),abs(x.b))
    def cr(x):
        c=.5*(x.a+x.b);return c,np.nextafter(np.maximum(x.b-c,c-x.a),np.inf)*(1+4*U)
class J:  # value, first, second derivative in s
    __slots__=('v','d','e')
    def __init__(s,v,d=None,e=None):
        z=I(np.zeros(np.shape(v.a)));s.v=v;s.d=d or z;s.e=e or z
    def __add__(x,y):
        y=y if isinstance(y,J) else J(y if isinstance(y,I) else I(y));return J(x.v+y.v,x.d+y.d,x.e+y.e)
    __radd__=__add__
    def __neg__(x):return J(-x.v,-x.d,-x.e)
    def __sub__(x,y):return x+(-(y if isinstance(y,J) else J(y if isinstance(y,I) else I(y))))
    def __mul__(x,y):
        if not isinstance(y,J):y=J(y if isinstance(y,I) else I(y))
        return J(x.v*y.v,x.v*y.d+x.d*y.v,x.v*y.e+2.*(x.d*y.d)+x.e*y.v)
    __rmul__=__mul__
    def inv(x):r=x.v.inv();r2=r*r;return J(r,-(r2*x.d),2.*(r2*r)*(x.d*x.d)-r2*x.e)
def Hj(d,j,s):
    """3x3 list of jets of H_j(s); s: I array"""
    one=I(np.ones(np.shape(s.a)));S=J(s,one);r=I(d['rho']);L=I(*d['L'][j]);s2=S*S;s3=s2*S;B=[];h=[]
    g=(s2+S*L+L*L)*(L*L*L).inv()
    for i in range(3):
        t=I(*d['t'][j][i])*r;q=(s3*t+1.).inv();h.append((-q)+1.);B.append(g*I(*d['z'][j][i])*q)
    D=(B[0]+B[1]+B[2]+1.).inv();b=[x*D for x in B]
    return [[(h[k]*((1. if i==k else 0.)+(-b[i])) if i==k else -(h[k]*b[i]))*float(SV[k]/SV[i]) for k in range(3)] for i in range(3)]
def pd_floor(M):
    """rigorous lower bound of the least eigenvalue of the symmetric float matrix M"""
    w=np.linalg.eigvalsh(M)[0];n=len(M)
    for f in (.98,.9,.7,.4,.1):
        e=w*f if w>0 else w*(2-f)-1e-13
        A=M-e*np.eye(n)
        try:L=np.linalg.cholesky(A)
        except np.linalg.LinAlgError:continue
        R=A-L@L.T;bd=np.linalg.norm(R)+4*(n+4)*U*(np.linalg.norm(abs(L)@abs(L.T))+np.linalg.norm(M)+n*abs(e))
        return e-bd*(1+1e-9)
    raise ArithmeticError('no factor')
def verify(i,P,cells,box,pad=1e-10,constrained=False):
    D={d['index']:d for d in json.load(open('designs_i.json'))};d=D[i];f=DS[i];N=d['N'];n=3*N;A,O=net(f);I3=np.eye(3);B=np.kron(O-A,I3);A00=np.kron(A-np.eye(N),I3)
    P=.5*(P+P.T);assert pd_floor(P)>0;PB=P@B;worst=9
    for box_c,t,Pi,*rest in cells:
        mid=[.5*(a+b) for a,b in box_c];act=[j for j in range(N) if box_c[j][1]-box_c[j][0]>1e-6];Hm=[Hf(f,j,mid[j]) for j in range(N)];k=len(act)
        A0=A00.copy();
        for j in range(N):A0[:,3*j:3*j+3]+=B[:,3*j:3*j+3]@Hm[j]
        PA=P@A0;m=n+3*k+(1 if constrained else 0);C=np.zeros((m,m));C[:n,:n]=-(PA+PA.T)
        if constrained:sc=[max(np.linalg.norm(Hf(f,j,s)-Hm[j],2) for s in np.linspace(*box_c[j],7)) for j in act]
        else:sc=rest[1]
        ell=[]
        for q,j in enumerate(act):
            c=sc[q];C[:n,n+3*q:n+3*q+3]=-c*PB[:,3*j:3*j+3];C[n+3*q:n+3*q+3,:n]=C[:n,n+3*q:n+3*q+3].T
            ix=np.r_[3*j:3*j+3,n+3*q:n+3*q+3];C[np.ix_(ix,ix)]-=.5*(Pi[q]+Pi[q].T)
            if constrained:
                l=np.zeros(m);l[3*j:3*j+3]=SV@Hm[j];l[n+3*q:n+3*q+3]=c*SV;w=d['rho']*(pad+5e-12)*(1+1e-12)+1e-14;sx=scale(f,box_c)
                lo=l.copy();hi=-l;Lf=f['L'][j]
                lo[-1]=0. if box_c[j][1]==Lf else (-d['rho']*(Lf-box_c[j][1])+w)/sx;hi[-1]=0. if box_c[j][0]==Lf else (d['rho']*(Lf-box_c[j][0])+w)/sx;ell+=[lo,hi]  # a face at L is the exact equilibrium value
        if constrained and len(rest[0]):
            for (r,s),tau in zip(rest[0],rest[1]):
                assert tau>=0;C-=.5*tau*(np.outer(ell[r],ell[s])+np.outer(ell[s],ell[r]))
            dead=all(ell[r][-1]==0. and ell[s][-1]==0. for r,s in rest[0])
            floor=pd_floor(C[:-1,:-1] if dead else C)
        elif constrained:floor=pd_floor(C[:-1,:-1])
        
        else:floor=pd_floor(C)
        floor-=1e-13*(1+abs(P).sum()+sum(np.abs(p).sum() for p in Pi))   # forming errors of C
        # loss from the frozen stages and from the multiplier inequalities between grid points
        loss=0.;extra=0.
        for j in range(N):
            if j in act:continue
            a,b=box[j];s=I(np.array([a-pad]),np.array([min(1.,b+pad)]));Hh=Hj(d,j,s)
            r=np.array([[max(abs(Hh[p][q].v.a[0]-Hm[j][p,q]),abs(Hh[p][q].v.b[0]-Hm[j][p,q])) for q in range(3)] for p in range(3)])*(1+1e-12)+1e-15
            extra+=2*np.linalg.norm(PB[:,3*j:3*j+3])*np.linalg.norm(r)*1.000001
        for q,j in enumerate(act):
            a,b=box_c[j];a-=pad;b=min(1.,b+pad);p=.5*(Pi[q]+Pi[q].T);c=sc[q];nseg=12
            # curvature bound on pieces
            e=np.linspace(a,b,nseg+1);e[0]=a;e[-1]=b;X=Hj(d,j,I(e[:-1],e[1:]))
            F=lambda g:np.sqrt(sum(g(X[u][v])**2 for u in range(3) for v in range(3)))*(1+1e-12)
            h0=np.sqrt(sum(np.maximum(abs(X[u][v].v.a-Hm[j][u,v]),abs(X[u][v].v.b-Hm[j][u,v]))**2 for u in range(3) for v in range(3)))/c*1.000001;h1=F(lambda y:y.d.mag())/c;h2=F(lambda y:y.e.mag())/c
            n12=np.linalg.norm(p[:3,3:],2)*1.000001;n22=np.linalg.norm(p[3:,3:],2)*1.000001
            K=2*n12*h2+2*n22*(h0*h2+h1*h1)     # sup |G''| on each piece
            wd=(b-a)/nseg;lossj=-9.
            need=max(floor,1e-9)*.4/k if False else floor*.4
            for g in range(nseg):
                m_=max(1,int(np.ceil(wd*np.sqrt(K[g]/(8*need)))));pt=np.linspace(e[g],e[g+1],m_+1);pt[-1]=e[g+1];Y=Hj(d,j,I(pt));
                Dc=np.zeros((len(pt),3,3));Dr=np.zeros((len(pt),3,3))
                for u in range(3):
                    for v in range(3):Dc[:,u,v],Dr[:,u,v]=((Y[u][v].v-Hm[j][u,v])*I(1/c)).cr()
                G=p[:3,:3]+p[:3,3:]@Dc+(p[:3,3:]@Dc).transpose(0,2,1)+Dc.transpose(0,2,1)@p[3:,3:]@Dc
                rr=np.sqrt((Dr**2).sum((1,2)));er=2*n12*rr+n22*rr*(2*np.sqrt((Dc**2).sum((1,2)))+rr)+1e-13*(1+np.abs(p).sum())*(1+(Dc**2).sum((1,2)))
                lm=(np.linalg.eigvalsh(G)[:,0]-er).min()-1e-13*np.abs(p).sum();lossj=max(lossj,-lm+K[g]*(wd/m_*1.000001)**2/8)
            loss=max(loss,lossj)
        marg=floor-max(loss,0)-extra;worst=min(worst,marg)
        if marg<=0:return False,(marg,floor,loss,extra)
    return True,worst
def covers(cells,box):
    """exact check that the cells tile the box (dyadic bisection tree on shared endpoints)"""
    act=[j for j in range(len(box)) if box[j][1]-box[j][0]>1e-6];S=[tuple(tuple(c[0][j]) for j in range(len(box))) for c in cells]
    def rec(b,S):
        if len(S)==1:return all(S[0][j][0]<=b[j][0] and S[0][j][1]>=b[j][1] for j in act)
        for j in act:
            for x in sorted({s[j][0] for s in S if s[j][0]>b[j][0]}):
                l=[s for s in S if s[j][1]<=x];r=[s for s in S if s[j][0]>=x]
                if l and r and len(l)+len(r)==len(S):
                    bl=list(b);br=list(b);bl[j]=(b[j][0],x);br[j]=(x,b[j][1]);return rec(tuple(bl),l) and rec(tuple(br),r)
        return False
    return rec(tuple(tuple(x) for x in box),S)
if __name__=='__main__':
    for a in sys.argv[1:]:
        i,P,c=pickle.load(open(f'cert{a}.pkl','rb'));con=int(a) in (159,174);f=DS[i]
        print(a,'cells',len(c),'tile',covers(c,f['box']),'verified',verify(i,P,c,f['box'],constrained=con),flush=True)

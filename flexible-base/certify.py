"""Exact rational certificate for layout R with flexible floors, bar joints and foundations, all 1177 states with at most two lost bars.
Usage: certify.py VA VB PHI TH   (VA = EA_eff/k, VB = 6 EI_eff/k in m^2, PHI = foundation stiffness per base point / k in 1/m,
TH: a bar with its joints stores or dissipates at least TH*k*l^2/(2L); k = Emin*ba^2)
Every inequality is decided in rational arithmetic; square roots are rounded outward with isqrt."""
import sys,json,time
from fractions import Fraction as Q
from math import isqrt
from model import *
S=10**12
def up(x):  return Q(isqrt((x.numerator*S*S)//x.denominator)+1,S)       # >= sqrt(x)
def cup(x): return Q(-((-x.numerator*S)//x.denominator),S)              # ceil on the 1e-12 grid
va,vb,phi,th=map(Q,sys.argv[1:5]);s=Q(206,100000);t0=time.time()
assert s*s*210**2*10**6<=3*250**2                                       # strain s/sqrt(3) <= 250 MPa/210 GPa
bars,segs,lines=geometry();assert len(bars)==48 and len(segs)==48 and len(lines)==24
for u,l,d,L in bars: assert sum(x*x for x in d)==L*L
def rel(u,l,base=None):
    M=[{} for _ in range(3)]
    for a in range(3):
        if u is not None:M[a][3*u+a]=M[a].get(3*u+a,Q(0))+1
        if l is not None:M[a][3*l+a]=M[a].get(3*l+a,Q(0))-1
        elif base is not None:M[a][81+3*base+a]=Q(-1)
    return M
def dot(d,M):
    r={}
    for x,row in zip(d,M):
        if x:
            for i,v in row.items(): r[i]=r.get(i,Q(0))+x*v
    return {i:v for i,v in r.items() if v}
K=[[Q(0)]*105 for _ in range(105)]
def add(w,r):
    for i,x in r.items():
        for j,y in r.items():K[i][j]+=w*x*y
BASE=[P.index((P[u%9][0]-d[0],P[u%9][1]-d[1])) if l is None else None for u,l,d,L in bars]
assert sum(x is not None for x in BASE)==16 and max(x for x in BASE if x is not None)<8
for i in range(81,105):K[i][i]+=phi
wB=[th/L for *_,L in bars];HB=[rel(u,l,x) for (u,l,_,_),x in zip(bars,BASE)];rB=[{i:v/L for i,v in dot(d,h).items()} for (_,_,d,L),h in zip(bars,HB)]
for w,r in zip(wB,rB):add(w,r)
HS=[rel(u,l) for u,l,_,_ in segs];wS=[va/4 if l==16 else va/S4U for *_,l in segs];lS=[Q(4) if l==16 else Q(5656854,10**6) for *_,l in segs]
assert {l for *_,l in segs}=={16,32} and Q(5656854,10**6)**2<32<S4U**2
for w,h,(_,_,d,l) in zip(wS,HS,segs):add(w/l,dot(d,h))                  # unit row = d/sqrt(l)
HD=[];HC=[];wL=[];l2C=[]
for a,m,b,d,l in lines:
    M=[{3*m+i:Q(1),3*a+i:Q(-1,2),3*b+i:Q(-1,2)} for i in range(3)];HD.append(M);HC.append(rel(b,a));l2C.append(l)
    w=vb/64 if l==64 else vb/S4U**3;wL.append(w)
    for r in M:add(w,r)
    add(-w/l,dot(d,M))                                                   # projection orthogonal to the chord
def inverse(A):
    n=len(A);A=[r[:]+[Q(int(i==j)) for j in range(n)] for i,r in enumerate(A)]
    for c in range(n):
        assert A[c][c]>0                                                 # all pivots positive: K0 is positive definite
        p=1/A[c][c];A[c]=[x*p if x else x for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]:
                f=A[r][c];A[r]=[x-f*y if y else x for x,y in zip(A[r],A[c])]
    return [r[n:] for r in A]
X=inverse(K);print('inverse',round(time.time()-t0,1),flush=True)
for i in (0,40,80,104):                                                      # residual
    assert all(sum(K[i][m]*X[m][j] for m in range(105))==(i==j) for j in range(105))
XB=[[sum(v*X[i][j] for i,v in r.items()) for j in range(105)] for r in rB]  # b_i X
SB=[[sum(v*XB[i][j] for j,v in r.items()) for r in rB] for i in range(48)]
groups=HB+HS+HD+HC;rows=[r for g in groups for r in g]
diag=[sum(v*w*X[i][j] for i,v in r.items() for j,w in r.items()) for r in rows]
pr=[[sum(v*XB[i][j] for j,v in r.items()) for i in range(48)] for r in rows]
print('tables',round(time.time()-t0,1),flush=True)
def small(D):
    if not D:return None
    if len(D)==1:
        x=bars[D[0]][3]/th-SB[D[0]][D[0]];assert x>0;return ((1/x,),)
    i,j=D;a=bars[i][3]/th-SB[i][i];b=bars[j][3]/th-SB[j][j];c=-SB[i][j];e=a*b-c*c;assert a>0 and e>0;return((b/e,-c/e),(-c/e,a/e))
def upd(p,D,T):
    if not D:return Q(0)
    if len(D)==1:return p[D[0]]**2*T[0][0]
    x,y=p[D[0]],p[D[1]];return x*x*T[0][0]+2*x*y*T[0][1]+y*y*T[1][1]
ST=[];
for D in STATES:
    T=small(D);v=[cup(diag[i]+upd(pr[i],D,T)) for i in range(len(rows))]
    al2=[v[3*i]+v[3*i+1]+v[3*i+2] for i in range(len(groups))];ST.append((D,T,al2,[up(x) for x in al2]))
print('states',len(ST),round(time.time()-t0,1),flush=True)
def C2(al2,al,D,R):
    c=Q(0)
    for i in range(48):
        if i not in D:
            L=bars[i][3];e=L-al[i]*R;assert e>0;c+=wB[i]*cup(al2[i]/(2*e))**2
    for i in range(48):
        e=lS[i]-al[48+i]*R;assert e>0;c+=wS[i]*cup(al2[48+i]/(2*e))**2
    for i in range(24): c+=wL[i]*cup(al2[96+i]*al2[120+i]/l2C[i])
    return c
def ok(R):
    m=Q(0)
    for D,T,al2,al in ST:
        C=up(C2(al2,al,D,R));m=max(m,C)
        if R-C*R*R<s:return None
    return m
R=None
for n in range(2100,5000,10):
    C=ok(Q(n,10**6))
    if C is not None:R=Q(n,10**6);break
assert R is not None,'no radius'
print('R',float(R),'Cmax',float(C),round(time.time()-t0,1),flush=True)
ymax=max(max(al[96:120]) for *_,al in ST)*R;hmax=max(max([al[i] for i in range(48) if i not in D]) for D,_,_,al in ST)*R
res=dict(va=str(va),vb=str(vb),phi=str(phi),th=str(th),s=float(s),R=float(R),C=float(C),beam_deflection_m=float(ymax),bar_end_relative_m=float(hmax),states=len(ST),cases=[])
def grav(m):
    g=[Q(0)]*105
    for i,x in enumerate(m):g[3*i+2]=x*Q(981,100)
    Xg=[sum(g[i]*X[i][j] for i in range(2,81,3)) for j in range(105)];gg=sum(g[j]*Xg[j] for j in range(105))
    pg=[sum(v*Xg[j] for j,v in r.items()) for r in rB];best=(Q(0),None)
    for D,T,*_ in ST:best=max(best,(cup(gg+upd(pg,D,T)),D),key=lambda t:t[0])
    return up(best[0]),best[1]
E0=Q(5,10000);TAU=20
for b in (Q(1,5),Q(225,1000),Q(1,4),Q(3,10),Q(7,20)):
    for oth in (20,30,40,50):
        ba=b-Q(2,10000)*TAU;k=190*10**6*ba*ba;m=masses(b,Q(oth));M=sum(m);U=k*s*s/2
        assert M==Q(785,100)*192*b*b+3*oth
        db=Q(0);bad=False
        for L in(3,5):
            e2=s*s/L;h=9*ba*ba/(12*L*L)-up(e2)
            if h<=0:bad=True;break
            db+=24*210*10**6*b*b*e2*(5*E0**2/L)/(2*h)
            sg=210*10**3*up(e2);sE=190*10**3*9*ba*ba/(12*L*L);assert sg<sE and sg*(1+6*E0/ba/(1-sg/sE))<=300
        if bad:continue
        G,D=grav(m);dem=Q(21,10)+db+M*Q(6,10)/8;slack=U-G*R-dem
        r=dict(side_mm=float(b*1000),other_t=oth,mass_t=float(M),U=float(U),gravity=float(G*R),demand=float(dem),slack=float(slack),worst=D,passed=slack>0,EAeff_kN=float(va*k),kb4_kN_per_m=float(vb*k/64),foundation_MN_per_m=float(phi*k/1000),joint_MN_per_m=float(k*th/(3*(1-th))/1000))
        res['cases'].append(r);print(json.dumps(r),flush=True)
print('RESULT '+json.dumps(res));print('done',round(time.time()-t0,1))

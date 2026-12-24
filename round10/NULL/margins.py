import sys, json, numpy as np
from fractions import Fraction as Fr
npz=sys.argv[1]
z=np.load(npz,allow_pickle=False)
E=Fr(1,5)  # 0.2 nT
def inv3(M):
    a,b,c=M[0];d,e,f=M[1];g,h,i=M[2]
    det=a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
    adj=[[e*i-f*h,c*h-b*i,b*f-c*e],[f*g-d*i,a*i-c*g,c*d-a*f],[d*h-e*g,b*g-a*h,a*e-b*d]]
    return [[x/det for x in r] for r in adj],det
def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def T(A): return [list(r) for r in zip(*A)]
def sqrt_lo(q):  # rational lower bound of sqrt(q)
    s=Fr(float(np.sqrt(float(q)))*(1-1e-12))
    while s*s>q: s*=Fr(999999,1000000)
    return s
def sqrt_hi(q):
    s=Fr(float(np.sqrt(float(q)))*(1+1e-12))
    while s*s<q: s*=Fr(1000001,1000000)
    return s
def pd3(M):
    m1=M[0][0]; m2=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    _,m3=inv3(M) if True else None
    return m1>0 and m2>0 and m3>0
def analyse(B,P):
    B=[[Fr(float(x)) for x in r] for r in B]; P=[[Fr(float(x)) for x in r] for r in P]
    Q=[[P[i+1][k]-P[0][k] for k in range(3)] for i in range(3)]
    Y=[[B[i+1][k]-B[0][k] for k in range(3)] for i in range(3)]
    Qi,dq=inv3(Q)
    JT=mm(Qi,Y); J=T(JT)
    Ji,dj=inv3(J)
    xs=[P[0][k]-sum(Ji[k][m]*B[0][m] for m in range(3)) for k in range(3)]
    G3=T(Qi)  # rows: grad lambda_1..3 = rows of Q^{-T}
    G=[[-sum(G3[i][k] for i in range(3)) for k in range(3)]]+G3
    wv=[sum(G3[i][k]*(xs[k]-P[0][k]) for k in range(3)) for i in range(3)]
    w=[1-sum(wv)]+wv
    if min(w)<=0: return None
    # beta^2 lower bound
    b2=min(w[k]**2/sum(x*x for x in mm([G[k]],Ji)[0]) for k in range(4))
    # sigma_min^2 lower bound
    JTJ=mm(JT,J); sv=np.linalg.svd(np.array([[float(x) for x in r] for r in J]),compute_uv=False)[2]
    s2=Fr(sv*sv*(1-1e-9))
    while not pd3([[JTJ[i][j]-(s2 if i==j else 0) for j in range(3)] for i in range(3)]): s2*=Fr(99,100)
    S=sum(sqrt_hi(sum(x*x for x in g)) for g in G)
    D2=max(sum((P[i][k]-P[j][k])**2 for k in range(3)) for i in range(4) for j in range(4))
    beta=sqrt_lo(b2); sig=sqrt_lo(s2)
    eps0=min(beta,sig/S)
    Hst=None
    if eps0>E: Hst=min(Fr(16,3)*(beta-E)/D2, 2*(sig/S-E)/D2)
    Hz=min(Fr(16,3)*beta/D2, 2*sig/(S*D2))
    return dict(index=1 if dj>0 else -1,beta=beta,sigma=sig,S=S,D2=D2,eps0=eps0,Hstar=Hst,H0=Hz,tr=abs(J[0][0]+J[1][1]+J[2][2]))
out={}
for frame in ['gse','gsm']:
  for pos in ['linear','cubic']:
    tag=f'{frame}_{pos}_affine'
    ins=z[tag+'_inside']; idx=z[tag+'_indices'][ins]
    Bv=z[f'{frame}_B_nT']; Pv=z[f'{frame}_position_{pos}_km']
    rows=[]
    for i in idx:
        r=analyse(Bv[i],Pv[i])
        if r: rows.append((int(z['epoch_tt2000_ns'][i]),r))
    cert=[r for _,r in rows if r['Hstar'] is not None]
    pos_=sum(r['index']>0 for _,r in rows)
    def f(x): return float(x)
    out[tag]=dict(inside=len(rows),positive=pos_,negative=len(rows)-pos_,eps_gt_0p2=len(cert),
      beta_range=[f(min(r['beta'] for _,r in rows)),f(max(r['beta'] for _,r in rows))],
      eps0_range=[f(min(r['eps0'] for _,r in rows)),f(max(r['eps0'] for _,r in rows))],
      Hstar_range=[f(min(r['Hstar'] for r in cert)),f(max(r['Hstar'] for r in cert))] if cert else None,
      H0_range=[f(min(r['H0'] for _,r in rows)),f(max(r['H0'] for _,r in rows))],
      D_range_km=[np.sqrt(f(min(r['D2'] for _,r in rows))),np.sqrt(f(max(r['D2'] for _,r in rows)))],
      binding=dict(beta=sum(1 for r in cert if Fr(16,3)*(r['beta']-E)<=2*(r['sigma']/r['S']-E)),uniq=sum(1 for r in cert if Fr(16,3)*(r['beta']-E)>2*(r['sigma']/r['S']-E))),
      best=max(((t,f(r['Hstar']),f(r['beta']),f(r['sigma']),f(r['S'])) for t,r in rows if r['Hstar'] is not None),key=lambda x:x[1]) if cert else None)
    print(tag,json.dumps(out[tag]),flush=True)
json.dump(out,open(sys.argv[2],'w'),indent=1)

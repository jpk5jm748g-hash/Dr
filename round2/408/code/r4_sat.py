"""Parametric interval contraction for archived isobutane EOS. Branch-local.
Binary64 EOS coefficients interpreted exactly; no global Gibbs certificate."""
import csv
from pathlib import Path
import numpy as np
from mpmath import iv as I
import eos as e
I.dps=35
D=Path(__file__).resolve().parent.parent/'data'
M=lambda a:I.mpf(float(a))
box=lambda a,b:I.mpf([float(a),float(b)])
def endpoints(x):return float(np.nextafter(float(x.a),-np.inf)),float(np.nextafter(float(x.b),np.inf))
def sup(x):return max(abs(v) for v in endpoints(x))
def inf(x):return endpoints(x)[0]
def ivstate(T,x):
    d=I.exp(x)/M(e.DR); t=M(e.TR)/T
    ar=ard=ardd=art=ardt=M(0.)
    for n,j,l,y in zip(e.N,e.D,e.L,e.TEXP):
        j,l,y=int(j),int(l),M(y); dl=d**l if l else M(0.)
        u=M(n)*d**j*t**y*I.exp(-dl); A=j-l*dl; B=-l*l*dl
        ar+=u;ard+=u*A;ardd+=u*(A*A+B);art+=u*y;ardt+=u*A*y
    for n,j,y,be,ep,et,ga in zip(e.GN,e.GD,e.GT,e.BE,e.EP,e.ET,e.GA):
        j,y=int(j),int(y);be,ep,et,ga=map(M,(be,ep,et,ga))
        u=M(n)*d**j*t**y*I.exp(-et*(d-ep)**2-be*(t-ga)**2)
        A=j-2*et*d*(d-ep); B=-2*et*d*(2*d-ep); H=y-2*be*t*(t-ga)
        ar+=u;ard+=u*A;ardd+=u*(A*A+B);art+=u*H;ardt+=u*A*H
    rho=I.exp(x); Z=1+ard; K=Z+ardd
    return rho*M(e.R)*T*Z,x+ar+Z,rho*M(e.R)*T*K,K,rho*M(e.R)*(Z-ardt),-(art+ardt)/T,ard+art,rho

def residual(T,x):
    a,b=[ivstate(T,xx) for xx in x]
    return [(a[0]-b[0])/10**6,a[1]-b[1]], [[a[2]/10**6,-b[2]/10**6],[a[3],-b[3]]],[(a[4]-b[4])/10**6,a[5]-b[5]],a,b

def try_cell(l,u):
    t=(l+u)/2; a,b=e.sat(t); x=np.log([a[3],b[3]]); X0=list(map(M,x)); T=box(l,u)
    F0,J0,FT0,_,_=residual(M(t),X0)
    C=np.linalg.inv(np.array([[sum(endpoints(y))/2 for y in r] for r in J0])); C=[[M(y) for y in r] for r in C]
    _,_,FT,_,_=residual(T,X0); dt=T-M(t)
    cf=[sum(C[i][j]*F0[j] for j in range(2))+dt*sum(C[i][j]*FT[j] for j in range(2)) for i in range(2)]
    rad=np.array([max(2e-9,2.0*sup(v)) for v in cf]); X=[M(x[i])+box(-rad[i],rad[i]) for i in range(2)]
    _,J,_,a,b=residual(T,X)
    E=[[int(i==j)-sum(C[i][k]*J[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    ratio=max(sup((-cf[i]+sum(E[i][j]*box(-rad[j],rad[j]) for j in range(2)))/M(rad[i])) for i in range(2))
    contraction=max(sup(sum(M(sup(E[i][j]))*M(rad[j]) for j in range(2))/M(rad[i])) for i in range(2))
    latent=inf(M(e.R)*T/M(e.M)*(b[6]-a[6])); mechanical=min(inf(a[3]),inf(b[3])); sep=inf(a[7]-b[7]); pressure=inf(a[0]);
    if max(ratio,contraction)>=.98 or min(latent,mechanical,sep,pressure)<=0:return None
    inner=lambda v: (float(np.nextafter(float(v.a),np.inf)),float(np.nextafter(float(v.b),-np.inf)))
    return dict(T_left=l,T_right=u,xL=x[0],xV=x[1],rL=rad[0],rV=rad[1],inclusion_ratio=ratio,contraction=contraction,latent_lower_Jkg=latent,mechanical_lower=mechanical,density_gap_lower=sep,pressure_lower_Pa=pressure,Llo=endpoints(X[0])[0],Lhi=endpoints(X[0])[1],Vlo=endpoints(X[1])[0],Vhi=endpoints(X[1])[1],LiLo=inner(X[0])[0],LiHi=inner(X[0])[1],ViLo=inner(X[1])[0],ViHi=inner(X[1])[1])

def boundary(t,a,b):
    c=try_cell(t,t); assert c is not None
    for s in (a,b):
        assert s['LiLo']<c['Llo']<c['Lhi']<s['LiHi'] and s['ViLo']<c['Vlo']<c['Vhi']<s['ViHi'],(t,s,c)

def main():
    l,u=300.125,346.25; stack=[(l,u)]; rows=[]; tried=0
    while stack:
        a,b=stack.pop(); tried+=1;c=try_cell(a,b)
        if c is None:
            assert b-a>1e-5; m=(a+b)/2;stack.extend([(m,b),(a,m)])
        else:rows.append(c)
        if tried%200==0:print('progress',tried,len(rows),flush=True)
    rows.sort(key=lambda r:r['T_left']); assert rows[0]['T_left']==l and rows[-1]['T_right']==u
    for a,b in zip(rows,rows[1:]):
        assert a['T_right']==b['T_left'];boundary(a['T_right'],a,b)
    with open(D/'r4_saturation_cover.csv','w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print('PASS continuous branch',len(rows),'cells',tried,'attempts; all adjacency certificates')
    for k in ('inclusion_ratio','contraction','latent_lower_Jkg','mechanical_lower','density_gap_lower','pressure_lower_Pa'):
        print(k,min(r[k] for r in rows),max(r[k] for r in rows))
if __name__=='__main__':main()

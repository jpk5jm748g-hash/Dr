"""Spinning field within a field: checks of the closed bounds against the exact two-state evolution,
and of the local field of a silent nest of three spheres against direct Biot-Savart integration."""
import json,math
import numpy as np
S=[np.array(m,complex) for m in([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
def run(B,eps,dl,w=1.0,n=None):
    # theta=pi(3s^2-2s^3), largest rate w -> T=1.5 pi/w ; returns the probability of failure
    T=1.5*math.pi/w;n=n or int(max(4000,60*T*max(B,1)));h=T/n;t=(np.arange(n)+.5)*h;s=t/T
    c=math.sqrt(3)/6*h
    def F(t):
        s=t/T;th=math.pi*(3*s**2-2*s**3);d=math.pi*6*s*(1-s)/T
        return np.array([(1+eps)*B*np.sin(th),(1+eps)*d,B*np.cos(th)+dl])
    a,b=F(t-c),F(t+c)                      # fourth-order Magnus step for H=(1/2)F.sigma
    v=h*(a+b)/2-math.sqrt(3)/12*h*h*np.cross(b.T,a.T).T*(-1)
    q=np.linalg.norm(v,axis=0);q=np.where(q==0,1e-300,q);C=np.cos(q/2);X=np.sin(q/2)/q
    y0,y1=1+0j,0j
    for k in range(n):
        x,y,z=v[:,k]*X[k];u=C[k]
        y0,y1=(u-1j*z)*y0+(-1j*x-y)*y1,(-1j*x+y)*y0+(u+1j*z)*y1
    return abs(y0)**2
def b_eps(B,e,w=1.0):
    F=abs(e)*(2+e)/(1+e)**2;G=abs(e)*(2+e)/(1+e);return (w/B*F*(2+math.pi*G/4))**2
def b_dl(B,d,w=1.0):
    b=B-abs(d);return (w*abs(d)/b**2*(1+math.pi/2+7*math.pi*abs(d)/(4*b)))**2
out={'exact':[],'eps':[],'delta':[]}
for B in(0,1,3,10,30):out['exact'].append([B,run(B,0,0)])
for B in(0,5,10,20,40,80):
    for e in(-.2,-.1,-.05,.05,.1,.2):
        p=run(B,e,0);q=b_eps(B,e) if B else math.sin(math.pi*e/2)**2
        out['eps'].append([B,e,p,q]);assert (p<=q*(1+1e-9)+1e-13) if B else abs(p-q)<1e-9
for B in(5,10,20,40,80):
    for d in(-1,-.3,.3,1):
        p=run(B,0,d);q=b_dl(B,d);out['delta'].append([B,d,p,q]);assert p<=q*(1+1e-9)+1e-13
for r in out['exact']:assert r[1]<1e-10
# step check
out['step']=[run(10,.1,0,n=4000),run(10,.1,0,n=8000)]
# silent nest: surface currents K_j = (3/2) U_j x rhat sin.. /mu0 : field by quadrature on the spheres
a=np.array([.10,.13,.19]);bb=a**3
U1=np.array([.3,-.5,.8]);U=np.array([U1,-U1*(bb[2]-bb[0])/(bb[2]-bb[1]),U1*(bb[1]-bb[0])/(bb[2]-bb[1])])
gx,gw=np.polynomial.legendre.leggauss(160);ph=np.arange(320)*2*np.pi/320
ct,pp=np.meshgrid(gx,ph,indexing='ij');st=np.sqrt(1-ct**2);N=np.stack([st*np.cos(pp),st*np.sin(pp),ct],-1).reshape(-1,3);W=(np.repeat(gw,320)*2*np.pi/320)
def field(x):
    B=np.zeros(3)
    for u,r in zip(U,a):
        K=1.5*np.cross(u,N)            # mu0*K, uniform field u inside
        d=x-r*N;B+=(np.cross(K,d)/np.linalg.norm(d,axis=1)[:,None]**3*(W*r*r)[:,None]).sum(0)/(4*np.pi)
    return B
def law(x):
    r=np.linalg.norm(x);e=x/r;P=np.outer(e,e);s=(a[0]/r)**3
    return -((1-s)*P+(1+s/2)*(np.eye(3)-P))@U1
dirs=[np.array(v)/np.linalg.norm(v) for v in([1,0,0],[1,2,-1],[0,-1,3])]
out['nest']=[]
for r in(.05,.115,.26):
    for e in dirs:
        x=r*e;B=field(x);T_=law(x) if a[0]<r<a[1] else np.zeros(3)
        out['nest'].append([r,float(np.linalg.norm(B)),float(np.linalg.norm(B-T_))])
        assert np.linalg.norm(B-T_)<1e-6
print('RESULT',json.dumps(out))

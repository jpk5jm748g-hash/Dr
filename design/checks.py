"""Design checks for the new drawing sheets of chapters 3, 7, 8 and 10 (closed formulas and small searches)."""
import numpy as np
from math import *
from scipy.optimize import minimize
g=9.81
print('== FARM: clearance of the two close units (chapter 7)')
U=[(1,0),(12/13,5/13),(20/29,21/29),(5/13,12/13)];c,s=21/29,20/29
def unit(phi,x0,y0):
    A=[]
    for q in range(4):
        for k,(x,y) in enumerate(U):
            low=k%2==0;r,z=(1.8,-2.4) if low else (3.,0.);tw=-1 if low else 1
            t=np.arctan2(y,x)+q*pi/2+phi;a=t+tw*np.arctan2(s,c)
            A.append((np.array([x0+r*cos(t),y0+r*sin(t),-8+z]),np.array([x0+16*cos(a),y0+16*sin(a),-25.])))
    return A
def seg(p,q,u,v):
    d1,d2,r=q-p,v-u,p-u;a,e,f=d1@d1,d2@d2,d2@r;b,cc=d1@d2,d1@r;den=a*e-b*b
    s_=np.clip((b*f-cc*e)/den,0,1) if den>1e-12 else 0.
    t=(b*s_+f)/e
    if t<0: t=0.;s_=np.clip(-cc/a,0,1)
    elif t>1: t=1.;s_=np.clip((b-cc)/a,0,1)
    return np.linalg.norm(p+s_*d1-u-t*d2)
def clear(f1,f2,d):
    A,B=unit(f1,0,0),unit(f2,d,0);return min(seg(*x,*y) for x in A for y in B),min(np.linalg.norm(x[1]-y[1]) for x in A for y in B)
A=unit(0,0,0);print('own least axis distance',min(seg(*A[i],*A[j]) for i in range(16) for j in range(i)),'lengths',sorted({round(float(np.linalg.norm(p-q)),3) for p,q in A}))
for d in(26.187,47.151):
    best=(-1,)
    for i in range(90):
        for j in range(90):
            m,an=clear(radians(i),radians(j),d)
            if min(m,an-1.)>best[0]: best=(min(m,an-1.),m,an,i,j)
    print('spacing',d,'as drawn (0,0)',clear(0,0,d),'best rotation deg',best[3:],'axis distance %.3f anchor distance %.3f'%best[1:3])
    r=[clear(radians(i),radians(j),d) for i in range(0,90,3) for j in range(0,90,3)];print('  share of rotations with axis distance above 0.762:',np.mean([x[0]>.762 for x in r]),'above 1.262:',np.mean([x[0]>1.262 for x in r]))
print('== TANKS (chapter 8)')
for V,name in((1900.,'three times 1,900'),(2600.,'three times 2,600')):
    H=5.
    D=ceil(sqrt(4*V/pi/H)*10)/10;w2=3.68*g/D*tanh(3.68*H/D);T=2*pi/sqrt(w2);R=D/2
    for Sa in(.1,.2): ds=.837*R*Sa;print(name,'D',D,'volume at 5 m',pi/4*D*D*H,'slosh period %.2f s'%T,'spectral acceleration',Sa,'g wave height %.2f m'%ds)
    print('  hoop force at the base kN/m',1000*g*H*D/2/1e3,'steel at 160 MPa mm',1000*g*H*D/2/160e6*1e3,'mass of water t',V)
q=86.4/3600
for d in(.15,.2,.25,.3): v=q/(pi/4*d*d);print('  plant main',d,'m/s %.2f'%v)
qd=1262.76/86400
for pk in(1.8,2.5,3.): print('  town main peak factor',pk,'L/s %.1f'%(qd*pk*1e3),[ '%.2f: %.2f m/s'%(d,qd*pk/(pi/4*d*d)) for d in(.2,.25,.3)])
print('== FRICTION MACHINE (chapter 3)')
for sn,al,D,p in((5e6,.01,50e-6,1.3),(5e6,.015,20e-6,2.),(10e6,.015,20e-6,2.)): print('normal stress',sn,'alpha',al*sn,'D',D,'p',p,'critical stiffness Pa/m %.3e'%(al*sn*(p-1)/D),'times 0.02 m2 = %.3e N/m'%(al*sn*(p-1)/D*.02))
print('column stiffness N/m',2*2.0e11*.1*.1/1.4)

"""Interval evaluation of the integral of |g|^2 in the proof of Theorem 103.3 (three mode orders)."""
import sys,os,math,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); from ball import *; from numpy.polynomial import legendre as Lg; from math import factorial
k=2*np.pi/780e-9; b=5.45721575e-5;a=.5e-3;kap=np.sqrt(b)/a;w0=np.sqrt(2/(k*kap));zR=k*w0**2/2;L=.01;om=k*299792458;sig=.5e-6/1.665; W=w0**2/a**2; n=26; EXT,LR=3e-3,10e-3
def cut(m):     # coefficients of q(s), s=2r^2-1; eta0 = 1-q exp(r^2/W); floating point, they define the cut
    N=m+1;x,w=Lg.leggauss(200);r=(x+1)/2;w=w/2;s=2*r*r-1;pot=4*r*r/W**2-4*N/W; P=[];Bb=[];b1=[];b2=[]
    for j in range(n):
        c=np.zeros(j+1);c[j]=1;p=Lg.legval(s,c);d1=Lg.legval(s,Lg.legder(c)) if j else 0*s;d2=Lg.legval(s,Lg.legder(c,2)) if j>1 else 0*s
        P.append(p);Bb.append(r**m*(4*d1+16*r*r*d2+(2*m+1)*4*d1)-pot*r**m*p);b1.append(1.);b2.append(m+4*(Lg.legval(1.,Lg.legder(c)) if j else 0.))
    hh=r**m*np.exp(-r*r/W);PA=np.array(P); A=np.array(Bb).T*np.sqrt(w*r)[:,None];Cn=np.array([b1,b2,list((PA*r**m)@(w*r*hh))]);h1=np.exp(-1/W);rhs=np.array([h1,h1*(m-2/W),0.])
    c0=np.linalg.lstsq(Cn,rhs,rcond=None)[0];Z=np.linalg.svd(Cn)[2][3:].T;y=np.linalg.lstsq(A@Z,-A@c0,rcond=None)[0];return c0+Z@y
def prof(c,r):
    s=2*r*r-1; P=legendre(n-1,s); one=B(np.ones(r.shape)); D1=[0*one,one]; D2=[0*one,0*one]
    for j in range(1,n-1): D1.append(D1[j-1]+(2*j+1)*P[j]); D2.append(D2[j-1]+(2*j+1)*D1[j])
    q=0*one;q1=0*one;q2=0*one
    for j in range(n): v=float(c[j]); q=q+v*P[j]; q1=q1+v*(4*r*D1[j]); q2=q2+v*(4*D1[j]+16*r*r*D2[j])
    return q,q1,q2
def run(m,NR=48,NZ=24,panels=(0.,.25,.5,.75,1.)):
    c=cut(m); ang=math.pi*(2 if m==0 else 1); N2=ang*.5*factorial(m)*(W/2)**(m+1); x,w=gauss(NR); xz,wz=gauss(NZ); Wi=1/inp(W); mis=abs(math.fsum(c)-math.exp(-1/W))/math.exp(-1/W)
    def slab(z,ramp=None):      # z: single ball (m); returns integral over r, upper bound
        qz=1+1j*z/inp(zR); iq=1/qz; tot=0.
        for u,v in zip(panels[:-1],panels[1:]):
            r=inp((v-u)/2)*(x+1)+inp(u); wr=w*inp((v-u)/2)*r; q,q1,q2=prof(c,r); e=expi(-1j*(r*r)*Wi); eta1=-(q1+q*2*r*Wi)*e; e2=-(q2+2*q1*2*r*Wi+q*(2*Wi+4*r*r*Wi*Wi))*e
            g=expi(1j*(r*r)*Wi*iq); 
            for _ in range(m+1): g=g*iq
            rm=B(np.ones(NR)); 
            for _ in range(m): rm=rm*r
            h=rm*g; hp=h*(m/r-2*r*Wi*iq); C=(2*eta1*hp+h*(e2+eta1/r))/(inp(a)*inp(a))
            if ramp is not None: S,dS,ddS=ramp; C=(1-S)*C+(q*e)*((2j*k)*dS+ddS)*h
            tot+=usum(wr.up()*C.up()**2)
        return tot*ang/N2*(1+1e-13)
    z0=lambda v:B(np.array([v])); A=slab(z0(0.))*L
    t=xz*.5+.5; Bs=sum(float(wz.up()[i])*slab(t[i:i+1]*inp(EXT)) for i in range(NZ))*EXT; Cc=0.
    for i in range(NZ):
        ti=t[i:i+1]; S=ti*ti*(3-2*ti); dS=6*ti*(1-ti)/inp(LR); ddS=(6-12*ti)/(inp(LR)*inp(LR)); z=inp(EXT)+ti*inp(LR); Q=float((1+z*z/(inp(zR)*inp(zR))).m[0]); X=2/(W*Q); G=float(el.exp(-X))*sum(X**j/factorial(j) for j in range(m+1))*(1+1e-12)
        Cc+=float(wz.up()[i])*(slab(z,(S,dS,ddS))+4*k*k*float(dS.up()[0])**2*G)
    Cc*=LR
    # remainders: in r the integrand is entire; on the ellipse rho=6 of a panel (half length 1/8) |r| <= 1.4, |Im r| <= .37
    E=(6+1/6)/2; R=max(u+(v-u)/2*(1+E) for u,v in zip(panels[:-1],panels[1:])); Im=.125*(6-1/6)/2; sE=max(1.,2*R*R+1); lgP=lambda j:j*math.log(2*sE); lc=max(math.log(abs(c[j])+1e-300)+lgP(j)+4*math.log(max(j,1)) for j in range(n))+math.log(n); lM=2*(lc+R*R/W+Im*Im/W+math.log(4*(2/W+2*n)**2*R**(m+2)*4/a**2))+math.log(4*ang/N2); lr=lM+(2-2*NR)*math.log(6)+2
    # in z: functions of 1+iz/zR, the nearest singularity is 68 mm away; ellipse rho=8 of a 10-mm interval
    lz=(2-2*NZ)*math.log(8)+2*(math.log(8)*4)+2*(1/W)*.35+2
    tot=(A+Bs+Cc)/k**4; print('WALL mode order',m,'int |g|^2 <= %.4e m'%tot,'relative remainders: r %.1e, z %.1e'%(math.exp(lr)/((A+Bs+Cc)/.026)/1.,math.exp(lz)),'edge mismatch %.0e'%mis,'tau^2 = %.3e'%(2.3316*k*om*sig*tot*1.05),flush=True); return tot
if __name__=='__main__':
    o=[run(m) for m in (0,1,2)]; T=[2.3316*k*om*sig*x*1.05 for x in o]; print('WALL sum',T[0]+2*T[1]+T[2])

"""Numbers of the appendix on cesium vapour, plasma and magnetic fluid, and a check of the averaged trap."""
import numpy as np
h,c,muB,u,g,mu0=6.62607015e-34,299792458.,9.2740100783e-24,1.66053906660e-27,9.80665,4e-7*np.pi
m=132.905451961*u;print('RESULT G44',m*g/muB,'G33',m*g/(.75*muB),'mu0M',mu0*1e20*muB,'Larmor Hz/nT',muB/4/h*1e-9)
d=h*9192631770/c**2;print('RESULT dm',d,d/m);M=.04/mu0;print('RESULT ferro',1200*g/M,(8960-1200)*g/M)
b,B0=.2,1e-3;q=m*g/(2*b*muB);z0=-B0/(2*b)*q/np.sqrt(1-q*q);t=np.arange(720)*2*np.pi/720
W=lambda x,y,z:muB*np.mean(np.sqrt((b*x+B0*np.cos(t))**2+(b*y+B0*np.sin(t))**2+4*b*b*z*z))+m*g*z
e=1e-5;p=np.array([0,0,z0]);I=np.eye(3)*e;f=lambda v:W(*v)
print('RESULT z0',z0,'grad',[(f(p+i)-f(p-i))/2/e/(m*g) for i in I],'hess',[(f(p+i)+f(p-i)-2*f(p))/e**2/m for i in I])
D=np.hypot(B0,2*b*z0);print('RESULT pred',muB*b*b/D*(1-B0**2/2/D**2)/m,muB*4*b*b*B0**2/D**3/m)

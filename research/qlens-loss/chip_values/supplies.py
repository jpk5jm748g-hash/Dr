"""numbers of Section 104.11: laser line width, supplies of the plasma lenses, calibration beam for M9"""
import numpy as np
from math import *
from scipy.integrate import solve_ivp
e=1.602176634e-19;me=9.1093837e-31;c=299792458
tau=.66/c
for d in (1e3,1e5): print('LASER line width %g Hz: phase after 0.5 us %.2f mrad'%(d,1e3*tau*sqrt(2*pi*d/.5e-6)))
print('LASER drift for 0.5 mrad %.0f kHz'%(.5e-3/(2*pi*tau)/1e3))
A=2*pi*.03**2+2*pi*.03*.01
print('M9 flux 239 W %.1f, 877 W %.1f, 60 W %.1f kW/m2; pulse at 877 W %.2f ms'%(239/A/1e3,877/A/1e3,60/A/1e3,60/877*1e3/30))
q=60/A; print('M9 window: inner-outer %.0f K, outer-room %.0f K, one pulse %.1f K'%(q*.00513/1.38,q/100,2*877/A*sqrt(2.3e-3/(pi*1.38*2200*740))))
rho=570/(2077*480); print('M9 times: gas temperature %.2f ms, diffusion %.0f us'%(1e3*(.01/pi)**2/(.21/(rho*5193)),1e6*(.01/pi)**2/(1.04e-3*2.69e25/(570/(1.380649e-23*480))*3)))
r=solve_ivp(lambda x,y:[y[1]/x,-4.67015*x*max(y[0],0)**(3/7)],(1e-6,1),[1,0],rtol=1e-10,atol=1e-12,dense_output=True); x=np.linspace(1e-6,1,20001); J=np.trapezoid(np.maximum(r.sol(x)[0],0)**(3/7)*x,x); a=.0005; ne=4.35e23
for T in (3,5):
    L=23-log(sqrt(ne*1e-6)*T**-1.5); sg=T**1.5/(5.2e-5*L); K=3.16*ne*T*e*(3.44e11*T**1.5/(ne*L))*e/me; E=sqrt(2*K*T*4.67015/(7*sg))/a; I=2*pi*a*a*sg*E*J; W=I*E*.01*.5e-6
    print('M2 axis %g eV: %.0f A, %.0f V, %.0f mJ, sapphire surface %.0f K'%(T,I,E*.01,W*1e3,2*W/.5e-6/(2*pi*a*.01)*sqrt(.5e-6/(pi*30*3980*760))))
Q=2*pi*.0005**2*sqrt(1.4/(4124*300))*900*(2/2.4)**3*4124*300; print('M2 hydrogen %.2f Pa m3/s, continuous below 0.7 Pa %.0f L/s, pulsed %.0f sccm, box %.2f Pa at 200 L/s'%(Q,Q/.7*1e3,Q*.09/1.689e-3,Q*.09/.2))
l=9.99308
for w in (15,10.26):
    for z in (200,400): v=w*sqrt(1+(z*l/(pi*w*w))**2); print('BEAM waist %.1f mm, lens at %d mm: radius %.0f mm, outside %.1e'%(w,z,v,exp(-2*(100/v)**2)))

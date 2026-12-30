import numpy as np,math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import jv
x=(.3*2*math.pi*30e9/299792458)*.025
Kd=704.533428855038
M=np.arange(12,21)
wt=[]; U=[]; unif=[]
from numpy.polynomial.legendre import leggauss
p,w=leggauss(300);t=(p+1)/2;w=w/2
for m in M:
    v=jv(m,x*t)**2+jv(m+1,x*t)**2+2*sum(jv(n,x*t)**2 for n in range(m+2,m+25))
    wt.append(math.sqrt(np.dot(4*w*t**3,v))*Kd)
    B=lambda n:2/(n+2)*(x/2)**(2*n)/math.factorial(n)**2
    q=(x/(2*(m+3)))**2
    U.append(Kd*math.sqrt(B(m)+B(m+1)+2*B(m+2)/(1-q)))
    b=lambda n:(x/2)**n/math.factorial(n)*math.exp(x*x/(4*(n+1)))
    delta=4*(b(m)/(1-x/(2*(m+1)))+b(m+2)/(1-x/(2*(m+3))))
    unif.append(Kd*delta)
fig,ax=plt.subplots(figsize=(8.2,4.5))
ax.semilogy(M,unif,'o--',label='R39 uniform-amplitude sufficient bound')
ax.semilogy(M,U,'s-',label='R40 rigorous weighted-passivity upper bound')
ax.semilogy(M,wt,'x:',label='Direct numerical weighted-tail diagnostic (not interval proof)')
ax.axhline(.01,label='Detector error target: 0.010 V/m',linestyle='--')
ax.axhline(.01-Kd*1e-5,label='Remaining budget after residual 1e-5 V/m',linestyle=':')
ax.axvline(13,alpha=.55)
ax.set(xlabel='Maximum retained azimuthal index M (2M+1 modes)',ylabel='Near-field omitted-harmonic error bound (V/m)',title='30 GHz finite cylindrical plasma / detector clearance 1 cm')
ax.set_xticks(M);ax.grid(True,alpha=.25);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig('/mnt/data/qlens_r40_work/R40_WEIGHTED_CUTOFF.png',dpi=165)

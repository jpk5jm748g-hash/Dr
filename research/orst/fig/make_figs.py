"""ORST figures computed only from formulas stated and proved in the manuscript."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from fractions import Fraction as F
plt.rcParams.update({'font.size':9,'font.family':'serif','figure.figsize':(5.6,3.3),'axes.grid':True,'grid.alpha':.25})
O='out/';import os;os.makedirs(O,exist_ok=True)
def save(n):plt.tight_layout();plt.savefig(O+n+'.pdf');plt.close()
# F1 Chapter 12.1 Thm 3.7: V=Lam+mu^2 psi^2 e^{-c phi}, 8piG=1
c=np.sqrt(8/3);Lam=1.0;mu=1.0
def rhs(t,y):
    p,dp,s,ds=y;V=Lam+mu**2*s*s*np.exp(-c*p);H=np.sqrt((0.5*dp*dp+0.5*ds*ds+V)/3)
    return [dp,-3*H*dp+c*mu**2*s*s*np.exp(-c*p),ds,-3*H*ds-2*mu**2*np.exp(-c*p)*s]
fig,ax=plt.subplots(1,2,figsize=(6.4,2.8))
for y0 in [[0,0,3,0],[-1,2,2,-1],[1,-3,4,2],[0,4,0.5,0]]:
    sol=solve_ivp(rhs,[0,12],y0,rtol=1e-10,atol=1e-12,dense_output=True);t=np.linspace(0,12,1500);p,dp,s,ds=sol.sol(t)
    V=Lam+mu**2*s*s*np.exp(-c*p);K=.5*dp*dp+.5*ds*ds;H=np.sqrt((K+V)/3)
    ax[0].plot(t,H/np.sqrt(Lam/3),lw=1);ax[1].semilogy(t,3*K/(K+V)+1e-16,lw=1)
ax[0].axhline(1,color='k',lw=.6,ls='--');ax[0].set_xlabel(r'$t\,\sqrt{\Lambda}$');ax[0].set_ylabel(r'$H/\sqrt{\Lambda/3}$')
ax[1].set_xlabel(r'$t\,\sqrt{\Lambda}$');ax[1].set_ylabel(r'$\epsilon=3K/\rho$');save('f01_attractor')
# F2 Chapter 12.1 Thm 3.2 acceleration bound sqrt2/(s0-sqrt2)
s0=np.linspace(1.45,3,400);plt.semilogy(s0,np.sqrt(2)/(s0-np.sqrt(2)),'k',lw=1)
plt.axvline(np.sqrt(8/3),ls='--',lw=.8);plt.text(np.sqrt(8/3)+.03,20,r'$s=\sqrt{8/3}$: bound $<6.47$')
plt.xlabel(r'slope lower bound $s_0$');plt.ylabel('max. accelerating e-folds');save('f02_efold_bound')
# F3 Chapter 1.1 CW potential on valley (units mu^4/16pi^2, log(2mu^2/M^2)=0)
ph=np.linspace(-1,4,500);plt.plot(ph,np.exp(-2*c*ph)*(-c*ph-1.5),'k',lw=1);plt.axhline(0,lw=.6,color='k')
plt.xlabel(r'$\phi$');plt.ylabel(r'$16\pi^2V_1/\mu^4$');plt.ylim(-2,1);save('f03_cw')
# F4 Derrick scaling
lam=np.linspace(.3,3,400)
for d,l in [(3,'-'),(4,'--')]:plt.plot(lam,lam**(2-d)*1+lam**(-d)*1,'k',ls=l,lw=1,label=f'd={d}, T=U=1')
plt.xlabel(r'$\lambda$');plt.ylabel(r'$S[\Phi(\lambda\cdot)]$');plt.legend();save('f04_derrick')
# F5 S36 Painleve-Gullstrand flow
x=np.linspace(.2,6,500);u=np.sqrt(1/x)
plt.plot(x,u,'k',lw=1,label=r'flow speed $|u|/c=\sqrt{r_s/r}$')
plt.plot(x,1-u,'b',lw=1,label=r'outgoing light $dr/dt\,/c=1-\sqrt{r_s/r}$')
plt.plot(x,-1-u,'r',lw=1,label=r'ingoing light $dr/dt\,/c=-1-\sqrt{r_s/r}$')
plt.axvline(1,ls='--',color='k',lw=.7);plt.xlabel(r'$r/r_s$');plt.ylabel('speed / c');plt.legend(fontsize=7);save('f05_pg_flow')
# F6 S36 FLRW flow u=Hx
xx=np.linspace(0,2,100);plt.plot(xx,xx,'k',lw=1);plt.axhline(1,ls='--',lw=.7);plt.axvline(1,ls='--',lw=.7)
plt.xlabel(r'$x\,H/c$');plt.ylabel(r'$u/c=Hx/c$');save('f06_flrw_flow')
# F7 S24 Chapter 19.12 ratio root
cc=2.86;LR2=np.log(2.8585)+123*np.log(10);X=np.linspace(200,350,600)
f=(X+1)*np.log(cc*X/(X+1))-np.log(X)-LR2
plt.plot(2*X,f,'k',lw=1);plt.axhline(0,lw=.6,color='k');plt.axvspan(551.5,551.7,color='orange',alpha=.4)
plt.xlabel(r'$\alpha_0/\beta=2X$');plt.ylabel(r'$f(X)$');save('f07_ratio_root')
# F8 Chapter 10.14 Cor 2.2 profile
e=1/25;u0=e*e/24;u2=e*e/88;U=u0+u2;B=32*u2**2+(np.exp(4*U)-1-4*U)+(np.exp(8*U)-1-8*U);c0=3*2**(5/3);D=B/c0
xs=np.linspace(0,np.pi,400);v=u0+u2*np.cos(2*xs)
plt.plot(xs,v*1e5,'k',lw=1,label='v');plt.fill_between(xs,(v-D)*1e5,(v+D)*1e5,alpha=.3,label=r'$|w-v|\leq D$')
plt.xlabel(r'$x_1$');plt.ylabel(r'$10^5\,w$');plt.legend();save('f08_exact_example')
# F9 Chapter 20.3 Cor 2.2
t=np.linspace(0,4,400)
for a in [0,1,3,10]:plt.semilogy(t,.5*np.exp(-2*t)*(a*a+1+a*a*(1-np.exp(-t))**2),lw=1,label=f'A/nu={a}, C=1')
plt.xlabel(r'$\nu t$');plt.ylabel(r'bound on $H_N(t)$ ($\nu=1$)');plt.legend(fontsize=7);save('f09_ns_shear')
# F10 Chapter 16.4 Cor 2.3
dl=np.linspace(0,1,200);plt.plot(dl,-.25+dl/8,label='score');plt.plot(dl,-.25+dl/4,label='Hessian');plt.plot(dl,-1/6+dl/6,label='gradient');plt.axhline(-.5,color='k',ls='--',label='Haar start')
plt.xlabel(r'$\delta$ ($N=d^{2-\delta}$)');plt.ylabel(r'exponent of $d$');plt.legend(fontsize=7);save('f10_seed_scales')
# F11 Chapter 16.4 Cor 1f
D_,G_=np.meshgrid(np.linspace(0,2/3,300),np.linspace(0,1,300));Z=-1+1.5*D_+G_;Z[Z>=0]=np.nan
cs=plt.contourf(D_,G_,Z,levels=12,cmap='viridis');plt.colorbar(cs,label='error exponent');plt.xlabel(r'$\delta$');plt.ylabel(r'$\gamma$');save('f11_tangent_region')
# F12 Chapter 20.14 LVI.1
dd=np.linspace(0,1e-7,300);C=(4499903/2500+17999613/10000)/2
for sgn in [1,-1]:plt.plot(dd*1e7,1+sgn*C*np.sqrt(dd),'k',lw=1)
plt.axhline(1,lw=.6);plt.xlabel(r'$10^7\,\delta$');plt.ylabel(r'slow multiplier $\lambda_\pm$');save('f12_saddle_node')
# F13 Chapter 16.2 V144.2
t=np.arange(1,21);plt.step(t,t-1,where='post',color='k');plt.xlabel(r'$\lceil 1/\varepsilon\rceil$');plt.ylabel(r'max $a_\varepsilon$, VC dim 1');save('f13_vc1')
print('ok')
# ---- batch 2: Supplement S101, flow equation of light (c=1, r_s=1) ----
def flow_rhs(t,y):
    x,yy,kx,ky=y;r=np.hypot(x,yy);kn=np.hypot(kx,ky)
    g=-r**-1.5;gp=1.5*r**-2.5;xk=x*kx+yy*ky
    return [kx/kn+g*x,ky/kn+g*yy,-(g*kx+gp*x*xk/r),-(g*ky+gp*yy*xk/r)]
def hit(t,y):return np.hypot(y[0],y[1])-1.0005
hit.terminal=True
fig,ax=plt.subplots(figsize=(5.2,4.2))
for b in [1.5,2.2,2.6,3.0,4,6,9]:
    s=solve_ivp(flow_rhs,[0,60],[-25,b,1,0],rtol=1e-10,atol=1e-12,events=hit,max_step=0.05)
    ax.plot(s.y[0],s.y[1],lw=.9)
th=np.linspace(0,2*np.pi,200);ax.fill(np.cos(th),np.sin(th),'k');ax.plot(1.5*np.cos(th),1.5*np.sin(th),'k--',lw=.6)
X,Y=np.meshgrid(np.linspace(-12,12,13),np.linspace(-10,10,11));R=np.hypot(X,Y);R[R<1.2]=np.nan
ax.quiver(X,Y,-X/R*R**-0.5,-Y/R*R**-0.5,color='gray',alpha=.5,scale=12)
ax.set_xlim(-14,14);ax.set_ylim(-11,11);ax.set_aspect('equal');ax.set_xlabel(r'$x/r_s$');ax.set_ylabel(r'$y/r_s$');save('f14_flow_rays')
from scipy.integrate import quad
from scipy.optimize import brentq
def exact_defl(b):
    r0=brentq(lambda r:r/np.sqrt(1-1/r)-b,1.5000001,b+2)
    f=lambda w:1/np.sqrt(r0*r0/b/b-w*w*(1-w/r0))
    return 2*quad(f,0,1,limit=200)[0]-np.pi
bs=np.array([4,6,8,10,15,20,30,50,80,120]);dev=[];ex=[];beff=[]
for b in bs:
    X0=2000*b;s=solve_ivp(flow_rhs,[0,2*X0],[-X0,b,1,0],method='DOP853',rtol=1e-12,atol=1e-14)
    r_=np.hypot(X0,b);om=1+(-r_**-0.5)*(-X0/r_);be=b/om
    dev.append(-np.arctan2(s.y[3,-1],s.y[2,-1]));ex.append(exact_defl(be));beff.append(be)
dev=np.array(dev);ex=np.array(ex);bs=np.array(beff);bb=np.linspace(3.5,130,300)
plt.loglog(bs,dev,'ko',ms=4,label='flow equation (Theorem 37.1), numerical')
plt.loglog(bs,ex,'r+',ms=7,label='Schwarzschild null geodesic, exact integral')
plt.loglog(bb,2/bb+15*np.pi/16/bb**2,'b',lw=1,label=r'$2r_s/b+\frac{15\pi}{16}(r_s/b)^2$')
plt.xlabel(r'$b/r_s$');plt.ylabel('deflection (rad)');plt.legend(fontsize=7);save('f15_flow_deflection')
np.savetxt(O+'f15_deflection.txt',np.c_[bs,dev,ex,2/bs+15*np.pi/16/bs**2],header='b_eff/rs(=L/omega)  flow-equation  exact-Schwarzschild  series')
t=np.linspace(0,3,300);a=np.exp(t)
plt.plot(a,1/a,'k',lw=1,label=r'$|k|\,a_0/|k_0|$ from $dk/dt=-Hk$');plt.xlabel(r'$a/a_0$');plt.ylabel(r'$|k|/|k_0|$');plt.legend();save('f16_redshift')
print('batch2 ok')
# ---- batch 3: Flamm fold angle (Supplement S105) ----
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
r=np.linspace(1,8,800);z=2*np.sqrt(r-1)
for s in [1,-1]:ax[0].plot(r,s*z,'k',lw=1);ax[0].plot(-r,s*z,'k',lw=1)
ax[0].plot([1,1],[-1.2,1.2],'r--',lw=.8);ax[0].set_xlabel(r'$r/r_s$ (radial, embedding plane)');ax[0].set_ylabel(r'$z/r_s$');ax[0].set_title('static slice (Flamm)',fontsize=8)
rr=np.linspace(1.0001,10,500);th=np.degrees(np.arctan(np.sqrt(1/(rr-1))))
ax[1].plot(rr,th,'k',lw=1.2,label=r'fold angle $\theta=\arctan(dz/dr)$')
ax[1].plot(rr,np.degrees(np.arcsin(np.sqrt(1/rr))),'r--',lw=1,label=r'$\arcsin(|u|/c)$, flow speed of space')
ax[1].axhline(90,color='gray',lw=.6);ax[1].set_xlabel(r'$r/r_s$');ax[1].set_ylabel('degrees');ax[1].legend(fontsize=7);save('f17_fold_angle')
print('batch3 ok')
# ---- batch 4: Supplements S103, S107 ----
# f18: flow law with Lambda (Corollaries 40.2, 41.3): H^2/H0^2 = Om a^-3 + OL; cosmic potential sign
Om,OL=0.3,0.7
def da(t,y):return [y[0]*np.sqrt(Om/y[0]**3+OL)]
s=solve_ivp(da,[0,2.5],[1e-4],rtol=1e-10,atol=1e-14,dense_output=True,max_step=1e-3)
tt=np.linspace(1e-3,2.5,600);aa=s.sol(tt)[0];q=-0.5*Om/aa**3+OL
fig,ax=plt.subplots(1,2,figsize=(6.4,2.8))
ax[0].plot(tt,aa,'k',lw=1);ax[0].set_xlabel(r'$H_0t$');ax[0].set_ylabel(r'$a$')
ax[1].plot(aa,q,'k',lw=1);ax[1].axhline(0,lw=.6,color='gray');ax[1].axvline((Om/2/OL)**(1/3),ls='--',lw=.7)
ax[1].set_xlim(0,2.5);ax[1].set_ylim(-3,1);ax[1].set_xlabel(r'$a$');ax[1].set_ylabel(r'$\ddot a/(aH_0^2)$');save('f18_flow_cosmology')
# f20: Kruskal plane, Killing field quarter turn (Theorem 38.3)
fig,ax=plt.subplots(figsize=(4.2,4.2))
for x0 in np.linspace(-2,2,9):
    for t0 in np.linspace(-2,2,9):
        if abs(t0)>=abs(x0) and t0<=0:continue
        vx,vt=t0,x0;n=np.hypot(vx,vt)
        if n>0:ax.arrow(x0,t0,0.18*vx/n,0.18*vt/n,head_width=.05,color='b' if abs(x0)>abs(t0) else 'r')
ax.plot([-2.3,2.3],[-2.3,2.3],'k--',lw=.7);ax.plot([-2.3,2.3],[2.3,-2.3],'k--',lw=.7)
X=np.linspace(-2.3,2.3,400)
for k in [0.5]:ax.plot(X,np.sqrt(X**2+k),'k:',lw=.6)
ax.set_xlabel('X');ax.set_ylabel('T');ax.set_xlim(-2.3,2.3);ax.set_ylim(-2.3,2.3);ax.set_aspect('equal');save('f20_kruskal_turn')
# f21: uniform-density body, flow law r u^2 = 2 G m(r) (Corollary 40.2), units G=M=R=1
r=np.linspace(0,4,500);m=np.where(r<1,r**3,1.0);u=-np.sqrt(2*m/np.maximum(r,1e-9))
acc=-np.where(r<1,r,1/np.maximum(r,1e-9)**2)
fig,ax=plt.subplots(1,2,figsize=(6.4,2.8))
ax[0].plot(r,u,'k',lw=1);ax[0].axvline(1,ls='--',lw=.6);ax[0].set_xlabel(r'$r/R$');ax[0].set_ylabel(r'$u/\sqrt{GM/R}$')
ax[1].plot(r,acc,'k',lw=1,label=r'$-Gm(r)/r^2$');ax[1].axvline(1,ls='--',lw=.6);ax[1].set_xlabel(r'$r/R$');ax[1].set_ylabel(r'acceleration $/(GM/R^2)$');save('f21_flow_star')
print('batch4 ok')

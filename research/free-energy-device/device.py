# Free Energy book, Appendix J: device calculations and figures (closed formulas and quadratures only)
import json,glob,numpy as np,matplotlib; matplotlib.use('pdf')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle,Circle
from scipy.special import j0,j1,ellipk,ellipe,gamma
from scipy.integrate import quad
from scipy.optimize import brentq
for f in glob.glob('/usr/share/texmf/fonts/opentype/public/lm/lmroman9-*.otf'): fm.fontManager.addfont(f)
T,C,G,B_,P,K,S='#00696d','#c4512d','#d99a1c','#2f5d9b','#7a4b8c','#24323a','#8a979c'
plt.rcParams.update({'font.family':'Latin Modern Roman','mathtext.fontset':'cm','font.size':8.6,'axes.labelsize':9,'xtick.labelsize':7.8,'ytick.labelsize':7.8,'legend.fontsize':7.6,'axes.linewidth':.6,'axes.edgecolor':K,'axes.labelcolor':K,'xtick.color':K,'ytick.color':K,'text.color':K,'xtick.direction':'in','ytick.direction':'in','lines.linewidth':1.5,'legend.frameon':False,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.prop_cycle':plt.cycler(color=[T,C,G,B_,P,S])})
mu0=4e-7*np.pi;kB=1.380649e-23;hb=1.054571817e-34;c=299792458.;me=9.1093837e-31;qe=1.602176634e-19;muB=9.2740101e-24;gam=1.760859e11
R={}
def ax_(n=2,h=2.3,w=6.35,**k):
    f,a=plt.subplots(1,n,figsize=(w,h),constrained_layout=True,**k); a=np.atleast_1d(a)
    if n>1:
        for i,x in enumerate(a): x.text(0,1.035,'(%s)'%'abc'[i],weight='bold',transform=x.transAxes,fontsize=9,va='bottom')
    return f,a
def save(f,n): f.savefig(n+'.pdf'); plt.close(f)
trap=np.trapezoid
# ---- 1 soft mode
BA=1.2;M=BA/mu0;wA=gam*BA;b=np.linspace(0,1,600)
R['gamBA']=wA;R['fA_GHz']=wA/2/np.pi/1e9;R['Z']=M/(gam**2*BA)
f,a=ax_()
a[0].plot(b,np.sqrt(1-b*b),label=r'frequency $\omega_Y/\gamma B_A$');a[0].plot(b,1-b*b,label=r'stiffness $s/MB_A$');a[0].set(xlabel='gate field $B/B_A$',xlim=(0,1),ylim=(0,1.02));a[0].legend(loc='lower left')
u=np.linspace(0,1.6,900) # b^2/(a Z w^2); unit inertia, both bare frequencies: wR=1.4,wY=1
A=1.4**2+1;D=np.sqrt((1.4**2-1)**2+4*1.4**2*u);lo=(A-D)/2;hi=(A+D)/2
a[1].plot(u,hi,color=S,label='upper mode');a[1].plot(u,lo,color=T,label='lower mode');a[1].fill_between(u,lo,0,where=lo<0,color=C,alpha=.25,lw=0);a[1].axhline(0,color=K,lw=.6);a[1].axvline(1,color=C,lw=.8,ls='--');a[1].text(1.03,2.3,'hill',color=C);a[1].text(.75,2.3,'valley',color=T);a[1].set(xlabel=r'$b^2/(a\,Z\omega_Y^2)$',ylabel=r'$\omega^2/\omega_Y^2$',xlim=(0,1.6));a[1].legend(loc='center left',bbox_to_anchor=(0,.45));save(f,'fj01')
# ---- bar for the coupling
kap=4e-11
al=lambda v:v*v/(4*np.pi*kap*hb*c)
R['alpha_tilt']=al(muB*1.2);R['alpha_1eV']=al(qe);R['v_need_eV']=np.sqrt(4/np.pi*4*np.pi*kap*hb*c)/qe
# ---- 2 arrival law
I=quad(lambda u:u**-1.5*(1-np.exp(-u)),0,1)[0]+quad(lambda u:u**-1.5*(1-np.exp(-u)),1,np.inf)[0];R['arrival_integral']=I;R['two_sqrt_pi']=2*np.sqrt(np.pi)
def N(t): # units nu r0^3, Gamma0=1
    g=lambda s:4*np.pi/3*0+4*np.pi*s*s*(1-np.exp(-t/s**6)); r1=max(3,3*t**(1/6)); return quad(g,1,r1,limit=400)[0]+quad(g,r1,np.inf,limit=400)[0]
t=np.logspace(-2,6,60);n=np.array([N(x) for x in t]);as_=4*np.pi**1.5/3*np.sqrt(t)
R['arrival_ratio_1e6']=(N(1e6)+4*np.pi/3)/(4*np.pi**1.5/3*1e3)
f,a=ax_();a[0].loglog(t,n,label='free coupling, exact');a[0].loglog(t,as_,'--',color=C,lw=1,label=r'$\frac{4}{3}\pi^{3/2}\nu r_0^3\sqrt{\Gamma_0t}$');a[0].set(xlabel=r'time $\Gamma_0t$',ylabel=r'cells received$\,/\,\nu r_0^3$');a[0].legend()
a[1].loglog(t[t>1],np.sqrt(1/t[t>1]),label='standing gate, free coupling');a[1].loglog(t[t>1],1+0*t[t>1],label='captured line at constant speed');a[1].set(xlabel=r'time $\Gamma_0t$',ylabel='power (relative)',ylim=(5e-4,4));a[1].legend(loc='lower left');save(f,'fj02')
# ---- 3 sharpness
eps=np.logspace(-15,-1,200);ratio=1/np.sqrt(1-(1-eps)**2)
R['sweep']={k:1/np.sqrt(1-(1-e)**2) if e>1e-15 else 1/np.sqrt(2*e) for k,e in (('1e-4',1e-4),('1e-6',1e-6),('1e-9',1e-9),('1e-12',1e-12))}
tau=.1;yr=3.156e7
R['detuning']=[dict(turns=k,time_s=k*tau,dOmega=10./k,rel_drive=10./k/(20*np.pi),field_rel=.5*(10./k/wA)**2) for k in (1,1e3,1e6,yr/tau)]
f,a=ax_();a[0].loglog(eps,ratio);a[0].set(xlabel=r'stability of the gate field $\varepsilon$',ylabel='turns in a sweep / turns at $B=0$');a[0].plot([1e-6,1e-9],[R['sweep']['1e-6'],R['sweep']['1e-9']],'o',color=C,ms=4);a[0].text(2e-6,900,'$10^{-6}$',color=C);a[0].text(2e-9,2.6e4,'$10^{-9}$',color=C)
k=np.logspace(0,8.5,100);a[1].loglog(k,10/k/(20*np.pi),label='reach of the gate, $1/k$');a[1].loglog(k,10/k/(20*np.pi)*np.sqrt(k),label='power of one pulse, $k^{-1/2}$');a[1].loglog(k,1/(k*tau)/(20*np.pi),':',color=K,lw=1.2,label='limit of the running time');a[1].set(xlabel='turn $k$',ylabel=r'detuning $\delta\Omega_k/\Omega_p$');a[1].legend(loc='lower left');save(f,'fj03')
# ---- 4 attraction
E1=qe;MBA=M*BA;kF=(3*np.pi**2*1.7e29)**(1/3);N0=1.15e28/qe
Q1=lambda z:z/2*np.log((z+1)/(z-1))-1
def V(be,hx,hz=E1):
    s=MBA*(1-be**2);ct=np.sqrt(1-be**2);X=hx*be+muB*BA*be;h=np.hypot(X,hz*ct);d=ct*((hx*hx-hz*hz)*be+hx*muB*BA*be)/h;return N0*d*d/(2*kap*kF**2)*Q1(1+s/(2*kap*kF**2))
kt=0.709;R['U1']=.5*kt*Q1(1+kt);be=np.linspace(.001,.9995,900);f,a=ax_(1,2.4,4.2)
for r,cl in ((0,T),(.5,B_),(.8,G),(.95,P)): a[0].plot(be,V(be,r*E1),color=cl,label='$h_x/h_z=%g$'%r)
a[0].axhline(R['U1'],color=C,lw=.9,ls='--');a[0].text(.02,R['U1']+.012,'screened repulsion $N_0U_1$',color=C,fontsize=7.8);a[0].set(xlabel='gate field $B/B_A$',ylabel='$N_0V_1$',xlim=(0,1),ylim=(0,.6));a[0].legend();save(f,'fj04');R['V_0.76']=float(V(.76,0))
# ---- 5 block magnet
Br=1.2;aa=bb=.02;L=.01
om=lambda z:4*np.arctan(aa*bb/(2*z*np.sqrt(4*z*z+aa*aa+bb*bb)))
Bz=lambda z:Br/(4*np.pi)*(om(z)-om(z+L))
dip=lambda z:mu0/(2*np.pi)*(Br/mu0*aa*bb*L)/(z+L/2)**3
g_=lambda z:(Bz(z+1e-6)-Bz(z-1e-6))/2e-6
R['Bz_mT']={str(int(z*1e3)):Bz(z)*1e3 for z in (.001,.005,.01,.015,.02)};R['grad_15']=g_(.015);Ncoil=300;rc=.01
R['K_NperA_15mm_face']=Ncoil*np.pi*rc**2*abs(g_(.015));R['dipole_K_20mm']=Ncoil*np.pi*rc**2*3*mu0*(Br/mu0*4e-6)/(2*np.pi*.02**4)
z=np.linspace(.0005,.05,400);f,a=ax_();a[0].semilogy(z*1e3,Bz(z)*1e3,label='block, exact');a[0].semilogy(z*1e3,dip(z)*1e3,'--',color=C,lw=1.1,label='dipole');a[0].set(xlabel='distance from the face (mm)',ylabel='$B_z$ (mT)',ylim=(3,2e3));a[0].legend()
from coupling import K as Kx
zz_=np.linspace(.001,.03,70);a[1].plot(zz_*1e3,[Kx(.01,q) for q in zz_]);a[1].axhline(1.35,color=K,lw=.7,ls=':');a[1].plot([8.73,15],[1.35,.546],'o',color=C,ms=4);a[1].text(9.6,1.5,'1.35 N/A at 8.7 mm',color=C,fontsize=7.8);a[1].text(15.5,.68,'0.546 N/A at 15 mm',color=C,fontsize=7.8);a[1].set(xlabel='distance of the coil from the face (mm)',ylabel='coupling $K$ (N/A)',xlim=(0,30),ylim=(0,6.5));save(f,'fj05')
# ---- 6 two rings
def Mn(R1,R2,d,zz):
    s=np.linspace(1e-9,60/zz,24000);return mu0*np.pi*R1*R2*trap(j1(s*R1)*j1(s*R2)*j0(s*d)*np.exp(-s*zz),s)
def Mco(R1,R2,zz):
    k2=4*R1*R2/((R1+R2)**2+zz**2);k=np.sqrt(k2);return mu0*np.sqrt(R1*R2)*((2/k-k)*ellipk(k2)-2/k*ellipe(k2))
Rr=.05;zz=.005;wire=.001
R['M_check']=[Mn(Rr,Rr,0,zz),Mco(Rr,Rr,zz)]
L0=mu0*Rr*(np.log(8*Rr/wire)-2);dd=np.linspace(0,.15,121);Mm=np.array([Mn(Rr,Rr,x,zz) for x in dd]);d0=brentq(lambda x:Mn(Rr,Rr,x,zz),.06,.095)
R['ring_L_nH']=L0*1e9;R['ring_M0_nH']=Mm[0]*1e9;R['ring_zero_over_D']=d0/(2*Rr);R['tune_span']=[1/np.sqrt(1+Mm[0]/L0),1/np.sqrt(1+Mm.min()/L0)]
f,a=ax_();a[0].plot(dd/(2*Rr),Mm/L0);a[0].axhline(0,color=K,lw=.6);a[0].axvline(d0/(2*Rr),color=C,lw=.8,ls='--');a[0].text(d0/(2*Rr)+.03,.42,'no coupling',color=C,fontsize=7.8);a[0].set(xlabel='distance of the axes / ring diameter',ylabel='$M/L$')
a[1].plot(dd/(2*Rr),1/np.sqrt(1+Mm/L0),label='same sense');a[1].plot(dd/(2*Rr),1/np.sqrt(1-Mm/L0),label='opposite sense');a[1].set(xlabel='distance of the axes / ring diameter',ylabel='resonance / single ring');a[1].legend();save(f,'fj06')
# field of two overlapping rings, cut through the axes
def loop(x,zv,x0,z0,Rr,n=400):
    ph=(np.arange(n)+.5)*2*np.pi/n;bx=0*x;bz=0*x
    for p in ph:
        lx,ly=x0+Rr*np.cos(p),Rr*np.sin(p);tx,ty=-np.sin(p),np.cos(p);rx,ry,rz=x-lx,-ly,zv-z0;r3=(rx*rx+ry*ry+rz*rz+1e-7)**1.5
        bx=bx+(ty*rz)/r3;bz=bz+(tx*ry-ty*rx)/r3
    return bx*mu0/4/np.pi*Rr*2*np.pi/n,bz*mu0/4/np.pi*Rr*2*np.pi/n
X,Z_=np.meshgrid(np.linspace(-.12,.12,161),np.linspace(-.07,.07,95));f,a=ax_(2,2.1)
for ax,sg,tt in ((a[0],1,'same sense'),(a[1],-1,'opposite sense')):
    b1=loop(X,Z_,-.03,-.0025,Rr);b2=loop(X,Z_,.03,.0025,Rr);bx=b1[0]+sg*b2[0];bz=b1[1]+sg*b2[1];ax.streamplot(X*100,Z_*100,bx,bz,density=1.1,color=T,linewidth=.6,arrowsize=.6)
    for x0,z0,cl,s in ((-.03,-.0025,C,1),(.03,.0025,B_,sg)):
        for q in (-1,1): ax.plot((x0+q*Rr)*100,z0*100,'o',ms=7,mfc='white',mec=cl,zorder=5);ax.plot((x0+q*Rr)*100,z0*100,'.' if q*s>0 else 'x',ms=4 if q*s>0 else 3.6,mew=1,color=cl,zorder=6)
    ax.set(xlabel='x (cm)',ylabel='z (cm)',aspect='equal',xlim=(-12,12),ylim=(-7,7));ax.annotate(tt,(0,1.035),xycoords='axes fraction',xytext=(17,0),textcoords='offset points',va='bottom')
save(f,'fj07')
# ---- 8 transfer efficiency
eta=lambda U:U*U/(1+np.sqrt(1+U*U))**2
f,a=ax_();U=np.logspace(-1,3,200);a[0].semilogx(U,eta(U));a[0].set(xlabel=r'$U=k\sqrt{Q_1Q_2}$',ylabel='greatest efficiency',ylim=(0,1.02))
dz=np.linspace(.02,.5,80)
for Q in (100,300,1000): a[1].plot(dz*100,[eta(Mco(Rr,Rr,x)/L0*Q) for x in dz],label='$Q=%d$'%Q)
a[1].set(xlabel='distance of two rings of 5 cm radius (cm)',ylabel='greatest efficiency',ylim=(0,1.02));a[1].legend();save(f,'fj08');R['eta_10cm_Q300']=eta(Mco(Rr,Rr,.1)/L0*300);R['eta_50cm_Q300']=eta(Mco(Rr,Rr,.5)/L0*300)
# ---- 9 winding and load
rho=1.68e-8;Rw=1.6128;f,a=ax_();x=np.logspace(-1.5,1.5,200);a[0].semilogx(x,4*x/(1+x)**2,label='power / greatest power');a[0].semilogx(x,x/(1+x),label='efficiency');a[0].set(xlabel='$R_L/R$',ylim=(0,1.25));a[0].legend(loc='upper left',ncols=2,columnspacing=1)
Pw=np.linspace(0,2,100);
for Bv,cl in ((.05,S),(.1,T),(.3,B_),(.6,C)): a[1].plot(Pw,Bv*np.sqrt(3.7e-6*Pw/rho),color=cl,label='%g T'%Bv)
a[1].axhline(1.35,color=K,lw=.7,ls=':');a[1].set(xlabel='heat in the winding (W)',ylabel='greatest force (N)');a[1].legend(title='field at the wire',title_fontsize=7.6);save(f,'fj09')
wl=18.85;Vcu=wl*np.pi*(.25e-3)**2;R['Vcu_mm3']=Vcu*1e9;R['K_over_sqrtR']=1.35/np.sqrt(Rw);R['B_eff']=1.35/np.sqrt(Rw)*np.sqrt(rho/Vcu);R['heat_1A_peak_W']=.5*Rw
R['adiabatic_K_per_s']=.5*Rw/(Vcu*8960*385);R['dT_steady']=.5*Rw/(10*2*np.pi*.01*.02*1)
# ---- 10 skin depth, plates
mat=dict(copper=(1.68e-8,1,T),iron=(1e-7,2000,C),gadolinium=(1.3e-6,1,B_));f,a=ax_();fr=np.logspace(0,6,200)
for k_,(r_,m_,cl) in mat.items(): a[0].loglog(fr,np.sqrt(r_/(np.pi*fr*mu0*m_))*1e3,color=cl,label=k_)
a[0].set(xlabel='frequency (Hz)',ylabel='skin depth (mm)');a[0].legend();dv=np.logspace(-2,.5,100);ed=lambda d,r_:np.pi**2*1.2**2*10**2*d**2/6/r_
for k_ in ('copper','iron','gadolinium'): a[1].loglog(dv,ed(dv*1e-3,mat[k_][0]),color=mat[k_][2])
a[1].set(xlabel='plate thickness (mm)',ylabel='loss (W m$^{-3}$)');save(f,'fj10')
R['skin_cu_10Hz_mm']=np.sqrt(1.68e-8/(np.pi*10*mu0))*1e3;R['eddy_gd_0.1mm_Wm3']=ed(1e-4,1.3e-6);R['eddy_gd_turn_uJ']=ed(1e-4,1.3e-6)*40e-9*.1*1e6
# ---- 11 Halbach
hal=lambda h,lam,m:Br*(1-np.exp(-2*np.pi*h/lam))*np.sin(np.pi/m)/(np.pi/m);h=np.linspace(0,.03,100);f,a=ax_()
for m_ in (4,8,16): a[0].plot(h/.04,hal(h,.04,m_),label='%d blocks per period'%m_)
a[0].set(xlabel=r'height / period',ylabel='field at the face (T)');a[0].legend();z=np.linspace(0,.03,100);a[1].semilogy(z*1e3,hal(.01,.04,8)*np.exp(-2*np.pi*z/.04)*1e3,label='array, period 40 mm');a[1].semilogy(z[1:]*1e3,Bz(z[1:])*1e3,'--',color=C,lw=1.1,label='single block');a[1].set(xlabel='distance (mm)',ylabel='field (mT)');a[1].legend();save(f,'fj11');R['halbach_10mm_40mm_8']=hal(.01,.04,8)
# ---- 12 crank
th=np.linspace(0,2*np.pi,721);lam=.2;ra=1.5e-3;w=20*np.pi;y=ra*np.cos(th)+np.sqrt((ra/lam)**2-ra**2*np.sin(th)**2)-ra/lam
acc=np.gradient(np.gradient(y,th),th)*w*w;f,a=ax_();a[0].plot(np.degrees(th[3:-3]),acc[3:-3],label='exact');a[0].plot(np.degrees(th),-ra*w*w*(np.cos(th)+lam*np.cos(2*th)),'--',color=C,lw=1.1,label='two harmonics');a[0].set(xlabel='crank angle (deg)',ylabel='acceleration (m s$^{-2}$)',xticks=(0,90,180,270,360));a[0].legend()
ff=1.495;a[1].plot(np.degrees(th),ff*ra*np.abs(np.sin(th))*1e3,label='one piston');a[1].plot(np.degrees(th),ff*ra/2*(np.abs(np.sin(th))+np.abs(np.cos(th)))*1e3,label='two half pistons at 90 deg');a[1].axhline(2*ff*ra/np.pi*1e3,color=K,lw=.7,ls=':');a[1].set(xlabel='crank angle (deg)',ylabel='torque (mN m)',xticks=(0,90,180,270,360),ylim=(0,2.9));a[1].legend(loc='upper center',ncols=2,columnspacing=1);save(f,'fj12')
cy=2*np.sqrt(1-4/np.pi**2)-2+4/np.pi*np.arcsin(2/np.pi);R['ripple_coeff']=cy;tr=np.abs(np.sin(th[:361]))-2/np.pi;R['ripple_check']=trap(np.maximum(tr,0),th[:361]);J0=1.57e-5;R['ripple']=cy*ff*ra/(J0*w*w);R['amax']=ra*w*w*(1+lam);R['m_res']=800/w**2;R['F_inertia']=R['m_res']*ra*w*w
g2=.5*(np.abs(np.sin(th))+np.abs(np.cos(th)))-2/np.pi;E=np.concatenate([[0],np.cumsum((g2[1:]+g2[:-1])/2*np.diff(th))]);R['ripple2_coeff']=E.max()-E.min()
# ---- 13 plates
mu=7.55*muB;nn=3.02e28;TC=293.
def mm(Tk,Bf):
    F=lambda m:m-np.tanh((TC*m+mu*Bf/kB)/Tk)
    if Bf==0: return 0. if Tk>=TC else brentq(F,1e-4,1)
    return brentq(F,1e-9,1)
def gg(m,Tk,Bf): return -.5*kB*TC*m*m-mu*Bf*m+kB*Tk*sum((1+s*m)/2*np.log((1+s*m)/2) for s in(1,-1))
ww=lambda Tk,Bf=1.2:nn*(gg(mm(Tk,0),Tk,0)-gg(mm(Tk,Bf),Tk,Bf))
Tt=np.linspace(260,340,161);f,a=ax_();a[0].plot(Tt,[mm(x,0) for x in Tt],label='$B=0$');a[0].plot(Tt,[mm(x,1.2) for x in Tt],label='$B=1.2$ T');a[0].set(xlabel='temperature (K)',ylabel='magnetization $m$');a[0].legend()
dT=np.linspace(0,40,60);W_=[2*20e-9*(ww(293-x/2)-ww(293+x/2))*1e3 for x in dT];a[1].plot(dT,W_);a[1].axhline(8.97,color=C,lw=.9,ls='--');a[1].text(24,9.8,'8.97 mJ, reference turn',color=C,fontsize=7.8,va='bottom');a[1].set(xlabel='temperature difference (K)',ylabel='work per turn (mJ)',ylim=(0,None));save(f,'fj13')
Wt=2*20e-9*(ww(288)-ww(298));R['W_turn_mJ']=Wt*1e3;R['dT_min_K']=brentq(lambda x:2*20e-9*(ww(293-x/2)-ww(293+x/2))-8.97e-3,1,20)
Cv=2.3e6;Qc=Wt/(1-288/298);sens=40e-9*Cv*10;R['Q_carnot_J']=Qc;R['Q_sens_J']=sens;R['eff']={str(e):Wt/(Qc+(1-e)*sens) for e in (0,.5,.8,.9,.95,1)}
f,a=ax_();Dth=4.6e-6;d=np.logspace(-2,.3,100);a[0].loglog(d,(d*1e-3)**2/np.pi**2/Dth);a[0].axhline(2.5e-3,color=C,lw=.9,ls='--');a[0].text(.012,3.2e-3,'tenth of a stroke cycle... 2.5 ms'.replace('tenth of a stroke cycle... ',''),color=C);a[0].set(xlabel='plate thickness (mm)',ylabel='thermal time (s)')
e=np.linspace(0,1,100);a[1].plot(e,Wt/(Qc+(1-e)*sens)*100);a[1].axhline((1-288/298)*100,color=K,lw=.7,ls=':');a[1].text(.02,3.42,'Carnot',fontsize=7.8);a[1].set(xlabel='share of plate heat passed on',ylabel='efficiency (%)',ylim=(0,3.8));save(f,'fj14')
# ---- 15 loss budget and count
f,a=ax_();n=np.logspace(0,5,200)
for s_,cl in ((.1,S),(1,T),(5,C)): a[0].loglog(n,5*s_/np.sqrt(n),color=cl,label='spread %g mJ per turn'%s_)
a[0].axhline(.1,color=K,lw=.7,ls=':');a[0].set(xlabel='turns counted',ylabel='gain at 5 sigma (mJ)',ylim=(None,3e2));a[0].legend()
Vg=np.linspace(0,1.5,100);a[1].plot(Vg,Vg**2*4e-4/2/mu0);a[1].axhline(1.495,color=C,lw=.9,ls='--');a[1].set(xlabel='field at a pole face of 4 cm$^2$ (T)',ylabel='force (N)',yscale='log',ylim=(.1,1e3));a[1].text(.75,.75,'needed, 1.495 N',color=C,fontsize=7.8);save(f,'fj15')
R['n_5sigma_1mJ_for_0.1']=(5*1/.1)**2;R['pole_force_1.2T_N']=1.2**2*4e-4/2/mu0;R['B_for_1.495N']=np.sqrt(1.495*2*mu0/4e-4)
# ---- 16 scales
f,a=ax_(1,2.5,6.0);nm=['mass $W/c^2$ (kg)','cell of line (m)','opened magnet (m$^3$)','plates, one stack (m$^3$)','line (m)','work (J)','force (N)','cells','raw vacuum at $\\rho_\\Lambda$ (m$^3$)'];vv=[9.98e-20,1.229e-13,4.8e-9,15.5e-9,6.73e-3,8.97e-3,1.495,5.48e10,1.4e7];yy=np.arange(len(nm));a[0].hlines(yy,1e-21,vv,color=S,lw=1);a[0].plot(vv,yy,'o',color=T,ms=5);a[0].set_xscale('log');a[0].set_yticks(yy,nm);a[0].set(xlabel='value for one turn of 8.97 mJ, in SI units',xlim=(1e-21,1e13));save(f,'fj16')
# ---- remaining numbers
R['hoop_MPa']=7850*(w*.025)**2/1e6;R['rod_buckling_N']=np.pi**3*2.0e11*(1.5e-3)**4/4/.05**2
R['cap_mF_5V_4V']=.0897/(.5*(25-16))*1e3*1.0;R['yoke_t_mm']=1.2*4e-4/(1.6*2*.02)*1e3
R['helmholtz']=(4/5)**1.5*mu0*300*1/.01*1e3;R['sphere_M']=1/(1+1/3*10)*10
def pl(o):
    if isinstance(o,dict): return {k:pl(v) for k,v in o.items()}
    if isinstance(o,(list,tuple)): return [pl(v) for v in o]
    return float(o)
json.dump(pl(R),open('results.json','w'),indent=1);print(json.dumps(pl(R),indent=1))

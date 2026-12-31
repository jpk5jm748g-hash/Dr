"""Section 92: 18 combinations of the helium rates.  What the image needs (profile, transfer of the 15-mm beam) and what it does not need (power)."""
import numpy as np,sys,math
from icp2 import *
from scipy.special import jn_zeros,j0,j1
k0=2*np.pi*30e9/299792458; R=[]
def transfer(r,nr,nu,L=.01,w=.015,Rm=.25,M=120,nz=60):
    """paraxial-free (angular-spectrum) propagation of a scalar beam through the density with cos(pi z/L), relative overlap with the free beam"""
    a=jn_zeros(0,M)/Rm; a=a[a<.97*k0]; x=np.linspace(0,Rm,2500); dx=x[1]-x[0]; J=j0(np.outer(x,a)); nm=Rm**2/2*j1(a*Rm)**2; fw=lambda f:(J*(f*x*dx)[:,None]).sum(0)/nm; bw=lambda c:J@c; kz=np.sqrt(k0**2-a**2+0j); u=np.exp(-x**2/w**2)+0j; z0=.02
    n=np.interp(x,r,nr,right=0.); c=fw(u)*np.exp(-1j*kz*z0); free=fw(u)*np.exp(1j*kz*z0); dz=L/nz; c=c*np.exp(1j*kz*(z0-L/2))
    for i in range(nz):
        c=c*np.exp(1j*kz*dz/2); chi=-(np.pi/2)*n*np.cos(np.pi*((i+.5)*dz-L/2)/L)/(1+1j*nu); f=bw(c)*np.exp(1j*k0*(np.sqrt(1+chi)-1)*dz); c=fw(f)*np.exp(1j*kz*dz/2)
    c=c*np.exp(1j*kz*(z0-L/2)); g=bw(c); h=bw(free); return (g*h.conj()*x).sum()/(abs(h)**2*x).sum()
s=int(sys.argv[1]) if len(sys.argv)>1 else -1; j=0
for ion in ('He+','He2+'):
    for sw in (0.,.3,1.):
        for fex in (.3,1.,3.):
            c=Cell2(p=570,Rb=.030,Rc=.042,N=160,ion=ion).run(.43*nc,sw=sw,fex=fex); co,d=fit(c); nc_=c.n/nc
            # the operator sets power and pressure: scale to fitted rise 0.5
            q=.5/co[1]; T=transfer(c.r,nc_*q,c.nup); TT=[transfer(c.r,nc_*q,.03,w=w_) for w_ in (.0103,.012,.015,.018,.02)]; R.append((ion,sw,fex,c.power*q,co[0]*q,d,c.nup,T,1e3*c.r[c.n.argmax()],TT)); print('HE',ion,'stepwise',sw,'excitation',fex,'power at rise 0.5: %.0f'%(c.power*q),'axis %.4f dev %.3f nu/w %.4f peak at %.1f mm'%(co[0]*q,d,c.nup,1e3*c.r[c.n.argmax()]),'T %.5f %+.5fi'%(T.real,T.imag),'it',c.it,flush=True)
T=np.array([q[7] for q in R]); P=np.array([q[3] for q in R]); print('HE power %.0f to %.0f'%(P.min(),P.max()),'spread of T: largest distance from the mean %.2e'%abs(T-T.mean()).max(),'amplitude %.5f to %.5f phase %.5f to %.5f'%(abs(T).min(),abs(T).max(),np.angle(T).min(),np.angle(T).max()))
for ion in ('He+','He2+'):
    for sw in (0.,.3,1.): p=[q[3] for q in R if q[0]==ion and q[1]==sw]; print('HE',ion,sw,'d ln P / d ln excitation',round(math.log(p[1]/p[0])/math.log(1/.3),2),round(math.log(p[2]/p[1])/math.log(3),2))

A=np.array([q[9] for q in R]); ph=np.angle(A[:,2])     # pressure set so that nu/w = 0.030; one measured phase (15-mm beam) selects the member of the family
for i,w_ in enumerate((10.3,12,15,18,20)):
    X=np.stack([np.ones(len(ph)),ph,ph**2],1); co_=np.linalg.lstsq(X.astype(complex),A[:,i],rcond=None)[0]; print('HE beam %.1f mm: spread of T %.1e, after one measured phase of the 15-mm beam %.1e'%(w_,abs(A[:,i]-A[:,i].mean()).max(),abs(X@co_-A[:,i]).max()))
# measured power (5 %) and phase (1 mrad) give both rates for each ion species
for ion in ('He+','He2+'):
    q=[r for r in R if r[0]==ion]; f=lambda sw,fe:[r for r in q if r[1]==sw and r[2]==fe][0]
    for fe in (1.,): a,b=f(.3,.3),f(.3,3.); c1,d1=f(0.,fe),f(1.,fe); J=np.array([[math.log(b[3]/a[3])/math.log(10),(math.log(d1[3])-math.log(c1[3]))/1.],[(np.angle(b[9][2])-np.angle(a[9][2]))/math.log(10),np.angle(d1[9][2])-np.angle(c1[9][2])]]); iv=np.linalg.inv(J); s_=np.sqrt((iv**2)@np.array([.05**2,.001**2])); print('HE',ion,'rates from power and phase: excitation known to %.0f %%, stepwise share to %.2f'%(100*s_[0],s_[1]))

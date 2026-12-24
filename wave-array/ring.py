"""Single coaxial device: heave coefficients from exact axisymmetric ring sources (same fields as the certified run)."""
import numpy as np,ring_trial as t
from scipy.special import j0,j1
g,h,rho=9.81,25.,1025.
def single(T,eps=1e-6):
    w=2*np.pi/T; s=eps*w-1j*w; B,S,X,G,N,V,k=t.solve(-s*s/g,m=70,d=.33,dw=.08,mind=.12); phi=G@X; W=B[:,4]; kr=k.real
    Z=-rho*s*(V.T@(W[:,None]*phi)); r,z,nr,nz=B[:,0],B[:,1],B[:,2],B[:,3]
    inc=-1j*g/w*np.cosh(kr*(z+h))/np.cosh(kr*h)*j0(kr*r); dn=-1j*g/w/np.cosh(kr*h)*kr*(np.sinh(kr*(z+h))*j0(kr*r)*nz-np.cosh(kr*(z+h))*j1(kr*r)*nr)
    F=np.array([-(1j*w*rho)*np.sum(W*(inc*V[:,j]-phi[:,j]*dn)) for j in(0,1)])   # Haskind form
    cg=w/kr/2*(1+2*kr*h/np.sinh(2*kr*h)); H=kr/(4*rho*g*cg)*np.outer(F,F.conj()).real
    return dict(A=-Z.imag/w,B=(Z.real+Z.real.T)/2,F=F,H=H,k=kr)

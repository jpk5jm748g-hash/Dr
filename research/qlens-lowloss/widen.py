# Taper between the single-mode guide (1.2 um) and the wide straight guide (3.6 um) of the 50-nm film: power that stays in the fundamental mode.
# Effective-index model: film index from the slab equation, lateral scalar modes on a fine grid, local-mode propagation in short steps.
import numpy as np, sys, json
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
lam=.78; k=2*np.pi/lam; nc=1.4537; nf=2.0; h=.05   # oxide, nitride at 780 nm
f=lambda n: np.tan(k*np.sqrt(nf**2-n**2)*h/2)-np.sqrt(n**2-nc**2)/np.sqrt(nf**2-n**2)
ns=brentq(f,nc+1e-9,1.6); print('film index %.5f'%ns)
def run(L,W0=1.2,W1=3.6,dx=.02,dz=.25,half=14.,off=0.):
    x=np.arange(-half,half+dx/2,dx)
    def modes(W):
        fr=np.clip((W/2-abs(x))/dx+.5,0,1); n2=nc**2+(ns**2-nc**2)*fr
        w,v=eigh_tridiagonal(-2/dx**2+k*k*n2,np.full(len(x)-1,1/dx**2),select='i',select_range=(len(x)-60,len(x)-1)); return np.sqrt(np.maximum(w[::-1],1.)),v[:,::-1]
    N=int(round(L/dz)); b,v=modes(W0); a=np.zeros(60,complex); a[0]=1
    for i in range(N):
        W=W0+(W1-W0)*(i+.5)/N; b2,v2=modes(W); a=(v2.T@v)@a; a=a*np.exp(1j*b2*dz); b,v=b2,v2
    b2,v2=modes(W1); a=(v2.T@v)@a; return abs(a[0])**2,abs(a[1:6])**2
for L in (25.,50.,100.):
    for dx,dz in ((.04,.5),(.02,.25)):
        t,o=run(L,dx=dx,dz=dz); print('WIDEN L %g dx %g dz %g: power in the fundamental mode %.6f, loss %.5f dB, higher modes'%(L,dx,dz,t,-10*np.log10(t)),np.array2string(o,precision=2),flush=True)

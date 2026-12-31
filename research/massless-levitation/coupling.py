"""Conversion coupling from first principles: electron on a ring with a flux pulse, and electron spin with a many-level 'payload'."""
import numpy as np, json
hb,e,me=1.054571817e-34,1.602176634e-19,9.1093837015e-31;muB=e*hb/2/me
print('RESULT',json.dumps(dict(hO=muB*1e-3,T=np.pi*hb/(2*muB*1e-3),Tring=np.pi*hb/(muB*1e-3),p1kHz=(2*np.pi*1e3*np.pi*hb/(2*muB*1e-3))**2,Tco=np.pi*hb/(2*muB*1e-3)/2/1.8e-3)))
# ring: units E0=hbar^2/(2 me a^2); (k+f)^2 + v cos(2 m phi), f = Phi/(h/e); X*Phi = 2 k f E0
K=12;k=np.arange(-K,K+1);n=len(k)
def ring(m,v,f1):
    V=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            if abs(k[i]-k[j])==2*m:V[i,j]=v/2
    H0=np.diag(k.astype(float)**2)+V;w,U=np.linalg.eigh(H0)
    c=np.zeros(n);c[k==m]=c[k==-m]=2**-.5;s=np.zeros(n);s[k==m]=2**-.5;s[k==-m]=-2**-.5
    ic=np.argmax(abs(U.T@c));is_=np.argmax(abs(U.T@s));a,b=U[:,ic],U[:,is_];D=abs(w[ic]-w[is_]);X=abs(b@(2*k*a))
    T=np.pi/(X*f1);N=int(np.ceil(T*D/2/np.pi))*400;dt=T/N;psi=a.astype(complex)
    for q in range(N):
        t=(q+.5)*dt;f=f1*np.cos(D*t);h=H0+np.diag(2*k*f+f*f);ew,ev=np.linalg.eigh(h);psi=ev@(np.exp(-1j*ew*dt)*(ev.T@psi))
    return dict(m=m,v=v,f1=f1,gap=D,X=X,X0=2*m,P=abs(b@psi)**2,left=abs(a@psi)**2,DT=D*T)
R=[ring(1,.2,.002),ring(1,.2,.0005),ring(2,.4,.0005)]
for r in R:print('RESULT ring',json.dumps({a:float(b) for a,b in r.items()}))
# payload: 6 levels with a force term, spin branch
rng=np.random.default_rng(1);A=rng.normal(size=(6,6))+1j*rng.normal(size=(6,6));Hat=(A+A.conj().T)/2;Hat+=(1-np.linalg.eigvalsh(Hat)[0])*np.eye(6)
B=rng.normal(size=(6,6));F=(B+B.T)/2;C=rng.normal(size=(6,6));O=(C+C.T)/2;W=rng.normal(size=(12,12))+1j*rng.normal(size=(12,12));W=(W+W.conj().T)/2;W/=np.linalg.norm(W,2)
sx=np.array([[0,1],[1,0]]);PM=np.diag([1,0]);I2=np.eye(2)
def pay(eps,Om,N=4000):
    psi=np.kron(rng.normal(size=6),[1,0]).astype(complex);psi/=np.linalg.norm(psi);ref=psi.copy();T=np.pi/2/Om;dt=T/N;bd=0;om=0
    ideal=psi.copy()
    for q in range(N):
        h=np.kron(Hat+np.cos(3*q*dt)*F,I2);f=lambda x,H:(lambda w,v:v@(np.exp(-1j*w*dt)*(v.conj().T@x)))(*np.linalg.eigh(H))
        bd+=np.linalg.norm(eps*W@ideal)*dt
        psi=f(psi,h+Om*np.kron(np.eye(6),sx)+eps*W);ideal=f(ideal,h+Om*np.kron(np.eye(6),sx));ref=f(ref,h)
        om=max(om,abs((ideal.conj()@np.kron(O,I2)@ideal-ref.conj()@np.kron(O,I2)@ref).real))
    hp=np.kron(Hat,PM);ev=lambda x,M:float((x.conj()@M@x).real)
    return dict(eps=eps,left=ev(psi,np.kron(np.eye(6),PM)),bound=bd**2,HP=ev(ideal,hp),HD=ev(ideal,np.kron(Hat,I2-PM)),Hat_ref=ev(ref,np.kron(Hat,I2)),atoms_diff=om)
for x in (0.,.01,.05):print('RESULT payload',json.dumps(pay(x,2.)))

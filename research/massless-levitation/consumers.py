"""Numbers for the devices of the book that had equations but no values: ports with losses.
Every closed formula of the text is compared with a direct solution of the Schroedinger, master or Langevin equation."""
import json,math
import numpy as np
hb=1.054571817e-34;kB=1.380649e-23;tp=2*math.pi;O={}
def ex(H,t):
    w,v=np.linalg.eigh(H);return (v*np.exp(-1j*w*t))@v.conj().T
def expm(A):
    n=max(0,int(np.ceil(np.log2(max(1e-300,np.linalg.norm(A,1)))))+6);A=A/2**n;R=np.eye(len(A),dtype=complex);T=R.copy()
    for k in range(1,19):T=T@A/k;R=R+T
    for _ in range(n):R=R@R
    return R
def liou(H,Ls):
    d=len(H);I=np.eye(d);L=-1j*(np.kron(H,I)-np.kron(I,H.T))
    for c in Ls:
        n=c.conj().T@c;L=L+np.kron(c,c.conj())-.5*(np.kron(n,I)+np.kron(I,n.T))
    return L
def evo(L,r,t):d=len(r);return (expm(L*t)@r.reshape(-1)).reshape(d,d)
def eta(g,ka,kb):
    k=(ka+kb)/2;d=(ka-kb)/4;L=math.sqrt(g*g-d*d);return (g/L)**2*math.exp(-math.pi*k/2/L),math.pi/2/L
# --- one port |a>=load ground, store full ; |b> ; |0> everything lost
def port(g,ka,kb):
    H=np.zeros((3,3),complex);H[0,1]=H[1,0]=g
    c1=np.zeros((3,3),complex);c1[2,0]=math.sqrt(ka);c2=np.zeros((3,3),complex);c2[2,1]=math.sqrt(kb)
    e,t=eta(g,ka,kb);r=np.zeros((3,3),complex);r[0,0]=1;f=evo(liou(H,[c1,c2]),r,t);assert abs(f[1,1].real-e)<1e-9,(e,f[1,1]);return e,t
def rec(k,**v):O[k]={a:(float(b) if isinstance(b,(int,float,np.floating)) else b) for a,b in v.items()};print(k,O[k])
# gate / reset
e,t=port(tp*10e6,1/500e-6,1/100e-6);rec('gate',eta=e,t=t,E=hb*tp*5e9,back=e*e)
# leakage |2>->|1| with store resonator n=0,1 ; transmon 4 levels, detuned |1>->|0| ; smooth pulse
def leak(tau,g0=tp*10e6,an=tp*200e6):
    n=2000;h=tau/n;b=np.diag(np.sqrt([1,2,3]),1);a=np.array([[0,1],[0,0]]);X=np.kron(b,a.T);X=X+X.T
    E=np.array([0,1*an,1*an,0.]) # in the frame of the 2->1 gap: E_k - k*w21 : 0, an, an, 0(level3)
    D=np.diag(np.kron(E,np.ones(2)))
    A=math.pi/2/math.sqrt(2)/(tau/2)          # peak of sin^2 pulse with area pi/2 on the sqrt2 element
    out={}
    for k in(0,1,2):
        y=np.zeros(8,complex);y[2*k]=1
        for j in range(n):y=ex(D+A*math.sin(math.pi*(j+.5)/n)**2*X,h)@y
        out[k]=np.abs(y)**2
    return out[2][2*1+1],1-out[1][2],1-out[0][0],A
l=leak(60e-9);rec('leak',removed=l[0],disturb1=l[1],disturb0=l[2],peak=l[3]/tp)
# cryogenic wiring
ke=1/1e-3;t=25e-9;q=math.pi**2/4/ke/t;rec('cryo',quanta=q,E=q*hb*tp*5e9,E20dB=100*q*hb*tp*5e9,port=(1-O['gate']['eta'])*hb*tp*5e9)
# memory
e,t=port(tp*1e6,1/100e-6,1/1e-3);rec('memory',eta=e,t=t,hold=1e-3*math.log(2*e*e),at100us=e*e*math.exp(-.1))
# network
et=.9*10**(-.2*25/10);p=et*et/2;rep=2e8/50e3;rec('network',eta=et,p=p,rate=p*rep)
# transducer
ka,kc=tp*1e6,tp*100e6;G=math.sqrt(ka*kc)/2;C=4*G*G/ka/kc
def tr(G,ka,kc,xa,xc):
    M=np.array([[-ka/2,-1j*G],[-1j*G,-kc/2]]);s=np.linalg.solve(M,-np.array([math.sqrt(xa*ka),0]));return abs(math.sqrt(xc*kc)*s[1])**2
for C in(.1,1,5):
    v=tr(math.sqrt(C*ka*kc)/2,ka,kc,.9,.9);assert abs(v-.81*4*C/(1+C)**2)<1e-12
rec('transducer',G=G/tp,n=(G/(tp*1e3))**2,eta=.81,eta01=.81*.4/1.21)
# squeezing with loss : covariance ODE from the full time dependent Hamiltonian (no averaging)
def sq(w,dw,k,T):
    n=int(T*w/tp*400);h=T/n;V=np.eye(2)/2
    def f(t,V):
        # H = w/2 (x^2+p^2) + dw cos(2wt) x^2 ... (hbar dw/2)(a+a^+)^2 cos = dw x^2 cos
        A=np.array([[-k/2,w],[-w-2*dw*math.cos(2*w*t),-k/2]]);return A@V+V@A.T+k*np.eye(2)/2
    for j in range(n):
        t=j*h;a=f(t,V);b=f(t+h/2,V+h/2*a);c=f(t+h/2,V+h/2*b);d=f(t+h,V+h*c);V=V+h/6*(a+2*b+2*c+d)
    return np.linalg.eigvalsh(V)[0]
w,dw,k,T=tp*5e9,tp*40e6,tp*.5e6,20e-9;x=dw;f=.5*(k+x*math.exp(-(k+x)*T))/(k+x);v=sq(w,dw,k,T);rec('squeeze',formula=f*2,exact=v*2,dB=10*math.log10(v*2))
# GHZ through a common mode, thermal start, loss
def ghz(N,g,kap,nb,M=14):
    sx=np.array([[0,1],[1,0]],float);J=sum(np.kron(np.kron(np.eye(2**i),sx/2),np.eye(2**(N-1-i))) for i in range(N))
    w,U=np.linalg.eigh(J);nu=2*g;T=tp/nu;a=np.diag(np.sqrt(np.arange(1,M)),1);nn=np.diag(np.arange(M))
    p=(nb/(1+nb))**np.arange(M);p/=p.sum()
    # in the J_x basis the coherences evolve separately: rho_mm' on the mode
    ms=np.unique(np.round(w,9));R={}
    for m in ms:
        for q in ms:
            Hm=nu*nn+g*m*(a+a.T);Hq=nu*nn+g*q*(a+a.T);I=np.eye(M);n=a.T@a
            L=-1j*(np.kron(Hm,I)-np.kron(I,Hq.T))+kap*(np.kron(a,a)-.5*np.kron(n,I)-.5*np.kron(I,n))
            R[m,q]=np.trace((expm(L*T)@np.diag(p).reshape(-1).astype(complex)).reshape(M,M))
    y=np.zeros(2**N);y[0]=1;c=U.T@y;rho=np.array([[c[i]*c[j]*R[round(w[i],9),round(w[j],9)] for j in range(2**N)] for i in range(2**N)]);rho=U@rho@U.T
    t=np.zeros(2**N,complex);t[0]=(1+1j)/2;t[-1]=(1-1j)/2*(1j)**N;return (t.conj()@rho@t).real,T
for N in(2,4):
    F0,T=ghz(N,tp*5e6,0,.1,24);F1,_=ghz(N,tp*5e6,1/100e-6,.1,24);rec(f'ghz{N}',F_noloss=F0,F_loss=F1,T=T)
# product formula, Ising chain
sx=np.array([[0,1],[1,0]],complex);sz=np.diag([1.,-1]).astype(complex)
def op(o,i,N):return np.kron(np.kron(np.eye(2**i),o),np.eye(2**(N-1-i)))
N=4;A=sum(op(sz,i,N)@op(sz,i+1,N) for i in range(N-1))*tp*2e6;B=sum(op(sx,i,N) for i in range(N))*tp*1.5e6;t=200e-9;r=[]
for n in(5,10,20,40):
    u=np.linalg.matrix_power(ex(A,t/n)@ex(B,t/n),n);er=np.linalg.norm(u-ex(A+B,t),2);bd=t*t/2/n*np.linalg.norm(A@B-B@A,2);assert er<=bd;r.append([n,er,bd])
rec('simulator',runs=r)
# photon source: store -> cavity g, cavity kappa, store loss gamma
g,k,ga=tp*5e6,tp*10e6,1/100e-6;H=np.array([[0,g],[g,0]],complex)-.5j*np.diag([ga,k]);
w,V=np.linalg.eig(H);c0=np.linalg.solve(V,np.array([1,0],complex));P=0
c=V[1]*c0
P=(sum(c[i]*np.conj(c[j])/(1j*(w[i]-np.conj(w[j]))) for i in range(2) for j in range(2))*k).real;f=4*g*g*k/((k+ga)*(4*g*g+k*ga));assert abs(P-f)<1e-9;rec('photon',P=f,out=.95*f,E=hb*tp*193.4e12)
# clock
wat=tp*429.228e12;rec('clock',shot=1/(wat*.5*100),oneday=1/(wat*.5*100)*math.sqrt(1/86400))
# monte carlo of the Ramsey estimate
rg=np.random.default_rng(1);d=rg.normal(0,.05,20000);pe=.5*(1+np.sin(d));k=rg.binomial(10000,pe);est=np.arcsin(np.clip(2*k/10000-1,-1,1));rec('clockmc',std=float((est-d).std()*100))
# battery with ten gaps
e,t=port(tp*10e6,1/500e-6,1/500e-6);rec('battery',one=e,E10=10*hb*tp*5e9,t=10*t,eta10=sum(e**(j+1) for j in range(10))/10,P=10*hb*tp*5e9/(10*t))
# three-body machine
def th(w,T):return 1/(1+math.exp(hb*w/kB/T))
def cyc(wc,wh,Tc,Th,M=12,g=1.):
    # store ladder M, hot, cold ; swap |E,1h,0c>-|E+1,0h,1c>
    up=np.diag(np.ones(M-1),-1);lo=np.array([[0,1],[0,0]]);X=np.kron(np.kron(up,lo),lo.T);H=g*(X+X.T);U=ex(H.astype(complex),math.pi/2)
    pD=np.zeros(M);pD[M//2]=1;ph,pc=th(wh,Th),th(wc,Tc);r=np.kron(np.kron(np.diag(pD),np.diag([1-ph,ph])),np.diag([1-pc,pc])).astype(complex);r=U@r@U.conj().T
    d=np.real(np.diag(r)).reshape(M,2,2);n=(d.sum((1,2))*np.arange(M)).sum()-M//2;return n,d.sum((0,1))[1]-pc,ph-pc
wc,wh=tp*2e9,tp*6e9
for nm,Tc,Th in(('engine',.02,.2),('fridge',.05,.1)):
    n,dc,x=cyc(wc,wh,Tc,Th);assert abs(n-x)<1e-12 and abs(dc-x)<1e-12;W=hb*(wh-wc)*x;rec(nm,x=x,W=W,Qc=-hb*wc*x,eff=1-wc/wh,carnot=1-Tc/Th,cop=wc/(wh-wc),copC=Tc/(Th-Tc) if Th>Tc else 0,power=W/1e-6)
# lidar
N0=1e-6/(hb*tp*193.4e12);R=1e4;rx=.1**2*math.pi/4;Ns=N0*.1*rx/(math.pi*R*R)*.5;rec('lidar',N0=N0,Ns=Ns,pd=1-math.exp(-Ns),dR=3e8*1e-9/2/math.sqrt(Ns))
# patterned layer: heat of the exact surface currents, direct quadrature against the formula
mu=4e-7*math.pi;a=24.1665e-3;dl=1.667e-3;rho=1.72e-8;S=np.diag([-.02,-.08,.1]);B0=np.array([1e-3,0,0])
x,wq=np.polynomial.legendre.leggauss(40);ph=np.arange(80)*tp/80;ct,pp=np.meshgrid(x,ph,indexing='ij');st=np.sqrt(1-ct**2);n=np.stack([st*np.cos(pp),st*np.sin(pp),ct],-1).reshape(-1,3);W=np.repeat(wq,80)*tp/80
def P(B0,S):
    # tangential gradient of psi inside: b_t ; K = (2l+1)/((l+1) mu0) n x b_t
    b1=B0-n*(n@B0)[:,None];Sn=a*n@S;b2=Sn-n*(Sn*n).sum(1)[:,None];K=np.cross(n,3/2*b1+5/3*b2)/mu;return rho/dl*((K**2).sum(1)*W).sum()*a*a
def Pf(B0,S):return rho/dl*math.pi*a*a/mu**2*(6*B0@B0+20/9*a*a*np.trace(S@S))
for s in((B0,0*S),(0*B0,S),(B0,S)):assert abs(P(*s)/Pf(*s)-1)<1e-10
rec('layer',P_uniform=Pf(B0,0*S),P_grad=Pf(0*B0,S),K=1.5*1e-3/mu)
print('RESULT',json.dumps(O))

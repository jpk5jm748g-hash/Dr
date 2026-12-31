"""First film of a quantum vacuum from measured records: the electromagnetic current of the quarks, Eq. (11) of Section 104.6, with the compilation of R of the Particle Data Group (2022).
Units GeV; hbar c = 0.1973269804 GeV fm."""
import re,numpy as np,math
from scipy.special import k1,j0
hc=.1973269804; al=1/137.035999; mm=.1056583755
D=[]
for l in open('R.dat'):
    if not re.match(r'\s+\d',l): continue
    q=l.split("'"); f=[float(x) for x in q[0].split()]; g=[float(x) for x in q[4].split()]; n=q[1].strip()+' '+q[3].strip()
    st=max(abs(f[4]),abs(f[5])); sy=math.hypot(f[6],max(abs(x) for x in g)/100*f[3]) if g else f[6]     # column 7: normalization, last columns: point to point (percent)
    D.append((f[0],f[3],st,sy,n,f[1],f[2]))
ex=sorted(d for d in D if d[4].startswith('EXCLSUM')); inc=sorted(d for d in D if not d[4].startswith('EXCLSUM'))
print('POINTS',len(D),'exclusive',len(ex),ex[0][0],ex[-1][0],'inclusive',len(inc),inc[0][0],inc[-1][0]); print('SAMPLE',ex[300],inc[len(inc)//2])
top=ex[-1][0]; RES=[(3.09690,5.53e-6,.10e-6,.957),(3.68610,2.33e-6,.04e-6,.957),(9.46040,1.340e-6,.018e-6,.932),(10.0234,.612e-6,.011e-6,.932),(10.3551,.443e-6,.008e-6,.932)]   # M, Gamma_ee, error, (alpha/alpha(M))^2
use=[d for d in inc if d[0]>top and not any(abs(d[0]-m)<.012 for m,_,_,_ in RES)]
m=[d[0] for d in ex]; R=[d[1] for d in ex]; s=[d[2]+d[3] for d in ex]                     # errors added linearly
e=list(np.arange(top,5.,.05))+list(np.arange(5.,12.,.25))+list(np.geomspace(12,60,12))
for a,b in zip(e[:-1],e[1:]):
    q=[d for d in use if a<d[0]<=b]
    if not q: continue
    w=np.array([1/(d[2]**2+d[3]**2+1e-12) for d in q]); x=np.array([d[0] for d in q]); y=np.array([d[1] for d in q]); er=np.array([math.hypot(d[2],d[3]) for d in q]); w/=w.sum()
    c=(w*y).sum(); sc=math.sqrt((w*(y-c)**2).sum()); m.append((w*x).sum()); R.append(c); s.append(max((w*er).sum(),sc))      # no gain from averaging, scatter included
m,R,s=map(np.array,(m,R,s)); i=np.argsort(m); m,R,s=m[i],R[i],s[i]; keep=np.concatenate([[True],np.diff(m)>1e-9]); m,R,s=m[keep],R[keep],s[keep]
W=np.zeros(len(m)); W[1:]+=np.diff(m)/2; W[:-1]+=np.diff(m)/2; ds=2*m*W           # weights of the trapezoidal rule in mu, as weights in s=mu^2
print('GRID',len(m),m[0],m[-1],'largest gap below 5 GeV',np.diff(m[m<5]).max())
rs=np.array([q[0] for q in RES]); Ar=np.array([9*math.pi*q[0]*q[1]*q[3]/al**2 for q in RES]); Er=np.array([9*math.pi*q[0]*q[2]*q[3]/al**2 for q in RES])     # integral of R ds
M=np.concatenate([m,rs]); A=np.concatenate([R*ds,Ar]); E=np.concatenate([s*ds,Er])
# ---- checks with two known numbers
def Kmu(S):
    b=np.sqrt(1-4*mm**2/S); x=(1-b)/(1+b); return x*x/2*(2-x*x)+(1+x*x)*(1+x)**2*(np.log1p(x)-x+x*x/2)/(x*x)+(1+x)/(1-x)*x*x*np.log(x)
S=M**2; amu=al**2/(3*math.pi**2)*(Kmu(S)*A/S).sum(); eam=al**2/(3*math.pi**2)*(Kmu(S)*E/S).sum(); print('CHECK a_mu hadronic, lowest order: %.1f +- %.1f (all errors added linearly) x 1e-10'%(amu*1e10,eam*1e10))
MZ=91.1876; sel=np.ones(len(M),bool); pv=(A/(S*(1-S/MZ**2))).sum(); print('CHECK delta alpha_had from masses below %.1f GeV: %.5f'%(m[-1],al/(3*math.pi)*pv))
# ---- film
def K(mu,r,t,tau):   # time-averaged two-point function of a free field of mass mu; arrays mu; one r, one t
    pmax=7.5/tau; n=int(60+pmax*(r+abs(t))*2.2+pmax/ .05*0+400); x,w=np.polynomial.legendre.leggauss(n); p=(x+1)/2*pmax; w=w/2*pmax
    om=np.sqrt(p[None]**2+mu[:,None]**2); return ((w*p*p*np.sinc(p*r/math.pi))[None]*np.exp(-1j*om*t-om**2*tau**2)/om).sum(1)/(4*math.pi**2)
out={}
for ct in(.2,.1):
    tau=ct/hc; L=1.5 if ct==.2 else .8; rr=np.linspace(0,L,61); tt=np.linspace(0,L,61); c0=S*A/(4*math.pi**2); k0=K(M,0.,0.,tau).real; C0=(c0*k0).sum(); B=(S*E/(4*math.pi**2)*k0).sum()
    F=np.array([[(c0*K(M,r/hc,t/hc,tau)).sum() for r in rr] for t in tt]); print('FILM c tau %.1f fm: C(0,0) = %.5e GeV^6, bound of the standard deviation at every point, any correlation of the errors: %.2f %%'%(ct,C0,100*B/C0))
    G=np.array([[(S*E/(4*math.pi**2)*abs(K(M,r/hc,t/hc,tau))).sum() for r in rr[::6]] for t in tt[::6]]); print('FILM local bound: largest %.2f %%, median %.2f %% of C(0,0)'%(100*G.max()/C0,100*np.median(G)/C0))
    cum=np.cumsum((c0*k0)[np.argsort(M)])/C0; mu_=np.sort(M); print('FILM masses that carry 5, 50, 95 %% of C(0,0): %s GeV'%[round(float(mu_[np.searchsorted(cum,q)]),2) for q in(.05,.5,.95)],'share above 12 GeV %.1e'%((c0*k0)[M>12].sum()/C0))
    # change when every second point of the compilation is used
    o=np.arange(0,len(m),2); w2=np.zeros(len(o)); w2[1:]+=np.diff(m[o])/2; w2[:-1]+=np.diff(m[o])/2; cc=(m[o]**2*R[o]*2*m[o]*w2/(4*math.pi**2)*K(m[o],0.,0.,tau).real).sum()+(rs**2*Ar/(4*math.pi**2)*K(rs,0.,0.,tau).real).sum(); print('FILM every second point only: C(0,0) changes by %.2f %%'%(100*(cc/C0-1)))
    out[ct]=(rr,tt,F/C0,B/C0)
    for a in range(0,61,3): print('F%d|'%(10*ct),' '.join('%.4f'%v for v in (F[a].real/C0)[::3]))
# ---- space-like distances without averaging, relative to three free massless quarks (R=2): 4/pi^4 d^6
print('RATIO d(fm), measured/free, bound')
for d in(.1,.15,.2,.3,.4,.5,.6,.8,1.,1.2,1.5):
    x=d/hc; k=M*k1(M*x)/(4*math.pi**2*x)*S/(4*math.pi**2); f=2*2/(math.pi**4*x**6); print('RATIO %.2f %.4f %.4f'%(d,(k*A).sum()/f,(k*E).sum()/f))
np.savez('film.npz',m=m,R=R,s=s,rs=rs,F2=out[.2][2],F1=out[.1][2])
import zlib,base64
def dump(n,a): a=np.asarray(a,np.float32); print('ARR',n,'x'.join(map(str,a.shape)),base64.b64encode(zlib.compress(a.tobytes(),9)).decode())
dump('F2re',out[.2][2].real); dump('m',m); dump('R',R); dump('s',s)
tau=.2/hc; k0=K(M,0.,0.,tau).real; w=S*A*k0; w/=w.sum(); print('FILM share of masses below 1.2 GeV: %.3f; share of the J/psi and heavier resonances %.1e'%(w[M<1.2].sum(),w[len(m):].sum()))
dd=np.linspace(.3,1.5,61); q=[]
for d in dd:
    x=d/hc; k=M*k1(M*x)/(4*math.pi**2*x)*S/(4*math.pi**2); f=4/(math.pi**4*x**6); q.append(((k*A).sum()/f,(k*E).sum()/f))
dump('ratio',np.c_[dd,q])

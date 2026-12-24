#!/usr/bin/env python3
"""A posteriori infinite-harmonic receiver and covariance enclosure.
Scalar intervals + longdouble residuals with explicit operation-count bounds.
All solves merely propose binary64 matrices. No external solver used.
See R31/paper/r31.tex for norms and roundoff model."""
from pathlib import Path
import json, math, numpy as np, scipy.linalg as la, mpmath as mp
from scipy.constants import hbar,k
ROOT=Path(__file__).resolve().parents[2]; O=ROOT/'R31/data'; iv=mp.iv; iv.dps=40; I=iv.mpf; Z=iv.mpc
r=json.load(open(O/'R31_orbit_certificate.json')); stab=json.load(open(ROOT/'R27/data/R27_single_carrier_stability.json')); z=np.load(ROOT/'R24/data/R24_model.npz'); L0=z['LE']; G=z['G']; N=48; eye=np.eye(N); ell=2.625e-11; delta=3e-14; M=r['M_H']; Lr=1e-9; w=r['w_rad_s']; D2=r['D2_S']; D1=.001; C1=60e-15; C2=1/(Lr*(2*np.pi*5e9)**2); ke=2*np.pi*1e6; jbar=ell*5e-6/r['ph_Wb']; eps_s=r['sine_Wiener_error_upper']; T=4.2
LD=np.longdouble; CD=np.clongdouble; assert np.finfo(LD).nmant>=63; uld=np.finfo(LD).eps/2
# Norm upper bounds, including all norm arithmetic and conversion inflation.
# The positive sums have <= 2*10^4 terms in every use.
def inflate(x):return float(np.nextafter(float(x)*(1+1e-12)+1e-290,np.inf))
def norm(A):
 A=np.abs(np.asarray(A,dtype=CD)); return inflate(np.sqrt(np.max(np.sum(A,axis=0,dtype=LD))*np.max(np.sum(A,axis=1,dtype=LD))))
def mx(A):return inflate(np.max(np.abs(np.asarray(A,dtype=CD))))
# Longdouble matrix multiplication/addition, <= 96*2 complex products, and
# at most 17 convolution terms per residual. 1e-14 times absolute majorant
# dominates gamma_10000 in this arithmetic. Extra 1e-290 covers underflow.
roundfac=1e-14; assert roundfac>10000*uld/(1-10000*uld)
up=lambda x:float(np.nextafter(float(x.b),np.inf))
lo=lambda x:float(np.nextafter(float(x.a),-np.inf))
L=(L0.astype(LD)+L0.T.astype(LD))/2; II=eye.astype(LD); Lbar=np.block([[L,LD(M)*II],[LD(M)*II,LD(Lr)*II]])/LD(ell)
K=np.asarray(la.inv(np.asarray(Lbar,float)),float); K=(K+K.T)/2
# Factorized inverse norm: (1+M/Lr)^2 max(ell/(ell-delta-M^2/Lr),ell/Lr) <1.2
assert (1+I(M)/I(Lr))**2*max(I(ell)/(I(ell)-I(delta)-I(M)**2/I(Lr)),I(ell)/I(Lr))<I('1.2')
Kerr=inflate(1.2*(norm(Lbar@K.astype(LD)-np.eye(2*N,dtype=LD))+roundfac*(norm(Lbar)*norm(K)+1)))
Kn=norm(K)+Kerr; j_exact=I(ell)*I(5e-6)/I(r['ph_Wb']); jerr=up(abs(j_exact-I(jbar))); assert Kerr<1e-9
S=np.load(O/'R31_refined_orbit.npz')['negative_sine']; S0=80; Sabs=np.array([mx(a) for a in S]); snorm=inflate(sum(Sabs)+eps_s); weights=np.array(stab['intervals'][0]['weights']); W=lambda n:float(weights[n+64]) if abs(n)<=64 else 1.
# Bound all normalized unperturbed blocks for each sideband, from scalar
# center resolvent and ||L-ell I||_2 <= delta.  Negative imaginary sign is adjoint.
# rho is the upper bound on sqrt(p_n/(kT)).
def bounds(xlo,xhi):
 xx=I([xlo,xhi]); d={}; a0=I(ell); d0=I(delta); m=I(M); lr=I(Lr)
 for n in range(-64,65):
  v=(I(n)+xx)*I(w); d1=Z(-v*v*I(C1),-v*I(D1)); d2=Z(-v*v*I(C2),-v*I(D2)); k2=1+lr*d2; num=a0*k2-m*m*d2; den=k2+d1*num; low=abs(den)-d0*abs(d1*k2); assert low>0, (n,xlo,xhi)
  a= (abs(num)+d0*abs(k2))/(a0*low); b=abs(m)/(a0*low); c=abs(lr/k2)/a0+abs(m*d1/k2)*b
  rho=iv.sqrt(1+I(hbar)*abs(v)/(2*I(k)*I(T))); d[n]=(up(a),up(b),up(c),up(rho))
 # Tail (n>=65): real part negative definite. ||Xbar|| <= 1/(ell*Cmin*u^2-||Kbar||).
 # rho <= sqrt(1+c*u); ratio decreases once denominator positive. Bound its
 # supremum at the least |n+x|, and use the pointwise formula for finite residuals.
 def tail(n):
  vlo=(I(abs(n))-max(abs(I(xlo)),abs(I(xhi))))*I(w); vhi=(I(abs(n))+max(abs(I(xlo)),abs(I(xhi))))*I(w)
  v=1/(I(ell)*I(min(C1,C2))*vlo**2-I(Kn)); assert v>0
  rho=iv.sqrt(1+I(hbar)*vhi/(2*I(k)*I(T))); a=up(v);return (a,a,a,up(rho))
 t=tail(65); tg=up(j_exact)*t[0]; assert tg<.08
 get=lambda n:d[n] if abs(n)<=64 else tail(n)
 # l1_w column bound with actual polynomial sine and arbitrary l1 sine error.
 B=max([W(n)*up(j_exact)*d[n][0] for n in d]+[tg]); B=inflate(B)
 col=[]
 for m0 in range(-64-S0,65+S0):
  col.append(inflate(sum(W(m0+int(a))*up(j_exact)*get(m0+int(a))[0]*b for a,b in zip(np.arange(-S0,S0+1),Sabs) if b>1e-290)/W(m0)))
 kap=inflate(max(max(col),tg*sum(Sabs))+B*eps_s); assert kap<1,(kap,xlo,xhi)
 b1=inflate(max([d[n][0]*d[n][3] for n in d]+[t[0]*t[3]])); b2=inflate(max([d[n][1]*d[n][3] for n in d]+[t[1]*t[3]]));return get,kap,B,b1,b2
# Exact LO phasors enclosed by interval sine and cosine, binary64 approximations.
theta=np.load(ROOT/'R30/data/R30_receiver_1kHz.npz')['theta']; ep=np.array([complex(float((iv.cos(I(float(a)))/iv.sqrt(2)).mid),float((-iv.sin(I(float(a)))/iv.sqrt(2)).mid)) for a in theta]); ep_err=max(up(abs(Z(float(p.real),float(p.imag))-(iv.cos(I(float(a)))-Z(0,1)*iv.sin(I(float(a))))/iv.sqrt(2))) for a,p in zip(theta,ep)); assert ep_err<1e-14
# Bath factorization consistent with exact stored damping.
bI=[iv.sqrt(I(D1)),iv.sqrt(I(C2)*I(ke)),iv.sqrt(I(D2)-I(C2)*I(ke))]; b=[float(a.mid) for a in bI]; berr=max(up(abs(a-I(v))) for a,v in zip(bI,b)); bJ,bE,bInt=b; ys=ell*w*bE; ysI=I(ell)*I(w)*bI[1]; yserr=up(abs(ysI-I(ys))); wbe=w*bE; wbeerr=up(abs(I(w)*bI[1]-I(wbe)))
ampI=I(hbar)*I(w)/(2*I(k)*I(T)); amp=float(ampI.mid); amperr=up(abs(ampI-I(amp)))
# Exact p_n/kT from exp in intervals, use limit 1 at zero.
def rho_exact(x,n):
 v=abs((I(n)+I(x))*I(w))*I(hbar)/(2*I(k)*I(T))
 if v==0:return I(1)
 t=iv.exp(2*v); return iv.sqrt(v*(t+1)/(t-1))
# PSD-weighted transfer: x=baseband/carrier; the code treats binary64 x as exact.
# A sample can be certified on a small interval by enlarging residual for detuning.
def run(f,halfwidth=0.):
 x=float(2*np.pi*f/w); dx=float(2*np.pi*halfwidth/w); xl=float(np.nextafter(x-dx,-np.inf)) if dx else x; xh=float(np.nextafter(x+dx,np.inf)) if dx else x
 get,kap,B,g1,g2=bounds(xl,xh); J=8; ns=np.arange(-J,J+1); m=len(ns); A=np.zeros((m*2*N,m*2*N),complex); V=np.zeros((m*2*N,2*N),complex); C=np.r_[np.full(N,C1),np.full(N,C2)]*ell; D=np.r_[np.full(N,D1),np.full(N,D2)]*ell
 for a,n in enumerate(ns):
  sl=slice(a*2*N,(a+1)*2*N); v=(n+x)*w; A[sl,sl]=K+np.diag(-v*v*C-1j*v*D)
  for b0,h0 in enumerate(ns):A[a*2*N:a*2*N+N,b0*2*N:b0*2*N+N]+=np.diag(jbar*S[n-h0+S0]);
  if abs(n)==1:V[a*2*N+N:(a+1)*2*N,:N]=np.diag(-1j*(n+x)*(ep if n==-1 else ep.conj()))
  if n==0:V[sl,N:]=K[:,:N]
 Q=la.solve(A,V,check_finite=False).reshape(m,2*N,2*N); assert np.all(np.isfinite(Q)); out={}; data={}; errs=[]
 for tag,cols in [('y',slice(0,N)),('force',slice(N,2*N))]:
  Q0=Q[:,:,cols]; q1=Q0[:,:N].astype(CD); q2=Q0[:,N:].astype(CD); qn=[norm(a) for a in q1]; q2n=[norm(a) for a in q2]; Qsum=inflate(sum(qn)); sQ=eps_s*Qsum; U1=0.; U2=0.; rw=0.; rr0=None
  for n in range(-J-S0,J+S0+1):
   conv=np.zeros((N,N),dtype=CD); cs=0.
   for ai,h0 in enumerate(ns):
    j0=n-int(h0)+S0
    if 0<=j0<len(S):conv+=S[j0,:,None].astype(CD)*q1[ai]; cs+=Sabs[j0]*qn[ai]
   r1=-LD(jbar)*conv; r2=np.zeros_like(r1); e1=roundfac*abs(jbar)*cs+jerr*cs; e2=0.
   if abs(n)<=J:
    ai=n+J; vv=(LD(n)+LD(x))*LD(w); d1=-LD(ell)*LD(C1)*vv*vv-1j*LD(ell)*LD(D1)*vv; d2=-LD(ell)*LD(C2)*vv*vv-1j*LD(ell)*LD(D2)*vv
    h1=q1[ai]; h2=q2[ai]; K11=K[:N,:N].astype(LD); K12=K[:N,N:].astype(LD); K22=K[N:,N:].astype(LD)
    r1-=K11@h1+K12@h2+d1*h1; r2-=K12.T@h1+K22@h2+d2*h2
    e1+=Kerr*(qn[ai]+q2n[ai])+roundfac*((norm(K11)+abs(d1))*qn[ai]+norm(K12)*q2n[ai]); e2+=Kerr*(qn[ai]+q2n[ai])+roundfac*(norm(K12)*qn[ai]+(norm(K22)+abs(d2))*q2n[ai])
    if tag=='y' and abs(n)==1:
     ff=-1j*(LD(n)+LD(x))*(ep if n==-1 else ep.conj()).astype(CD); r2+=np.diag(ff); e2+=(abs(n+x)*ep_err+roundfac*abs(n+x))
    if tag=='force' and n==0:r1+=K11; r2+=K12.T; e1+=Kerr; e2+=Kerr
    if dx:
     dd=up(I(w)*(I(max(abs(x-xl),abs(xh-x))))); vmax=up(I(w)*(I(abs(n+x))+I(max(abs(x-xl),abs(xh-x))))); e1+=ell*(2*C1*vmax+D1)*dd*qn[ai]; e2+=ell*(2*C2*vmax+D2)*dd*q2n[ai]
     if tag=='y' and abs(n)==1:e2+=max(abs(x-xl),abs(xh-x))
   a,b0,c,rho=get(n); R1=inflate(norm(r1)+e1); R2=inflate(norm(r2)+e2); rw+=W(n)*(a*R1+b0*R2); U1+=rho*(a*R1+b0*R2); U2+=rho*(b0*R1+c*R2)
   if n==0:rr0=(R1,R2)
  e=inflate((rw+B*sQ)/(1-kap)); stiff=inflate(up(j_exact)*(sQ+snorm*e)); E1=inflate(U1+g1*stiff); E2=inflate(U2+g2*stiff)
  # For center signal, local block residual and l1 convolution bound.
  a,b0,c,_=get(0); r1,r2=rr0; E10=inflate(a*(r1+stiff)+b0*r2); E20=inflate(b0*(r1+stiff)+c*r2)
  # Noise coefficient perturbation for horizontal concatenation (triangle over n).
  # Each block of Q*2B has loop bath and LC baths. Use sum norm bound.
  dWave=inflate(2*(bJ*E1+(bE+bInt)*E2)+2*berr*(E1+2*E2+sum(qn)+2*sum(q2n))*100)
  # Compute approximate noise coefficients with exact interval PSD weights at x.
  waves=[]; rounding=0.
  for ai,n in enumerate(ns):
   rhoI=rho_exact(x,int(n)); rho=float(rhoI.mid); re=up(abs(rhoI-I(rho))); ql=Q0[ai,:N].conj().T; qr=Q0[ai,N:].conj().T
   u=np.concatenate([2*bE*qr,2*bInt*qr,2*bJ*ql],axis=1)
   if tag=='y':
    u*=ys
    if abs(n)==1:u[:,:N]-=np.diag(ep if n==1 else ep.conj())
   waves.append(u*rho)
   base=2*(bJ*qn[ai]+(bE+bInt)*q2n[ai]); roundu=1e-13*base+2*berr*(qn[ai]+2*q2n[ai]);
   if tag=='y':roundu=abs(ys)*roundu+yserr*base+1e-13*(abs(ys)*base+1)+ep_err*(abs(n)==1)
   rounding+=rho*roundu+re*norm(u)
  wave=np.concatenate(waves,axis=1)
  if tag=='y':dWave=abs(ys)*dWave+yserr*dWave
  # PSD variation only relevant for interval sample. Bound rho derivative via
  # derivative of v coth v in [0,1] and sqrt Lipschitz <=1/2 for rho>=1.
  if dx:
   drho=up(I(hbar)*I(w)*I(max(abs(x-xl),abs(xh-x)))/(4*I(k)*I(T))); rounding+=drho*sum(norm(a)/1. for a in waves)
  dWave=inflate(dWave+rounding); errs.append(dWave); data[tag]=wave
  out[tag]={'weighted_loop_error_upper':e,'noise_transfer_error_upper_normalized':dWave,'loop_noise_weighted_error_upper':E1,'LC_noise_weighted_error_upper':E2,'central_loop_error_upper':E10,'central_LC_error_upper':E20,'weighted_known_residual_upper':inflate(rw),'proposal_loop_l1_upper':Qsum}
  if tag=='y':
   Hy=wbe*(Q0[J].conj().T@K[:,:N]); H35=Hy@G; q0norm=qn[J]+q2n[J]; dh=inflate(abs(wbe)*(Kn*(E10+E20)+Kerr*q0norm)+wbeerr*Kn*q0norm+1e-13*abs(wbe)*Kn*q0norm); dH35=inflate(dh*norm(G)+1e-13*norm(Hy)*norm(G)); out['H35_absolute_error_upper']=dH35
 # Covariance bounds in dimensionless units kT, and joint normalized covariance.
 Y=data['y']; F=data['force']; Ycov=Y@Y.conj().T+amp*eye; Fcov=F@F.conj().T; cross=Y@F.conj().T; dy,df=errs; yn=norm(Y); fn=norm(F); dyy=inflate(2*yn*dy+dy*dy+amperr+1e-11*yn*yn); dff=inflate(2*fn*df+df*df+1e-11*fn*fn); dyf=inflate(yn*df+fn*dy+dy*df+1e-11*yn*fn); out.update(f_Hz=f,halfwidth_Hz=halfwidth,normalized_x=x,contraction_upper=kap,weighted_gain_upper=B,noise_psd_errors_div_kT={'yy':dyy,'ff':dff,'yf':dyf},noise_norm_bounds={'y':yn,'force':fn},Kbar_error_upper=Kerr)
 # A posteriori information covariance comparison. Certify H35 singular values
 # using SVD proposal residual and orthogonality; use whitened matrix with
 # Cholesky factor Lc, verified residual and inverse norm.
 Lc=la.cholesky(Ycov,lower=True); Li=la.solve_triangular(Lc,eye,lower=True); Lin=norm(Li); lires=inflate(norm(Li.astype(CD)@Lc.astype(CD)-eye)+roundfac*(Lin*norm(Lc)+1)); assert lires<1; lin=inflate(Lin/(1-lires)); covres=inflate(norm(Lc.astype(CD)@Lc.astype(CD).conj().T-Ycov.astype(CD))+roundfac*norm(Lc)**2); tau=inflate(lin**2*(dyy+covres));
 Hwhite=Li@H35; U,sv,Vh=la.svd(Hwhite,full_matrices=False); us=inflate(norm(U.astype(CD).conj().T@U.astype(CD)-np.eye(35))+roundfac*norm(U)**2); vs=inflate(norm(Vh.astype(CD)@Vh.astype(CD).conj().T-np.eye(35))+roundfac*norm(Vh)**2); sr=inflate(norm(Hwhite.astype(CD)-(U.astype(CD)*sv.astype(LD))@Vh.astype(CD))+roundfac*norm(U)*max(sv)*norm(Vh)); smin=float(sv[-1])*math.sqrt(1-us)*math.sqrt(1-vs)-sr; assert smin>0
 wherror=inflate(lin*dH35+lin*lires*norm(H35)+1e-13*Lin*norm(H35)); eta=inflate(wherror/smin); out.update(whitened_rank_margin_lower=smin,whitened_response_relative_error_upper=eta,relative_covariance_error_upper=tau)
 # For ||Delta A|| <= eta*smin(A0), information Loewner bounds relative A0.
 # Gradient ASD uses exact reference pseudoinverse up to a posteriori residual.
 P=la.pinv(Hwhite); # reference inverse formula (full rank)
 # Instead certify nominal projected covariance via Gram inverse perturbation.
 J0=Hwhite.conj().T@Hwhite; invJ=la.inv(J0); invJ=(invJ+invJ.conj().T)/2; gramerr=inflate(1e-12*norm(Hwhite)**2); jr=inflate(norm(J0.astype(CD)@invJ.astype(CD)-np.eye(35))+roundfac*(norm(J0)*norm(invJ)+1)+gramerr*norm(invJ)); inv_err=inflate(norm(invJ)*jr/(1-jr)); assert jr<1
 grad=invJ[:5,:5]; evals,U5=la.eigh(grad); # Rayleigh/residual bound via full orthogonal eigenproposal
 eres=inflate(norm(grad.astype(CD)-(U5.astype(CD)*evals.astype(LD))@U5.astype(CD).conj().T)+roundfac*norm(U5)**2*max(abs(evals))); orth=inflate(norm(U5.astype(CD).conj().T@U5.astype(CD)-np.eye(5))+roundfac*norm(U5)**2); nomlo=max(0.,float(evals[-1])*(1-orth)-eres-inv_err); nomhi=float(evals[-1])*(1+orth)+eres+inv_err; scale=math.sqrt(k*T)*1e15/.126; nom=float(scale*math.sqrt(evals[-1])); out['nominal_gradient_ASD_fT']=nom
 if eta<1 and tau<1:
  out['gradient_ASD_interval_fT']=[float(np.nextafter(scale*math.sqrt(nomlo*(1-tau))/(1+eta)*(1-1e-11),-np.inf)),float(np.nextafter(scale*math.sqrt(nomhi*(1+tau))/(1-eta)*(1+1e-11),np.inf))]
 else:out['gradient_ASD_interval_fT']=None
 np.savez_compressed(O/f'R31_receiver_{int(f)}Hz_{int(halfwidth)}span.npz',Q=Q,H35=H35,Y=Y,F=F,Ycov=Ycov,Fcov=Fcov,cross=cross,theta=theta,normalized_x=x)
 print(json.dumps(out),flush=True);return out
if __name__=='__main__':
 results=[run(f) for f in [0.,1e3,1e5,1e6]]
 (O/'R31_receiver_certificate.json').write_text(json.dumps({'scope':'infinite-sideband classical linearization, declared equilibrium Ohmic baths, fixed LO, exact archived geometry model; no nonlinear quantum or real sensor claim','results':results},indent=2)+'\n')

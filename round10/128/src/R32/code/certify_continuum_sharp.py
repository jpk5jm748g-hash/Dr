#!/usr/bin/env python3
"""Polynomial adjoint certificates on a covering of the full R31 band.
Uses R31 scalar intervals and arithmetic contract. No external solver.
Each saved Q coefficient is a proposal; coefficient residuals, including outside
J, are checked. All constants and error sums are bounded by the stated contract.
"""
import sys, json, math, time
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.constants import hbar,k
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT/'R31/code'))
import certify_receiver as r
from certify_receiver import (I,Z,iv,up,lo,LD,CD,norm,inflate,mx,roundfac,ell,w,N,K,Kerr,Kn,G,S,S0,Sabs,eps_s,jbar,j_exact,jerr,W,snorm,C1,C2,D1,D2,ep,ep_err,bE,bJ,bInt,berr,ys,yserr,wbe,wbeerr,amp,ampI,amperr,T,eye)
O=ROOT/'R32/data'; J=8; ns=np.arange(-J,J+1); m=len(ns); n2=2*N; dim=m*n2; degree=8; segments=8; cells=128
# This encloses true normalized frequency 2*pi*f/w for f in [0,1 MHz].
XMAX=up(2*iv.pi*I(1e6)/I(w)); scale=math.sqrt(k*T)*1e15/.126
C=np.r_[np.full(N,C1),np.full(N,C2)];D=np.r_[np.full(N,D1),np.full(N,D2)]
# A spectral upper bound using the smaller Gram. Dot product allowance for
# <=2448 complex summands, plus norm/underflow inflation.
def spec(A):
 A=np.asarray(A); B=A@A.conj().T if A.shape[0]<=A.shape[1] else A.conj().T@A
 # Gram product |error| <= 2e-11 |A||A|^T or transpose counterpart.
 return inflate(math.sqrt(norm(B)+2e-11*norm(A)**2))

def polynomial(c,h):
 A=np.zeros((dim,dim),complex); V=np.zeros((dim,n2),complex); V1=np.zeros_like(V); Dlin=np.empty((m,n2),complex); Dquad=np.empty_like(Dlin)
 for a,n in enumerate(ns):
  s=slice(a*n2,(a+1)*n2); v=(n+c)*w; dv=h*w
  A[s,s]=K+np.diag(ell*(-C*v*v-1j*D*v)); Dlin[a]=ell*(-2*C*v*dv-1j*D*dv); Dquad[a]=-ell*C*dv*dv
  for b,nn in enumerate(ns):A[a*n2:a*n2+N,b*n2:b*n2+N]+=np.diag(jbar*S[n-nn+S0])
  if abs(n)==1:
   p=ep if n==-1 else ep.conj(); V[a*n2+N:(a+1)*n2,:N]=np.diag(-1j*(n+c)*p);V1[a*n2+N:(a+1)*n2,:N]=np.diag(-1j*h*p)
  if n==0:V[s,N:]=K[:,:N]
 lu=la.lu_factor(A,check_finite=False);Q=[]
 for l in range(degree+1):
  b=V.copy() if l==0 else V1.copy() if l==1 else np.zeros_like(V)
  if l>=1:b-= (Dlin[:,:,None]*Q[-1]).reshape(dim,n2)
  if l>=2:b-= (Dquad[:,:,None]*Q[-2]).reshape(dim,n2)
  Q.append(la.lu_solve(lu,b,check_finite=False).reshape(m,n2,n2))
 return np.array(Q)

def certify_poly(Q,c,h):
 get,kap,B,g1,g2=r.bounds(lo(I(c)-I(h)),up(I(c)+I(h))); results={}; H=None; base={}; K11=K[:N,:N].astype(LD);K12=K[:N,N:].astype(LD);K22=K[N:,N:].astype(LD); VMAX=np.zeros((m,2,3),dtype=CD)
 for ai,n in enumerate(ns):
  v=(LD(n)+LD(c))*LD(w);d=LD(h)*LD(w)
  for a,(cap,dam) in enumerate([(C1,D1),(C2,D2)]):VMAX[ai,a]=[-LD(ell)*LD(cap)*v*v-1j*LD(ell)*LD(dam)*v,-2*LD(ell)*LD(cap)*v*d-1j*LD(ell)*LD(dam)*d,-LD(ell)*LD(cap)*d*d]
 for tag,cols in [('y',slice(0,N)),('force',slice(N,n2))]:
  P=Q[:,:,:,cols]; q1=P[:,:,:N,:].astype(CD);q2=P[:,:,N:,:].astype(CD); qn=np.array([[norm(a) for a in l] for l in q1]); q2n=np.array([[norm(a) for a in l] for l in q2]); Qsum=inflate(qn.sum());Q2sum=inflate(q2n.sum()); U1=U2=rw=0.; rr0=np.zeros(2); residual_by_degree=[]
  for l in range(degree+3):
   l_rw=0.
   for n in (range(-J-S0,J+S0+1) if l<=degree else ns):
    conv=np.zeros((N,N),dtype=CD);cs=0.;r2=np.zeros_like(conv);e1=e2=0.
    if l<=degree:
     for ai,h0 in enumerate(ns):
      j0=n-int(h0)+S0
      if 0<=j0<len(S):conv+=S[j0,:,None].astype(CD)*q1[l,ai];cs+=Sabs[j0]*qn[l,ai]
    r1=-LD(jbar)*conv;e1+=roundfac*abs(jbar)*cs+jerr*cs
    if abs(n)<=J:
     ai=n+J
     if l<=degree:
      u=q1[l,ai];v=q2[l,ai];r1-=K11@u+K12@v;r2-=K12.T@u+K22@v
      e1+=Kerr*(qn[l,ai]+q2n[l,ai])+roundfac*(norm(K11)*qn[l,ai]+norm(K12)*q2n[l,ai]);e2+=Kerr*(qn[l,ai]+q2n[l,ai])+roundfac*(norm(K12)*qn[l,ai]+norm(K22)*q2n[l,ai])
     for j in range(3):
      if 0<=l-j<=degree:
       a,b=VMAX[ai,:,j];r1-=a*q1[l-j,ai];r2-=b*q2[l-j,ai];e1+=roundfac*abs(a)*qn[l-j,ai];e2+=roundfac*abs(b)*q2n[l-j,ai]
     if tag=='y' and abs(n)==1 and l<=1:
      s=LD(n)+LD(c) if l==0 else LD(h);r2+=np.diag(-1j*s*(ep if n==-1 else ep.conj()).astype(CD));e2+=abs(s)*(ep_err+roundfac)
     if tag=='force' and n==0 and l==0:r1+=K11;r2+=K12.T;e1+=Kerr;e2+=Kerr
    a,b,d,rho=get(int(n));R1=inflate(norm(r1)+e1);R2=inflate(norm(r2)+e2);v1=a*R1+b*R2;v2=b*R1+d*R2;rw+=W(n)*v1;l_rw+=W(n)*v1;U1+=rho*v1;U2+=rho*v2
    if n==0:rr0+=[R1,R2]
   residual_by_degree.append(inflate(l_rw))
  sQ=inflate(eps_s*Qsum);E=inflate((rw+B*sQ)/(1-kap));stiff=inflate(up(j_exact)*(sQ+snorm*E));E1=inflate(U1+g1*stiff);E2=inflate(U2+g2*stiff);a,b,d,_=get(0);E10=inflate(a*(rr0[0]+stiff)+b*rr0[1]);E20=inflate(b*(rr0[0]+stiff)+d*rr0[1]);dWave=inflate(2*((bJ+berr)*E1+(bE+bInt+2*berr)*E2))
  # Exact finite unweighted bath-row polynomial with direct LO coefficient.
  wave=[]; unweighted_error=0.
  for l in range(degree+1):
   parts=[]
   for ai,n in enumerate(ns):
    u=P[l,ai,:N].conj().T;v=P[l,ai,N:].conj().T;Bmat=np.concatenate([2*bE*v,2*bInt*v,2*bJ*u],axis=1)
    bound=2*(bJ*qn[l,ai]+(bE+bInt)*q2n[l,ai]);err=2*berr*(qn[l,ai]+2*q2n[l,ai])+1e-13*bound
    if tag=='y':
     Bmat*=ys;err=(abs(ys)+yserr)*err+yserr*bound+1e-13*abs(ys)*bound
     if l==0 and abs(n)==1:Bmat[:,:N]-=np.diag(ep if n==1 else ep.conj());err+=ep_err+1e-13*(1+abs(ys)*bound)
    parts.append(Bmat);unweighted_error+=get(int(n))[3]*err
   wave.append(np.concatenate(parts,axis=1))
  if tag=='y':dWave=inflate((abs(ys)+yserr)*dWave)
  dWave=inflate(dWave+unweighted_error)
  if tag=='y':
   H=np.array([wbe*(q[J].conj().T@K[:,:N])@G for q in P]); central=inflate(sum(qn[:,J])+sum(q2n[:,J]));dH=inflate(((abs(wbe)+wbeerr)*(Kn*(E10+E20)+Kerr*central)+wbeerr*Kn*central+1e-12*abs(wbe)*Kn*central)*norm(G))
  base[tag]=np.array(wave);results[tag]={'weighted_loop_error_upper':E,'noise_transfer_error_upper':dWave,'central_loop_error_upper':E10,'central_LC_error_upper':E20,'residual_by_degree':residual_by_degree,'weighted_known_residual_upper':inflate(rw),'proposal_loop_l1_upper':Qsum}
 results.update(contraction_upper=kap,H35_absolute_error_upper=dH,normalized_center=c,normalized_halfwidth=h)
 return results,H,base

def evaluate(co,t):
 v=co[-1].copy()
 for a in co[-2::-1]:v=v*t+a
 return v

def shift_bound(ns,t,dt):
 # Polynomial variation around t by the mean value inequality.
 b=min(1.,abs(t)+dt); return inflate(dt*sum(i*ns[i]*b**(i-1) for i in range(1,len(ns))))

def microcells(result,H,base,c,h):
 # All coefficient norms and evaluation roundoff budgets are upper bounded.
 Hn=[spec(a) for a in H]; Bn={tag:[spec(a) for a in co] for tag,co in base.items()}; rho_max=max(up(iv.sqrt(1+I(hbar)*I(w)*(I(abs(int(n)))+abs(I(c))+I(h))/(2*I(k)*I(T)))) for n in ns)
 deriv=up(I(hbar)*I(w)/(4*I(k)*I(T))); rows=[]; dt=1/cells
 for ix in range(cells):
  t=-1+(2*ix+1)/cells; x=c+h*t; xerr=up(abs(I(x)-(I(c)+I(h)*I(t))));rho=[];rerr=0.
  for n in ns:
   ri=r.rho_exact(x,int(n));v=float(ri.mid);rho.append(v);rerr=max(rerr,up(abs(ri-I(v))))
  rdelta=inflate(rerr+deriv*(h*dt+xerr)); weights=np.repeat(rho,3*N)
  H0=evaluate(H,t);dh=inflate(result['H35_absolute_error_upper']+shift_bound(Hn,t,dt)+1e-12*sum(Hn)); maps={};errors={}
  for tag,co in base.items():
   W0=evaluate(co,t);maps[tag]=W0*weights[None,:];bn=Bn[tag];errors[tag]=inflate(result[tag]['noise_transfer_error_upper']+rho_max*shift_bound(bn,t,dt)+rdelta*sum(bn)+1e-12*rho_max*sum(bn))
  Y,F=maps['y'],maps['force']; dy,df=errors['y'],errors['force'];yn,fn=spec(Y),spec(F); Ycov=Y@Y.conj().T+amp*eye
  dyy=inflate(2*yn*dy+dy*dy+amperr+2e-11*norm(Y)**2);dff=inflate(2*fn*df+df*df+2e-11*norm(F)**2);dyf=inflate(yn*df+fn*dy+dy*df+2e-11*norm(Y)*norm(F))
  Lc=la.cholesky(Ycov,lower=True);Li=la.solve_triangular(Lc,eye,lower=True);Lin=norm(Li);lires=inflate(norm(Li.astype(CD)@Lc.astype(CD)-eye)+roundfac*(Lin*norm(Lc)+1));assert lires<1;lin=inflate(Lin/(1-lires));covres=inflate(norm(Lc.astype(CD)@Lc.astype(CD).conj().T-Ycov.astype(CD))+roundfac*norm(Lc)**2);tau=inflate(lin**2*(dyy+covres))
  A=Li@H0;U,sv,Vh=la.svd(A,full_matrices=False);us=inflate(norm(U.astype(CD).conj().T@U.astype(CD)-np.eye(35))+roundfac*norm(U)**2);vs=inflate(norm(Vh.astype(CD)@Vh.astype(CD).conj().T-np.eye(35))+roundfac*norm(Vh)**2);sr=inflate(norm(A.astype(CD)-(U.astype(CD)*sv.astype(LD))@Vh.astype(CD))+roundfac*norm(U)*max(sv)*norm(Vh));smin=float(sv[-1])*math.sqrt(1-us)*math.sqrt(1-vs)-sr;assert smin>0
  eta0=inflate((lin*dh+lin*lires*norm(H0)+1e-13*Lin*norm(H0))/smin)
  # Relative response perturbation in the right singular basis. B is an
  # arbitrary binary64 proposal; its invertibility follows from A B full rank.
  Bmat=Vh.conj().T/sv[None,:];Bnrm=spec(Bmat); bnorm=norm(Bmat)
  abres=inflate(norm(A.astype(CD)@Bmat.astype(CD)-U.astype(CD))+roundfac*(norm(A)*bnorm+norm(U)))
  abmin=math.sqrt(1-us)-abres-1e-12;assert abmin>0
  Cn=[inflate(spec((Li@a)@Bmat)+2e-12*Lin*norm(a)*bnorm) for a in H]
  err_model=inflate(result['H35_absolute_error_upper']+1e-12*sum(Hn))
  errel=inflate(lin*err_model*Bnrm+lin*lires*sum(Hn)*Bnrm+shift_bound(Cn,t,dt)+1e-12*Lin*norm(H0)*bnorm)
  eta1=inflate(errel/abmin);eta=min(eta0,eta1)
  J0=A.conj().T@A; invJ=la.inv(J0);invJ=(invJ+invJ.conj().T)/2; gramerr=inflate(1e-12*norm(A)**2);jr=inflate(norm(J0.astype(CD)@invJ.astype(CD)-np.eye(35))+roundfac*(norm(J0)*norm(invJ)+1)+gramerr*norm(invJ));assert jr<1;inv_err=inflate(norm(invJ)*jr/(1-jr));grad=invJ[:5,:5];ev,U5=la.eigh(grad);eres=inflate(norm(grad.astype(CD)-(U5.astype(CD)*ev.astype(LD))@U5.astype(CD).conj().T)+roundfac*norm(U5)**2*max(abs(ev)));orth=inflate(norm(U5.astype(CD).conj().T@U5.astype(CD)-np.eye(5))+roundfac*norm(U5)**2);nomlo=max(0.,float(ev[-1])*(1-orth)-eres-inv_err);nomhi=float(ev[-1])*(1+orth)+eres+inv_err
  if eta<1 and tau<1: asd=[float(np.nextafter(scale*math.sqrt(nomlo*(1-tau))/(1+eta)*(1-1e-11),-np.inf)),float(np.nextafter(scale*math.sqrt(nomhi*(1+tau))/(1-eta)*(1+1e-11),np.inf))]
  else:asd=None
  rows.append({'cell':ix,'t_lo':t-dt,'t_hi':t+dt,'f_lo_Hz':(c+h*(t-dt))*w/(2*np.pi),'f_hi_Hz':(c+h*(t+dt))*w/(2*np.pi),'nominal_ASD':scale*math.sqrt(ev[-1]),'ASD_interval':asd,'eta':eta,'eta_unpreconditioned':eta0,'eta_relative':eta1,'tau':tau,'whitened_rank_margin_lower':smin*(1-eta),'PSD_error_div_kT':[dyy,dff,dyf],'noise_norm_upper':[yn+dy,fn+df]})
 return rows

def main():
 chosen=range(segments) if len(sys.argv)==1 else [int(i) for i in sys.argv[1:]]
 for j in chosen:
  start=time.time();z=np.load(O/f'polynomial_{j:02d}.npz');Q=z['Q'];c=float(z['center']);h=float(z['halfwidth']);res=json.load(open(O/f'band_segment_{j:02d}.json'))
  # The exact same finite coefficient formulas as certify_poly; the archived
  # certified residual already covers all coefficient and bath-factor errors.
  base={}
  for tag,cols in [('y',slice(0,N)),('force',slice(N,n2))]:
   P=Q[:,:,:,cols];wave=[]
   for l in range(degree+1):
    parts=[]
    for ai,n in enumerate(ns):
     u=P[l,ai,:N].conj().T;v=P[l,ai,N:].conj().T;Bmat=np.concatenate([2*bE*v,2*bInt*v,2*bJ*u],axis=1)
     if tag=='y':
      Bmat*=ys
      if l==0 and abs(n)==1:Bmat[:,:N]-=np.diag(ep if n==1 else ep.conj())
     parts.append(Bmat)
    wave.append(np.concatenate(parts,axis=1))
   base[tag]=np.array(wave)
   if tag=='y':H=np.array([wbe*(q[J].conj().T@K[:,:N])@G for q in P])
  rows=microcells(res,H,base,c,h);res['cells']=rows;res['elapsed_sharp_s']=time.time()-start
  (O/f'band_sharp_{j:02d}.json').write_text(json.dumps(res,indent=2)+'\n');print('segment',j,'bad',sum(a['ASD_interval'] is None for a in rows),'eta',max(a['eta'] for a in rows),'tau',max(a['tau'] for a in rows),'time',res['elapsed_sharp_s'],flush=True)
if __name__=='__main__':main()

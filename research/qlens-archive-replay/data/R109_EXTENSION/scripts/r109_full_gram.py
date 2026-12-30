#!/usr/bin/env python3
"""Full finite Fourier source-defect audit, including all residual frequencies.
Explicit conservative floating-point bounds, not formal hardware certification.
Frozen source samples define exact DFT coefficients; R108 output is not modified.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='3';os.environ['OMP_NUM_THREADS']='3'
import numpy as np
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from pathlib import Path
import math,json,sys,time
from scipy import special
ROOT=Path(__file__).resolve().parents[2];O=ROOT/'R109_EXTENSION/results';S=ROOT/'R108_EXTENSION/results'
def atan_iv(x,N=170):
 s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(N)),F(0));t=(-1)**N*x**(2*N+1)/F(2*N+1);return min(s,s+t),max(s,s+t)
l,h=atan_iv(F(1,5));u,v=atan_iv(F(1,239));pl,pu=16*l-4*v,16*h-4*u
with localcontext() as c:c.prec=200;PD=D(pl.numerator)/D(pl.denominator)
assert max(abs(F(PD)-pl),abs(F(PD)-pu))<F(1,10**198)
pi=float(PD);assert max(abs(F(pi)-pl),abs(F(pi)-pu))<F(2,10**16)
# Explicit trigonometric evaluation. Range reduction and Taylor, no libm trig dependency.
def cis(x):
 x=np.asarray(x,float);assert np.max(abs(x),initial=0)<1e6
 y=x-2*pi*np.rint(x/(2*pi));assert np.max(abs(y),initial=0)<3.2
 y2=y*y;c=np.ones_like(y);s=y.copy();tc=c.copy();ts=s.copy()
 for j in range(1,24):tc*=(-y2)/((2*j-1)*(2*j));ts*=(-y2)/((2*j)*(2*j+1));c+=tc;s+=ts
 return c+1j*s

def sinc(x):
 x=np.asarray(x,float);m=abs(x)<=1;out=np.empty_like(x);y=x[m]**2;t=np.ones_like(y);w=t.copy()
 for j in range(1,18):t*=(-y)/((2*j)*(2*j+1));w+=t
 out[m]=w;out[~m]=cis(x[~m]).imag/x[~m];return out
# Each radix-2 stage has relative l2 error <3e-12; mixed-radix 3 stage <1e-11.
REV={};TW={}
def fft_axis(a,axis,inv=False):
 x=np.moveaxis(a,axis,-1);n=x.shape[-1];sg=1 if inv else -1
 if n&(n-1):
  assert n%3==0 and (n//3)&(n//3-1)==0
  m=n//3;f=[fft_axis(x[...,r::3],-1,inv) for r in range(3)];out=np.empty_like(x,dtype=complex)
  for j in range(3):
   k=np.arange(j*m,(j+1)*m);out[...,j*m:(j+1)*m]=f[0]+f[1]*cis(sg*2*pi*k/n)+f[2]*cis(sg*4*pi*k/n)
  return np.moveaxis(out,-1,axis)
 if n not in REV:
  z=np.arange(n);r=np.zeros(n,dtype=int)
  for _ in range(n.bit_length()-1):r=2*r+(z&1);z>>=1
  REV[n]=r
 x=np.ascontiguousarray(x[...,REV[n]],dtype=complex);sh=x.shape;m=2
 while m<=n:
  if (m,sg) not in TW:TW[m,sg]=cis(sg*2*pi*np.arange(m//2)/m)
  b=x.reshape(sh[:-1]+(n//m,m));u=b[...,:m//2].copy();t=b[...,m//2:]*TW[m,sg];b[...,:m//2]=u+t;b[...,m//2:]=u-t;m*=2
 return np.moveaxis(x,-1,axis)
def fft(a,axes,inv=False):
 for i in axes:a=fft_axis(a,i,inv)
 return a

def norm(x):return float(np.sqrt(np.sum(x.real*x.real+x.imag*x.imag,dtype=np.float64)))
# 200 digits: for v<22500, sum absolute Bessel-series terms <=exp(300)<1e131.
# Relative error per term <1e-193, total error <1e-58 before truncation.
def decmom(v):
 with localcontext() as c:
  c.prec=200;assert 0<=v<D(22500);t=D(1);s1=D(1)/2;s2=D(1)/3
  for j in range(1,601):
   t=-(t*v)/(j*j);s1+=t/(j+2);s2+=t/(j+3)
   if abs(t)<D('1e-48') and v<D((j+1)**2)/2:break
  else:raise RuntimeError('moment truncation did not close')
  return float(s1),float(s2)

def radial(nx,ny,a,T,ox=F(0),oy=F(0)):
 den=math.lcm(ox.denominator,oy.denominator);xx=np.asarray(nx,dtype=object)*den+int(ox*den);yy=np.asarray(ny,dtype=object)*den+int(oy*den)
 sq=xx[:,None]**2+yy[None,:]**2;uniq,inv=np.unique(sq,return_inverse=True)
 with localcontext() as c:
  c.prec=200;co=(PD*D(a.numerator)*D(T.denominator)/(D(a.denominator)*D(T.numerator)*D(den)))**2
  vals=np.array([decmom(co*D(int(q))) for q in uniq])
 out=vals[inv].reshape(sq.shape+(2,));print('radial moment pairs',len(uniq),flush=True)
 # independent non-certified recurrence crosscheck
 s=2*pi*float(a/T)*np.sqrt((np.asarray(nx,float)[:,None]+float(ox))**2+(np.asarray(ny,float)[None,:]+float(oy))**2);z=s!=0;q=s[z];r1=np.full(s.shape,.5);r2=np.full(s.shape,1/3)
 j1=special.jv(1,q);j2=special.jv(2,q);j3=special.jv(3,q);r1[z]=2*(j1/q-2*j2/q**2);r2[z]=2*(j1/q-4*j2/q**2+8*j3/q**3)
 assert max(np.max(abs(r1-out[...,0])),np.max(abs(r2-out[...,1])))<1e-9
 return out[...,0],out[...,1]

def radial_apply(B,R):
 N=B.shape[1];P=1<<(2*N-2).bit_length();off=np.arange(-N+1,N);K=np.zeros((P,P),complex);K[np.ix_(off%P,off%P)]=R;KF=fft(K,(0,1));out=np.empty_like(B)
 for i in range(0,B.shape[-1],8):
  tmp=np.zeros((3,P,P,min(8,B.shape[-1]-i)),complex);tmp[:,:N,:N]=B[...,i:i+8];tmp=fft(tmp,(1,2));tmp*=KF[None,:,:,None];tmp=fft(tmp,(1,2),True)/(P*P);out[...,i:i+8]=tmp[:,:N,:N]
 return out,P

def run(name,improve=False):
 start=time.monotonic();opt=name.startswith('OPT');file=S/(name+('.npz' if opt else '_grid.npz'))
 if opt:
  with np.load(file) as d:
   N=int(d['N']);j=d['j'];nplus=round(.0202/780e-9);delta=F(str(float(d['delta'])));grid=np.zeros((3,N,N,len(j)),complex);grid[:,d['mask_i'],d['mask_j'],:]=d['polarization_band_coefficients']
  a,L,T,beta,alpha=map(F,['.0005','.01','.0202','.0000545721575','0']);k=2*pi/780e-9;axes=(1,2);vmax=108526;em=.004
 else:
  with np.load(file) as d:
   N=int(d['shape'][0]);par=json.loads(str(d['params_json']));u=d['field_envelope'];idx=d['mask_flat_index'];j=np.arange(-N//2,N//2)
  a,L,T,beta,delta,alpha=[F(str(par[q])) for q in ('a','L','T','beta','delta','alpha')];k=2*pi*30e9/299792458;axes=(1,2,3);vmax=18;em=2e-5
  sys.path.insert(0,str(ROOT/'R108_EXTENSION/scripts'));from r108_rf_subcell import Subcell
  g=Subcell(N,par['corner']);assert np.array_equal(np.ravel_multi_index(g.ind,g.shape),idx)
  pp=u*g.chi[None,:];np.savez_compressed(O/(name+'_FROZEN_POLARIZATION.npz'),polarization_samples=pp,mask_flat_index=idx,shape=[N]*3)
  grid=np.zeros((3,N**3),complex);grid[:,idx]=pp;grid=grid.reshape(3,N,N,N);del g,pp,u
 p0=norm(grid)/(N**(len(axes)/2));p=fft(grid,axes)/(N**len(axes));del grid
 p=np.fft.fftshift(p,axes=axes);n=np.arange(-N//2,N//2);ph=cis(-2*pi*n*(-.5+.5/N));p*=ph[None,:,None,None]*ph[None,None,:,None]
 if not opt:p*=ph[None,None,None,:]
 pn=norm(p);assert abs(pn-p0)<1e-8*max(p0,1e-300);ep=2e-10*p0
 qx=2*pi*(n+.5)/float(T);qz=k+2*pi*(j-nplus)/float(T) if opt else 2*pi*(j+.5)/float(T);Q=np.ix_(qx,qx,qz);q=np.sqrt(sum(x*x for x in Q));Rcut=float(T)/2
 def I(t):x=t*Rcut/2;return Rcut*cis(x)*sinc(x)
 h=(I(k+q)-I(k-q))/(2j*q);dot=sum(Q[i]*p[i] for i in range(3));t=np.empty_like(p)
 for i in range(3):t[i]=h*(k*k*p[i]-Q[i]*dot)
 del q,dot;tn=norm(t);et=vmax*ep+em*pn
 if not improve:del h
 off=np.arange(-N+1,N);R1,R2=radial(off,off,a,T);ox=F(1,2) if opt else F(1,2)-F(30_000_000_000,299792458)*T*alpha
 Ri1,Ri2=radial(n,n,a,T,ox,F(1,2))
 Z=sinc(pi*(j[:,None]-j[None,:])*float(L/T));zi=sinc(pi*(j-nplus)*float(L/T)) if opt else sinc((qz-k*math.sqrt(1-float(alpha)**2))*float(L)/2)
 def gram(A,B,R):
  U,P=radial_apply(B,R);V=U@Z;return np.vdot(A,V),P
 if improve:
  U1,P=radial_apply(t,R1);U1=U1@Z;U2,P=radial_apply(t,R2);U2=U2@Z;pt=np.vdot(p,U1);tt=np.vdot(t,U2)
 else:pt,P=gram(p,t,R1);tt,P=gram(t,t,R2)
 pi1=np.vdot(p[1],Ri1[:,:,None]*zi[None,None,:]);ti2=np.vdot(t[1],Ri2[:,:,None]*zi[None,None,:])
 f=pi*float(a*a*L/T**3);c=-float(beta)/(1+1j*float(delta));d2=pn**2+f*(-2*(c*(pt+pi1)).real+abs(c)**2*(tt.real+2*ti2.real+1/3))
 # Conservative absolute error bounds: norm of R<=T²/(pi a²), norm Z<=T/L.
 # Explicit FFT error <1e-10; convolution error <=2e-9 P² + N²*1e-14.
 rc=float(T*T/(a*a))/3.14;zc=float(T/L);er=2e-9*P*P+N*N*1e-14;ez=2e-8*len(j);eg=(zc+ez)*er+ez*rc+1e-8*(rc+er)*(zc+ez);ei=4e-8*math.sqrt(N*N*len(j))
 scale=pn**2+f*(2*abs(c)*(abs(pt)+abs(pi1))+abs(c)**2*(abs(tt)+2*abs(ti2)+1/3));err=1.01*(1e-8*scale+f*(2*abs(c)*(eg*pn*tn+ei*pn)+abs(c)**2*(eg*tn**2+2*ei*tn)))+1e-300;de=1.01*(ep+abs(c)*et)
 dlo=max(0.,math.sqrt(max(0.,d2-err))-de);dhi=math.sqrt(max(0.,d2+err))+de
 zterm=np.vdot(p,p@Z).real;leak=pn**2-float(L/T)*zterm;ze=1.01*(1e-8*(pn**2+abs(float(L/T)*zterm))+float(L/T)*ez*pn**2);zlo=max(0.,math.sqrt(max(0.,leak-ze))-ep)
 fac=vmax/math.sqrt(f)*(1 if opt else math.sqrt(2));cert=fac*dhi
 result=dict(name=name,scope='full finite-source Gram enclosure under stated arithmetic model; no angular projection or physical acceptance',N=N,Nz=len(j),cube_volume_fraction=f,polarization_norm_avg=pn,scattered_norm_avg=tn,source_defect_squared_diagnostic=d2,squared_norm_absolute_error_bound=err,coefficient_reconstruction_error_bound=de,source_defect_norm_avg_lower=dlo*.999999,source_defect_norm_avg_upper=dhi*1.000001,axial_leakage_norm_avg_lower=zlo*.999999,residual_sufficient_upper=cert*1.000001,required_source_defect_norm_avg_for_RF_13uV=(13e-6/fac if not opt else None),RF_target_13uV_pass=(cert<13e-6 if not opt else None),elapsed_s=time.monotonic()-start,radial_gram_error=er,axial_gram_error=ez,gram_dot_error_factor=eg,matvec_coefficient_error_factor=em,model='IEEE binary64 round to nearest, Decimal 200-digit round to nearest; no formal hardware validation')
 assert dhi>=dlo>=0 and dhi>=zlo
 (O/(name+'_FULL_GRAM.json')).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
 if improve:
  # Exact second source = finite Fourier projection of chi*incident, same original material.
  p2=np.zeros_like(p);p2[1]=c*f*Ri1[:,:,None]*zi[None,None,:];p2n=norm(p2);ep2=abs(c)*f*ei+1e-12*p2n
  dot=sum(Q[i]*p2[i] for i in range(3));t2=np.empty_like(t)
  for i in range(3):t2[i]=h*(k*k*p2[i]-Q[i]*dot)
  del dot,h; t2n=norm(t2);et2=vmax*ep2+em*p2n
  U12,P=radial_apply(t2,R1);U12=U12@Z;U22,P=radial_apply(t2,R2);U22=U22@Z
  Pmat=np.array([[np.vdot(p,p),np.vdot(p,p2)],[np.vdot(p2,p),np.vdot(p2,p2)]])
  PT=np.array([[pt,np.vdot(p,U12)],[np.vdot(p2,U1),np.vdot(p2,U12)]])
  TT=np.array([[tt,np.vdot(t,U22)],[np.vdot(t2,U2),np.vdot(t2,U22)]])
  PI=np.array([pi1,np.vdot(p2[1],Ri1[:,:,None]*zi[None,None,:])]);TI=np.array([ti2,np.vdot(t2[1],Ri2[:,:,None]*zi[None,None,:])])
  G=Pmat-f*(c*PT+np.conj(c)*PT.conj().T)+f*abs(c)**2*TT;G=(G+G.conj().T)/2
  b=f*(c*PI-abs(c)**2*TI);C=f*abs(c)**2/3
  assert np.min(np.linalg.eigvalsh(G))>0
  w=np.linalg.solve(G,b);a0=np.abs(w);pp=a0@[pn,p2n];ttn=a0@[tn,t2n]
  val=float((np.vdot(w,G@w)-2*np.vdot(w,b)+C).real)
  # The frozen weights define the trial; no accuracy claim for computed minimizer.
  # Triangle bounds on all contractions and exact-vs-computed source coefficients.
  es=1.01*(1e-8*(pp**2+f*(2*abs(c)*(rc*zc*pp*ttn+math.sqrt(N*N*len(j))*pp)+abs(c)**2*(rc*zc*ttn**2+2*math.sqrt(N*N*len(j))*ttn+1/3)))+f*(2*abs(c)*(eg*pp*ttn+ei*pp)+abs(c)**2*(eg*ttn**2+2*ei*ttn)))+1e-300
  ed=1.01*(a0@[ep,ep2]+abs(c)*(a0@[et,et2]));upper=(math.sqrt(max(0.,val+es))+ed)*1.000001;lower=max(0.,math.sqrt(max(0.,val-es))-ed)*.999999
  np.savez_compressed(O/(name+'_TWO_SOURCE_RAW.npz'),G=G,b=b,C=C,weights=w,Pmat=Pmat,PT=PT,TT=TT,PI=PI,TI=TI)
  rr=dict(name=name,scope='exact two-source family, frozen binary64 least-squares weights; bounded residual of this candidate, not global optimum',weights_real_imag=np.stack([w.real,w.imag],axis=1).tolist(),squared_defect_diagnostic=val,squared_defect_error_upper=es,coefficient_error_upper=ed,source_defect_avg_lower=lower,source_defect_avg_upper=upper,sufficient_residual_upper=fac*upper,certified_improvement_over_base=bool(upper<dlo*.999999),diagnostic_norm_ratio=math.sqrt(max(0.,val)/d2),target_pass=bool(fac*upper<13e-6) if not opt else None)
  (O/(name+'_TWO_SOURCE.json')).write_text(json.dumps(rr,indent=2)+'\n');print(json.dumps(rr,indent=2),flush=True)
if __name__=='__main__':
 improve='--improve' in sys.argv
 for name in sys.argv[1:]:
  if name!='--improve':run(name,improve)

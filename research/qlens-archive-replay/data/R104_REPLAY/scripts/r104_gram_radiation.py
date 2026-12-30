"""Recompute R96/R97 from method-matched R95 array, not fitted to PDF outputs."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,csv,json,hashlib,math
from fractions import Fraction as F
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jv
BASE=Path(__file__).resolve().parents[2]; R94=BASE/'QLENS_R94_20261107'; OUT=BASE/'R104_REPLAY/results'
sys.path[:0]=[str(R94/x) for x in ['R92_EXTENSION','R87_EXTENSION','R67_EXTENSION']]
from r92_exact_gram_corrected_array import exact_piecewise_gram,rounding_matrices,multilinear
from r92_independent_rational_newton_cotes import nc_gram
from r87_exact_two_arrays import pi_iv
from r67_vector_26_modes import Problem,K,chi
SRC=BASE/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_5500_Q4_PHI96_26MODE_20x16_RECREATED.npz'; CARD=R94/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
A=F(1,40);L=F(1,100);D=F(3,100);M=F(295027,500); S=2**64

def gram(dat, card, power):
 R=exact_piecewise_gram(card['rcard_c'],card['rcard_x'],F(0),A,power,A**(power+1));Z=exact_piecewise_gram(card['zcard_c'],card['zcard_x'],-L/2,L/2,0,L)
 assert R==nc_gram(card['rcard_c'],card['rcard_x'],F(0),A,power,A**(power+1));assert Z==nc_gram(card['zcard_c'],card['zcard_x'],-L/2,L/2,0,L)
 r,z=rounding_matrices(R),rounding_matrices(Z);e=F(1,2*S)
 err=20*e*F(max(sum(map(abs,v)) for v in z),S)+16*e*F(max(sum(map(abs,v)) for v in r),S)+320*e**2
 per=[]
 for m in range(26):
  parts=[getattr(dat[k][m],p) for k in ['E_r','E_phi','E_z'] for p in ['real','imag']]; coeffscale=max(F(float(v)).denominator for a in parts for v in a.flat)
  total=0;sq=0
  for a in parts:
   x=np.array([int(F(float(v))*coeffscale) for v in a.flat],dtype=object).reshape(20,16)
   total+=multilinear(x,r,z);sq+=sum(v*v for v in x.flat)
  per.append((F(total,coeffscale**2*S**2),err*F(sq,coeffscale**2)))
 upper=sum(x+y for x,y in per);return per,upper

def ceil(x,s):return F((x.numerator*s+x.denominator-1)//x.denominator,s)
def radiation(dat,q,nu):
 p=Problem(20,16); x,w=leggauss(q)
 p.er=np.r_[0,p.rn,0.025];p.ez=np.r_[-0.005,p.zn,0.005]
 r=((p.er[:-1,None]+p.er[1:,None])/2+(p.er[1:,None]-p.er[:-1,None])*x/2).ravel(); wr=(np.diff(p.er)[:,None]*w/2).ravel()
 z=((p.ez[:-1,None]+p.ez[1:,None])/2+(p.ez[1:,None]-p.ez[:-1,None])*x/2).ravel();wz=(np.diff(p.ez)[:,None]*w/2).ravel()
 ar=p.rcard(r); az=p.zcard(z); e=np.stack([dat[k] for k in ['E_r','E_phi','E_z']],axis=1)
 P=np.einsum('ai,mcij,bj->mcab',ar,e,az,optimize=True)*chi(r)[None,None,:,None];modes=dat['m_orders'];u,wu=leggauss(nu)
 modal=np.zeros(26)
 for t,wt in zip(u,wu):
  s=np.sqrt(1-t*t);a=K*r*s; j0=jv(modes[:,None],a);jp=jv(modes[:,None]+1,a);jm=jv(modes[:,None]-1,a)
  b=(jm+jp)/2; derivative=(jm-jp)/2
  vz=np.einsum('mcab,b->mca',P,wz*np.exp(-1j*K*t*z),optimize=True)*(r*wr)[None,None,:]
  fx=2*np.pi*(-1j)**modes*np.sum(1j*derivative*vz[:,0]+b*vz[:,1],axis=1)
  fy=2*np.pi*(-1j)**modes*np.sum(-b*vz[:,0]+1j*derivative*vz[:,1],axis=1)
  fz=2*np.pi*(-1j)**modes*np.sum(j0*vz[:,2],axis=1)
  modal+=wt*(np.abs(t*fx-s*fz)**2+np.abs(fy)**2)*K**3/(8*np.pi)
 return float(modal.sum()),modal

def main():
 dat=np.load(SRC);card=np.load(CARD);per,J=gram(dat,card,3);q2=4*D**2/(1+D**2)*J;q=ceil(F(math.isqrt((q2*10**30).numerator//(q2*10**30).denominator)+1,10**15),10**12);assert q*q>q2
 pub=BASE/'R95_R100_RECOVERED/R96_PRESERVED_CSV_QLENS_R96_26MODE_R95_EXACT_GRAM_TABLE.csv';old=list(csv.DictReader(pub.open())); rows=[]
 for m,(v,e),r in zip(range(-12,14),per,old):
  b=F(r['exact_dyadic_gram_J_m']); rows.append({'m':m,'recomputed_dyadic_J':str(v),'roundoff_bound':str(e),'pdf_original_J':str(b),'relative_difference':float(abs(v-b)/b) if b else None,'exact_dyadic_equal':v==b})
 with (OUT/'R104_R96_MODAL_GRAM_COMPARISON.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 per5,J5=gram(dat,card,5);plo,phi=pi_iv();W=phi**4*F(30_000_000_000,299_792_458)**3*A**4*L**2/(1+D**2)*J5
 rad=[]
 for (n,nu),oldw in zip([(4,32),(5,48),(6,64),(8,96)],[2.2132141640963e-6,2.2132141641276e-6,2.2132141641275e-6,2.2132141641274e-6]):
  val,modal=radiation(dat,n,nu);rad.append({'q':n,'u':nu,'recomputed_W':val,'published_W':oldw,'absolute_difference':abs(val-oldw),'relative_difference':abs(val-oldw)/oldw,'modal_W':modal.tolist()});print('radiation',n,nu,val,flush=True)
 out={'source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'exact_original_binary':False,'both_gram_methods_exactly_equal':True,'max_relative_modal_J_difference':max(r['relative_difference'] or 0 for r in rows),'Q_norm_upper':str(q),'Q_norm_upper_decimal':float(q),'published_Q_upper':0.030891881744,'original_Q_upper_holds':q2<F('0.030891881744')**2,'R0_upper':float(1+M*q),'J5_upper':float(J5),'W_exact_upper':str(ceil(W,10**12)),'W_exact_upper_decimal':float(ceil(W,10**12)),'published_W_upper_holds':W<F('0.00066107'),'published_J5_upper_holds':J5<F('0.173529790264'),'radiation_diagnostics':rad,'global_Maxwell_upper_certified':False}
 (OUT/'R104_R96_R97_CERTIFICATE.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='radiation_diagnostics'},indent=2),flush=True)
if __name__=='__main__':main()

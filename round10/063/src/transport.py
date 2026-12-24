#!/usr/bin/env python3
"""Exact Fermi-Dirac Landauer step transmission benchmark; not process TCAD."""
from r02 import *
def fd(g,lo,d,T,a=ai,theta=Z):
 u=U(T);z=iv.exp((g-lo-vi-theta)/(ni*u));e=iv.exp(-d/u)
 return a*T/I(300)*iv.log(1+z*(1-e)/(1+z*e))
def certify(V,T,w,arch,m,frac,eps=I('.001'),write_eps=Z,return_signs=False):
 u=U(T);l=V*I(frac);h=V*(1-I(frac));rw=I('.22');z=V/8
 jm=lambda g,lo,d,a=ai:fd(g,lo,d,T,a,rr);jp=lambda g,lo,d,a=ai:fd(g,lo,d,T,a,-rr)
 # exact monotonic threshold endpoints, upper saturation Boltzmann envelope for unselected ports
 sat=lambda g,a=ai:a*T/I(300)*iv.exp((g-vi+rr)/(ni*u))
 off=sat(Z,axi);core=jm(h,Z,l)-jp(l,Z,h);H=core-off;Wd=jm(w,write_eps,l-write_eps,axi)-jp(V,Z,h);Wu=jm(h,Z,l)+jm(w,h,l-write_eps,axi)-jp(l,Z,h)
 if arch=='6T':
  RL=core-jp(rw,l,h,axi);RH=core-jp(rw,Z,h,axi);geo=h-D1-2*eps;on=jm(rw,l,geo,axi)-I(m-1)*off;io=jp(rw,h,l,axi)+I(m-1)*off;ch=Cb*(D1+eps);cl=Cb*(D0-eps);err=I(10*m*m)/4*(sat(rw,axi)+I(m-1)*off)
 else:
  RL=RH=H;extra=I(m)*CX*V/Cb;geo=V*I('.875')-D1-2*eps-extra;on=imin(jm(V,z,geo),jm(h,Z,z));io=sat(l)+I(m-1)*sat(Z);ch=Cb*(D1+eps)+2*I(m)*CX*V;cl=Cb*(D0-eps)-CX*V;err=I(10*m*m)/4*(sat(V)+I(m-1)*sat(Z))
 signs=[H,Wd,Wu,RL,RH,geo,on,io,cl,cl*on-ch*io,eps-err,I('1e-6')*on-ch,I('1e-7')*Wd*Wu-ci*h*(Wd+Wu)]
 if return_signs:return signs
 ok=all(pos(x) for x in signs) and bool(w.b<I('.396')) and bool(w.a>V.b)
 tw=ci*h*(1/Wd+1/Wu) if pos(Wd) and pos(Wu) else None;lo=ch/on if pos(on) else None;hi=cl/io if pos(io) else None
 if ok:
  t=(upper(lo)+min(lower(hi),1e-6))/2;ok=bool(I(t)>lo.b) and bool(I(t)<hi.a) and bool(I(t)<I('1e-6'))
 else:t=math.nan
 return dict(arch=arch,rows=m,frac=frac,hold_A=lower(H),write_down_A=lower(Wd),write_up_A=lower(Wu),read_low_A=lower(RL),read_high_A=lower(RH),read_lo_ns=upper(lo)*1e9 if lo is not None else math.nan,read_hi_ns=lower(hi)*1e9 if hi is not None else math.nan,read_chosen_ns=t*1e9,write_ns=upper(tw)*1e9 if tw is not None else math.nan,rc_error_mV=upper(err)*1e3,certified=ok)
if __name__=='__main__':
 out=[]
 # finer PVT partition to avoid dependency blowup at hot 6T corner; keep physical voltage box and narrower wordline tolerance.
 for arch,m,frac,w in [('6T',4,'.15',band('.395','.3955')),('8T',8,'.2',band('.391','.395')),('10T',8,'.2',band('.391','.395'))]:
  for k in range(273*8,350*8):
   T=band(k/8,(k+1)/8);d=certify(band('.309','.311'),T,w,arch,m,frac);d.update(Tlo=k/8,Thi=(k+1)/8,Vlo=.309,Vhi=.311,wlo=lower(w),whi=upper(w));out.append(d)
 dump('r02_landauer_pvt.csv',out)
 for a in ['6T','8T','10T']:
  q=[d for d in out if d['arch']==a];p=[d for d in q if d['certified']];print('FD',a,len(p),len(q),'max write',max((d['write_ns'] for d in p),default=None),'bad first',next((d for d in q if not d['certified']),None))
 print('effective mode transmission at 300 K',1e-5*6.62607015e-34/(2*1.602176634e-19*1.380649e-23*300))

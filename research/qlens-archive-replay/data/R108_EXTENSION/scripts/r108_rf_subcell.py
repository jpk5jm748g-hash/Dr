#!/usr/bin/env python3
"""Independent RF geometry quadrature refinement. Material cell averages use
exact axial overlap and midpoint subcell radial quadrature (not certified).
The underlying continuum cylinder is unchanged. Numerical tests only."""
from pathlib import Path
import sys,numpy as np,json
BASE=Path(__file__).resolve().parents[2];sys.path.insert(0,str(BASE/'R107_EXTENSION/scripts'))
import r107_spectral as old
old.OUT=BASE/'R108_EXTENSION/results'
class Subcell(old.Grid):
 def __init__(self,N,corner=False,sub=24):
  super().__init__((N,N,N),'rf',corner,None);h=self.h[0];x,y,z=self.axes
  # radial volume-averaged normalized r^2, including disk cut cells
  wxy=np.zeros((N,N)); off=(np.arange(sub)+.5)*h/sub-h/2
  for dx in off:
   for dy in off:
    r2=(x[:,None]+dx)**2+(y[None,:]+dy)**2
    wxy+=np.where(r2<self.a**2,r2/self.a**2,0.)/(sub*sub)
  wz=np.maximum(0,np.minimum(z+h/2,self.L/2)-np.maximum(z-h/2,-self.L/2))/h
  w=wxy[:,:,None]*wz[None,None,:];self.mask=w>0;self.ind=np.nonzero(self.mask);self.N=len(self.ind[0]);self.xyz=np.array([self.axes[i][j] for i,j in enumerate(self.ind)]);self.w=w[self.ind];self.chi=-self.beta/(1+1j*self.delta)*self.w
  self.inc=np.zeros((3,self.N),complex);kvec=self.k*np.array([self.alpha,0,np.sqrt(1-self.alpha**2)]);self.inc[1]=np.exp(1j*(kvec-self.shift)@self.xyz);self.sub=sub
 def params(self):
  p=super().params();p['geometry_quadrature']='axial overlap exact formula; radial subcell midpoint';p['radial_subdivisions']=self.sub;return p
 def save(self,name,*args):
  super().save(name,*args);p=old.OUT/f'{name}_diagnostics.json';d=json.loads(p.read_text());d['scope']='RF volume-averaged material quadrature on cut cells; binary64 FFT; not a continuum certificate';p.write_text(json.dumps(d,indent=2)+'\n')
if __name__=='__main__':
 for N,corner in [(128,False),(96,True)]:
  g=Subcell(N,corner);g.solve('RF_SUBCORNER96' if corner else 'RF_SUB128');del g

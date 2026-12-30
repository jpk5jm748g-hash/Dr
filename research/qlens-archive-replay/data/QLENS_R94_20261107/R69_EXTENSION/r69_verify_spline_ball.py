#!/usr/bin/env python3
"""R69: exact-dyadic Bernstein enclosure for the stored R67 m=0 E_phi spline.

The frozen binary64 cardinal spline coefficients and modal nodal values are treated as
exact dyadic polynomial coefficients. On every physical knot subrectangle the exact
bi-cubic polynomial is converted to tensor Bernstein form using Fraction arithmetic.
The convex-hull bound produces a global upper bound U on |E_phi| (triangle-norm).
The outgoing Maxwell k^2 G local-ball integral is then rigorously bounded by
k^2 * (U/2) * delta^2/2 for 1-micrometer ball contained in D.
This does NOT enclose the exterior singular integral or full R67 quadrature.
"""
from __future__ import annotations
from fractions import Fraction as F
from math import comb
from pathlib import Path
import numpy as np,json,hashlib
D=Path(__file__).parent
A=F(1,40); H=F(1,200); DEL=F(1,10**6)

def frac(x):return F.from_float(float(x))
def as_pair(x):return frac(np.real(x)),frac(np.imag(x))
def up_fixed(f,scale=10**12):
 v=-((-f*scale).numerator//(-f*scale).denominator)
 return str(v//scale)+'.'+str(v%scale).zfill(len(str(scale))-1)

def intervals(knots,lo,hi):
 t=[frac(x) for x in knots]
 edges=[lo]+t+[hi]
 return [(edges[j],edges[j+1],max(0,min(len(t)-2,j-1)),t[max(0,min(len(t)-2,j-1))]) for j in range(len(edges)-1)]

def global_bernstein_bound(n):
 rnodes,z_nodes=n['r_knots'],n['z_knots']
 cr=np.vectorize(frac,otypes=[object])(n['r_card_coeff'])
 cz=np.vectorize(frac,otypes=[object])(n['z_card_coeff'])
 u=n['E_phi_m0'].reshape(10,8)
 ur=[[as_pair(v) for v in row] for row in u]
 R=intervals(rnodes,F(0),A);Z=intervals(z_nodes,-H,H)
 maxb=F(0)
 for rlo,rhi,ri,ranchor in R:
  dr=rhi-rlo;shiftR=rlo-ranchor
  for zlo,zhi,zi,zanchor in Z:
   dz=zhi-zlo;shiftZ=zlo-zanchor
   # A_pq as real + imaginary exact dyadic components
   crp=[[cr[3-p,ri,i] for i in range(10)] for p in range(4)]
   czq=[[cz[3-q,zi,j] for j in range(8)] for q in range(4)]
   tmp=[[tuple(sum(ur[i][j][b]*crp[p][i] for i in range(10)) for b in range(2)) for j in range(8)] for p in range(4)]
   Acoef=[[tuple(sum(tmp[p][j][b]*czq[q][j] for j in range(8)) for b in range(2)) for q in range(4)] for p in range(4)]
   # basis (r-ranchor)^p(z-zanchor)^q in local square u,v.
   polR=[[F(comb(p,m))*shiftR**(p-m)*dr**m if m<=p else F(0) for m in range(4)] for p in range(4)]
   polZ=[[F(comb(q,n))*shiftZ**(q-n)*dz**n if n<=q else F(0) for n in range(4)] for q in range(4)]
   power=[[tuple(sum(Acoef[p][q][b]*polR[p][m]*polZ[q][nn] for p in range(m,4) for q in range(nn,4)) for b in range(2)) for nn in range(4)] for m in range(4)]
   # Tensor power-to-Bernstein coefficients.
   for i in range(4):
    for j in range(4):
     br=sum(power[m][nn][0]*F(comb(i,m),comb(3,m))*F(comb(j,nn),comb(3,nn)) for m in range(i+1) for nn in range(j+1))
     bi=sum(power[m][nn][1]*F(comb(i,m),comb(3,m))*F(comb(j,nn),comb(3,nn)) for m in range(i+1) for nn in range(j+1))
     maxb=max(maxb,abs(br)+abs(bi))
 return maxb,len(R),len(Z)

def main():
 path=D/'R69_FROZEN_M0_SPLINE_DYADIC.npz'
 n=np.load(path);u,nr,nz=global_bernstein_bound(n)
 assert u<F(2) # mathematical model-specific exact bound, if false test must stop
 assert F(2)*F(22,7)*F(30_000_000_000,299_792_458)<F(630)
 # |chi|<=1/2, k<630, so integral_ball |k² G_k P| <= k² U delta²/4.
 local=F(630*630,4)*u*DEL*DEL
 assert local<F(1,10**5)
 data={'scope':'R67 saved m=0 Ephi exact frozen dyadic bicubic spline; local omitted k²G ball ONLY',
       'mathematical_field':'piecewise tensor bicubic of frozen IEEE-754 cardinal coefficients and frozen nodal E_phi values (interpreted exactly)',
       'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
       'number_r_pieces':nr,'number_z_pieces':nz,'number_bicubic_pieces':nr*nz,
       'method':'exact Fraction power-to-Bernstein conversion and convex-hull norm bound',
       'certified_global_spline_bound_rational':{'num':str(u.numerator),'den':str(u.denominator)},
       'certified_global_spline_bound_upper':up_fixed(u),
       'chi_abs_upper':'1/2','k_upper_m_inverse':'630 (pi<22/7)',
       'ball_radius_m':'1/1000000',
       'rigorous_local_ball_upper_rational':{'num':str(local.numerator),'den':str(local.denominator)},
       'rigorous_local_ball_upper_V_m':up_fixed(local),
       'assumptions':'3D Euclidean ball radius delta completely inside original cylinder; source is exact frozen m=0 azimuthal polarization',
       'exterior_quadrature_rigorously_enclosed':False,'full_27_modes_rigorously_enclosed':False}
 (D/'R69_SPLINE_LOCAL_BALL_CERTIFICATE.json').write_text(json.dumps(data,indent=2)+'\n')
 print('EXACT_BERNSTEIN_PASS: Ephi <=',data['certified_global_spline_bound_upper'])
 print('EXACT_LOCAL_BALL_PASS: omitted k2 G volume <=',data['rigorous_local_ball_upper_V_m'],'V/m')
 print('WARNING: exterior and 27-mode global residual NOT CERTIFIED')

if __name__=='__main__':main()

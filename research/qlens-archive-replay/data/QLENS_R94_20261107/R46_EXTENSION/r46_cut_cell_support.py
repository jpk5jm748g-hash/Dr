#!/usr/bin/env python3
"""R46 finite-cut-cell support mismatch audit.
Exact integral identities with numerical scipy evaluation (NOT interval arithmetic).
Geometry: cylinder D with uniform z spans, each averaged susceptibility applied on full cube.
"""
import sys,math,json,pathlib
import numpy as np
from scipy.integrate import quad
R=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,'/mnt/data/qlens_r44_work')
sys.path.insert(0,str(R.parent/'R44_EXTENSION'))
from r44_voxel_geometry import xy_moment_square
A=.025;L=.01;BETA=.5;DELTA=.03

def xy_area_sq(x0,x1,y0,y1,a=A):
    if x0>=x1 or y0>=y1: return 0.,'empty'
    if max(math.hypot(x,y) for x in (x0,x1) for y in (y0,y1))<=a:
        return (x1-x0)*(y1-y0),'inside'
    dx=0 if x0<=0<=x1 else min(abs(x0),abs(x1))
    dy=0 if y0<=0<=y1 else min(abs(y0),abs(y1))
    if math.hypot(dx,dy)>=a:return 0.,'outside'
    lo=max(x0,-a); hi=min(x1,a)
    br=[lo,hi]
    for y in (y0,y1):
      if abs(y)<a:
        t=math.sqrt(max(0.,a*a-y*y))
        for x in (-t,t):
          if lo<x<hi:br.append(x)
    br=sorted(set(br))
    def integrand(x):
      root=math.sqrt(max(0.,a*a-x*x))
      return max(0,min(y1,root)-max(y0,-root))
    val=0.
    for x,y in zip(br[:-1],br[1:]):
      z,_=quad(integrand,x,y,epsabs=1e-14,epsrel=2e-13,limit=200)
      val+=z
    return val,'partial'

out=[]
for h in (.0025,.00125,.000625,.0005):
  n=2*math.ceil(A/h)
  coords=(np.arange(n)-(n-1)/2)*h
  moments=0.; area=0.;leakage=0.; all_inside_gradient_err=0.
  partial=0;material=0
  for x in coords:
    for y in coords:
      m,_=xy_moment_square(x-h/2,x+h/2,y-h/2,y+h/2)
      if m==0:continue
      a2,typ=xy_area_sq(x-h/2,x+h/2,y-h/2,y+h/2)
      material+=1
      if typ=='partial':partial+=1
      moments+=m;area+=a2
      # |chi_av|*(cell volume outside D) integrated over length L
      leak=m*(h*h-a2)/(h*h)
      leakage+=leak
  relative_leakage=leakage/(math.pi*A**4/2)
  abs_leak=BETA*L*leakage/(A*A*math.sqrt(1+DELTA*DELTA))
  out.append(dict(h_mm=h*1000,n_xy_cells=n*n,n_material_xy=material,n_partial_xy=partial,
      area_integrated_m2=area,area_disk_expected_m2=math.pi*A*A,
      area_rel_diff=(area-math.pi*A*A)/(math.pi*A*A),
      second_moment_integrated_m4=moments,
      second_moment_expected_m4=math.pi*A**4/2,
      second_moment_rel_diff=(moments-math.pi*A**4/2)/(math.pi*A**4/2),
      rigorous_L1_contrast_error_lower_bound_from_vacuum_leak_m3=abs_leak,
      leakage_fraction_of_true_L1_contrast=relative_leakage))
  print('h',h*1e3,'partial',partial,'leak frac',relative_leakage,'area check', (area-math.pi*A*A)/(math.pi*A*A),flush=True)
(R/'R46_CUT_CELL_SUPPORT_DIAGNOSTIC.json').write_text(json.dumps({'claim':'Exact lower bound formula for contrast L1 mismatch, computed numbers by scipy.quad and thus non-interval numerical estimates', 'status':'CLOSED_AS_IDENTITY_NUMERIC_NOT_RIGOROUS_INTERVAL', 'rows':out},indent=2)+'\n')

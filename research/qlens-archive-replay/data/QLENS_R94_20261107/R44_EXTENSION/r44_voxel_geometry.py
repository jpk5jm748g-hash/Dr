#!/usr/bin/env python3
"""R44 exact cylinder cell contrast moments with 1-D elementary/quadrature formula.
Physical model: chi=-beta*(r/a)^2/(1+1j*delta), r<a, |z|<L/2.
The integral representation is exact; scipy.quad numerical evaluations are not interval proof.
"""
import math,json,sys
import numpy as np
from scipy.integrate import quad
from pathlib import Path
A=.025; L=.010; BETA=.5; DELTA=.03; FREQ=30e9; C=299792458.
K=2*math.pi*FREQ/C
ROOT=Path(__file__).resolve().parent

def xy_moment_square(x0,x1,y0,y1,a=A):
    """Compute I2=int_{rectangle intersect disk} (x^2+y^2) dx dy; partial cell via 1d exact formula."""
    if x0>=x1 or y0>=y1: return 0.,'empty'
    maxr=max(math.hypot(x,y) for x in (x0,x1) for y in (y0,y1))
    if maxr<=a:
        xc=(x1+x0)/2; yc=(y1+y0)/2
        dx=x1-x0; dy=y1-y0
        return dx*dy*(xc*xc+yc*yc+(dx*dx+dy*dy)/12.),'inside'
    dist_x=0. if x0<=0<=x1 else min(abs(x0),abs(x1))
    dist_y=0. if y0<=0<=y1 else min(abs(y0),abs(y1))
    if math.hypot(dist_x,dist_y)>=a:return 0.,'outside'
    b0=max(-1.,x0/a); b1=min(1.,x1/a)
    c0=y0/a; c1=y1/a
    breaks=[b0,b1]
    for cy in (c0,c1):
        if abs(cy)<1:
            th=math.sqrt(max(0.,1-cy*cy))
            for xx in (-th,th):
                if b0<xx<b1:breaks.append(xx)
    breaks=sorted(set(breaks))
    def integrand(u):
        z=math.sqrt(max(0.,1-u*u))
        top=min(c1,z); bottom=max(c0,-z)
        if top<=bottom:return 0.
        return u*u*(top-bottom)+(top**3-bottom**3)/3.
    val=0.
    for left,right in zip(breaks[:-1],breaks[1:]):
        q,err=quad(integrand,left,right,epsabs=1e-13,epsrel=1e-13,limit=160)
        val+=q
    return val*a**4,'partial'

def results_for_grid(h):
    nx=2*math.ceil(A/h); ny=nx; nz=2*math.ceil(L/(2*h))
    xx=(np.arange(nx)-(nx-1)/2)*h; yy=(np.arange(ny)-(ny-1)/2)*h
    zz=(np.arange(nz)-(nz-1)/2)*h
    assert (xx[0]-h/2 <=-A+1e-14 and xx[-1]+h/2 >=A-1e-14)
    cols=np.zeros((nx,ny),float)
    flag={'inside':0,'outside':0,'partial':0}
    for i,x in enumerate(xx):
        for j,y in enumerate(yy):
            v,t=xy_moment_square(x-h/2,x+h/2,y-h/2,y+h/2)
            cols[i,j]=v
            flag[t]+=1
    z_len=np.maximum(0,np.minimum(zz+h/2,L/2)-np.maximum(zz-h/2,-L/2))
    exact_i2=sum(np.sum(cols)*z_len)
    analytic=math.pi*A**4*L/2
    center_i2=0.
    for z,w in zip(zz,z_len):
        for x in xx:
            for y in yy:
                if x*x+y*y < A*A:center_i2+=(x*x+y*y)*h*h*w
    integral_exact= -BETA*exact_i2/(A*A*(1+1j*DELTA))
    integral_center=-BETA*center_i2/(A*A*(1+1j*DELTA))
    born_exact= K*K/(4*math.pi)*integral_exact
    born_center=K*K/(4*math.pi)*integral_center
    return {'h_mm':h*1000,'n_xyz':[nx,ny,nz], 'material_xy_cells_center':int(sum((x*x+y*y<A*A) for x in xx for y in yy)),
            'material_xy_cells_overlap':int(np.count_nonzero(cols)),
            'xy_cell_types':flag,
            'analytic_i2_m5':analytic,'exact_cell_sum_i2_m5':exact_i2,
            'center_rule_i2_m5':center_i2,
            'relative_exact_cell_sum_error':(exact_i2-analytic)/analytic,
            'relative_center_rule_error':(center_i2-analytic)/analytic,
            'forward_born_exact_real_imag_V':[born_exact.real,born_exact.imag],
            'forward_born_center_real_imag_V':[born_center.real,born_center.imag],
            'born_center_abs_error_V':abs(born_center-born_exact),
            'full_inside_chi_bias_example_at_edge_magnitude':BETA*h*h/(6*A*A)/math.sqrt(1+DELTA*DELTA)}

if __name__=='__main__':
    out=[]
    for h in [.0025,.00125,.000625,.0005]:
        print('grid',h,flush=True)
        r=results_for_grid(h);out.append(r)
        print(r,flush=True)
    (ROOT/'R44_EXACT_VOXEL_MOMENTS.json').write_text(json.dumps(out,indent=2)+'\n')

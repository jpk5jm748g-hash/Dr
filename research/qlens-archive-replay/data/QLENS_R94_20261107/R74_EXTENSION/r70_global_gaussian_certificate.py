#!/usr/bin/env python3
"""R70 exact dyadic Bernstein audit of frozen R67 27 Fourier modes.

Only certifies the Gaussian-representation HIGH-T tail of the static
volume polarization and static volume charge terms, not the finite-T
regularized integral, the boundary surface terms, or the dynamic kernel.
This file is self-contained apart from the two frozen input npz files.
"""
from __future__ import annotations
from fractions import Fraction as F
from math import comb
from pathlib import Path
import hashlib, json, numpy as np, time
BASE=Path(__file__).resolve().parent
A=F(1,40); H=F(1,200)

def frac(x): return F.from_float(float(x))
def as_pair(x): return frac(np.real(x)),frac(np.imag(x))
def normalized_intervals(knots, lo, hi):
    t=[frac(x) for x in knots]
    edges=[lo]+t+[hi]
    return [(edges[j],edges[j+1],max(0,min(len(t)-2,j-1)),t[max(0,min(len(t)-2,j-1))]) for j in range(len(edges)-1)]

def bound_component(n, values, need_dr=False, need_dz=False):
    cr=np.vectorize(frac,otypes=[object])(n['r_card_coeff'])
    cz=np.vectorize(frac,otypes=[object])(n['z_card_coeff'])
    u=np.asarray(values).reshape(10,8)
    ur=[[as_pair(v) for v in row] for row in u]
    R=normalized_intervals(n['r_knots'],F(0),A)
    Z=normalized_intervals(n['z_knots'],-H,H)
    mx=F(0); mdr=F(0); mdz=F(0)
    for rlo,rhi,ri,ranchor in R:
        dr=rhi-rlo; shiftR=rlo-ranchor
        crp=[[cr[3-p,ri,i] for i in range(10)] for p in range(4)]
        polR=[[F(comb(p,m))*shiftR**(p-m)*dr**m if m<=p else F(0) for m in range(4)] for p in range(4)]
        for zlo,zhi,zi,zanchor in Z:
            dz=zhi-zlo;shiftZ=zlo-zanchor
            czq=[[cz[3-q,zi,j] for j in range(8)] for q in range(4)]
            polZ=[[F(comb(q,m))*shiftZ**(q-m)*dz**m if m<=q else F(0) for m in range(4)] for q in range(4)]
            tmp=[[tuple(sum(ur[i][j][b]*crp[p][i] for i in range(10)) for b in range(2)) for j in range(8)] for p in range(4)]
            acoef=[[tuple(sum(tmp[p][j][b]*czq[q][j] for j in range(8)) for b in range(2)) for q in range(4)] for p in range(4)]
            power=[[tuple(sum(acoef[p][q][b]*polR[p][m]*polZ[q][nn] for p in range(m,4) for q in range(nn,4)) for b in range(2)) for nn in range(4)] for m in range(4)]
            bbern=[[tuple(sum(power[m][nn][b]*F(comb(i,m),comb(3,m))*F(comb(j,nn),comb(3,nn)) for m in range(i+1) for nn in range(j+1)) for b in range(2)) for j in range(4)] for i in range(4)]
            for i in range(4):
                for j in range(4):
                    bb=bbern[i][j]
                    mx=max(mx,abs(bb[0])+abs(bb[1]))
                    if need_dr and i<3:
                        bd=[bbern[i+1][j][k]-bb[k] for k in range(2)]
                        mdr=max(mdr,3*(abs(bd[0])+abs(bd[1]))/dr)
                    if need_dz and j<3:
                        bd=[bbern[i][j+1][k]-bb[k] for k in range(2)]
                        mdz=max(mdz,3*(abs(bd[0])+abs(bd[1]))/dz)
    return mx,mdr,mdz

def ceil_frac(x, precision=10**9):
    assert x>=0
    return F((x.numerator*precision+x.denominator-1)//x.denominator,precision)

def main():
    tic=time.time()
    source=BASE/'R70_FROZEN_R67_ALL_MODES.npz'
    spl=BASE/'R70_FROZEN_R69_CARDINAL_SPLINES.npz'
    n=np.load(spl,allow_pickle=False); d=np.load(source,allow_pickle=False)
    assert list(d['m_nonnegative'])==list(range(14))
    assert np.array_equal(n['r_knots'],d['r_nodes'])
    assert np.array_equal(n['z_knots'],d['z_nodes'])
    # certificate bounds round UP to 1e-9 before subsequent operations
    rows=[]
    for m in range(14):
        rur,drur,_=bound_component(n,d['E_r'][m],need_dr=True)
        rphi,_,_=bound_component(n,d['E_phi'][m])
        ruz,_,dzuz=bound_component(n,d['E_z'][m],need_dz=True)
        Ur, Uphi, Uz, Dr, Dz = map(ceil_frac, (rur,rphi,ruz,drur,dzuz))
        pbound=(Ur+Uphi+Uz)/2
        # chi(r) = -800*r^2/(1+0.03j). This is a valid rational upper.
        qbound=20*(3*Ur + A*Dr + m*Uphi + A*Dz)
        rows.append(dict(m=m,Ur=Ur,Uphi=Uphi,Uz=Uz,Dr=Dr,Dz=Dz,P=pbound,Q=qbound))
        print('m',m,'U components',*[round(float(t),5) for t in (Ur,Uphi,Uz)], 'q',round(float(qbound),4), 'elapsed',round(time.time()-tic,2), flush=True)
    Ptotal=rows[0]['P']+2*sum((z['P'] for z in rows[1:]),F(0))
    Qtotal=rows[0]['Q']+2*sum((z['Q'] for z in rows[1:]),F(0))
    T=10**12
    # |G_0-G_0,T| L1 = 1/(4T^2) ; |nabla(G_0-G_0,T)| L1 = 2/(sqrt(pi) T)
    # k<630, and 1/sqrt(pi)<3/5 (since pi>3 -> 1/sqrt(pi)<1/sqrt(3)<3/5)
    pol=F(630**2,4*T**2)*Ptotal
    charge=F(6,5*T)*Qtotal
    # Gaussian tail for static boundary-charge terms on the strict interior D_d.
    # Surface area S = 2*pi*a*(L+a), so S/(4*pi)=a*(L+a)/2.
    # |sigma| <= (1/2) max(sum |E_r,m|,sum |E_z,m|) on side and end disks.
    EtotR=rows[0]['Ur']+2*sum((z['Ur'] for z in rows[1:]),F(0))
    EtotZ=rows[0]['Uz']+2*sum((z['Uz'] for z in rows[1:]),F(0))
    sigma=F(1,2)*max(EtotR,EtotZ)
    d=F(1,10**8)  # 10 nm interior distance, does NOT cover the boundary shell.
    X2=(F(T)*d)**2
    # erfc(Td) <= exp(-X2) <= 8!/X2^8,  2/sqrt(pi) < 6/5.
    import math
    exp_up=F(math.factorial(8),1)/(X2**8)
    surf= A*(F(1,100)+A)/2 * sigma * exp_up * (1/d**2 + F(6*T,5)/d)
    # normalized sqrt(1/C * int_D w dx)=1, so uniform bound bounds eta_w.
    full=pol+charge+surf
    assert full<F(1,10**5)
    assert full<F(23,10**10)  # 2.3e-9 V/m
    # precise certified uppercase floats are only presentation; all comparisons exact above
    report={
       'scope':'Gaussian static-kernel large-t truncation only, original frozen R67 27-mode P and volume divP; not original q=6 quadrature nor boundary surface/dynamic/finite-T evaluation',
       'method':'Exact binary64-to-dyadic tensor bicubic Bernstein power conversion, exact derivative Bernstein convex hull, rational product and L1 Gaussian tail',
       'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
       'cardinal_basis_sha256':hashlib.sha256(spl.read_bytes()).hexdigest(),
       'model':{'a':'1/40 m','L':'1/100 m','chi':'-0.5*(r/a)^2/(1+0.03 i)','k_upper':'630/m','T':'1000000000000 /m'},
       'rows':[{key: (int(val) if isinstance(val,int) else str(val.numerator)+'/'+str(val.denominator)) for key,val in row.items()} for row in rows],
       'bounds_rational':{k:str(v.numerator)+'/'+str(v.denominator) for k,v in [('P_total',Ptotal),('q_total',Qtotal),('static_pol_tail_V_m',pol),('static_charge_tail_V_m',charge),('combined_static_volume_tail_V_m',pol+charge)]},
       'combined_static_volume_tail_decimal_upper':str(float(ceil_frac(pol+charge,10**15))),
       'surface_interior_d_min_m':'1/100000000',
       'surface_density_max_rational':str(sigma.numerator)+'/'+str(sigma.denominator),
       'surface_static_tail_interior_rational':str(surf.numerator)+'/'+str(surf.denominator),
       'surface_static_tail_interior_upper_V_m':str(float(ceil_frac(surf,10**45))),
       'combined_static_full_tail_interior_rational':str(full.numerator)+'/'+str(full.denominator),
       'combined_static_full_tail_interior_upper_V_m':str(float(ceil_frac(full,10**15))),
       'comparison_with_1e-5':'PASS',
       'gaussian_finite_t_integral_enclosed':False,
       'full_dyadic_Maxwell_operator_enclosed':False,
       'surface_static_tail_enclosed_uniformly':False,
       'surface_static_tail_enclosed_on_D_d':True,
       'dynamic_helmholtz_remainder_enclosed':False,
       'full_continuum_residual_enclosed':False,
       'elapsed_seconds_diagnostic':round(time.time()-tic,3)
    }
    out=BASE/'R70_STATIC_GAUSSIAN_TAIL_CERTIFICATE.json'
    out.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PROVED Gaussian STATIC VOLUME tail', 'P=',float(Ptotal),'Q=',float(Qtotal),'pol=',float(pol),'charge=',float(charge),'sum=',float(pol+charge))
    print('PROVED static SURFACE tail ON D_d ONLY', 'sigma=',float(sigma),'bound=',float(surf),'combined=',float(full),'seconds=',time.time()-tic)
if __name__=='__main__':main()

#!/usr/bin/env python3
"""R82 exact-rational independent Maxwell PDE dual witnesses for the R81
binary64 repaired TE0 field. No Green quadrature, no sample-to-continuum step.
The field from R81 stays unchanged; other modes cannot cancel m=0 dual.
"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import numpy as np
import json, sys, time
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent if (HERE.parent/'R81_EXTENSION').is_dir() else HERE/'QLENS_R82_20261106'
sys.path.insert(0,str(ROOT/'R81_EXTENSION'))
import r79_reference_checker as r
ARR_PATH=ROOT/'R81_EXTENSION/R81_TE0_18x12_DUAL_REPAIRED.npz'

def short(q, digits=30):
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec=digits+14
        return format(Decimal(q.numerator)/Decimal(q.denominator),f'.{digits}g')

def build(p,q,arr, alpha=Q(0)):
    nx,ny=arr.shape
    a=Q(1,40); L=Q(1,100); delta=Q(3,100); beta=Q(1,2)
    A=4/a**2; B=4/L**2
    ux=r.cheb([Q(-1),Q(2)],nx);vy=r.cheb([Q(0),Q(1)],ny)
    R=r.mul([Q(1),Q(-2),Q(1)],r.cheb([Q(-1),Q(2)],p+1)[p]) if p else [Q(1),Q(-2),Q(1)]
    if alpha:
        assert p==2 and q==0
        R0=[Q(1),Q(-2),Q(1)]
        R=r.add(R,r.scale(R0,alpha))
    Z0=r.mul([Q(1),Q(0),Q(-2),Q(0),Q(1)], r.cheb([Q(0),Q(1)],q+1)[q]) if q else [Q(1),Q(0),Q(-2),Q(0),Q(1)]
    Z1=r.mul(Z0,[Q(0),Q(1)])
    Z=[Z0,Z1]
    Zi=[[r.int11(r.mul(z,v)) for v in vy] for z in Z]
    Zii=[[r.int11(r.mul(z,r.deriv(v,2))) for v in vy] for z in Z]
    Rw=r.mul([Q(0),Q(1)],R)
    R2w=r.mul([Q(0),Q(0),Q(1)],R)
    ri0=[r.int01(r.mul(Rw, r.add(r.mul([Q(0),Q(1)],r.deriv(v,2)),r.scale(r.deriv(v),Q(2))))) for v in ux]
    ri1=[r.int01(r.mul(Rw,v)) for v in ux]
    ri2=[r.int01(r.mul(R2w,v)) for v in ux]
    chi0=(-beta/(1+delta**2),beta*delta/(1+delta**2))
    N0=(Q(0),Q(0));N1=(Q(0),Q(0))
    for i in range(nx):
        for j in range(ny):
            v=arr[i,j]
            cf=(Q(float(v.real)),Q(float(v.imag)))
            bz=(Zi[0][j],-Zi[1][j]); bz2=(Zii[0][j],-Zii[1][j])
            diff=r.cadd(r.cscale(bz,A*ri0[i]),r.cscale(bz2,B*ri1[i]))
            mass=r.cadd(r.cscale(bz,ri1[i]),r.cmul(r.cscale(bz,ri2[i]),chi0))
            N0=r.cadd(N0,r.cmul(cf,diff))
            N1=r.cadd(N1,r.cmul(cf,mass))
    Qr=r.scale(r.add(r.mul([Q(0),Q(1)],r.deriv(R,2)),r.scale(r.deriv(R),Q(2))),A)
    d0=d1=d2=Q(0)
    for z in Z:
        zz=r.scale(r.deriv(z,2),B)
        h2=r.intp(Qr,Qr,r.int01)*r.intp(z,z,r.int11) + 2*r.intp(Qr,R,r.int01)*r.intp(z,zz,r.int11) + r.intp(R,R,r.int01)*r.intp(zz,zz,r.int11)
        hc=r.intp(Qr,R,r.int01)*r.intp(z,z,r.int11) + r.intp(R,R,r.int01)*r.intp(zz,z,r.int11)
        c2=r.intp(R,R,r.int01)*r.intp(z,z,r.int11)
        d0+=h2;d1+=2*hc;d2+=c2
    pi=r.isub(r.iscale(r.atan_interval(Q(1,5),100),Q(16)),r.iscale(r.atan_interval(Q(1,239),35),Q(4)))
    k2=r.iscale(r.imul(pi,pi),(Q(60_000_000_000,299_792_458))**2)
    N_re=r.iadd(r.iexact(N0[0]),r.iscale(k2,N1[0]))
    N_im=r.iadd(r.iexact(N0[1]),r.iscale(k2,N1[1]))
    D=r.iadd(r.iadd(r.iexact(d0),r.iscale(k2,d1)),r.iscale(r.imul(k2,k2),d2))
    assert D[0]>0
    Nr2_min=min([abs(N_re[0]),abs(N_re[1])])**2+min([abs(N_im[0]),abs(N_im[1])])**2 if N_re[0]*N_re[1]>0 and N_im[0]*N_im[1]>0 else Q(0)
    eps=Q(13,10**6)
    result={
        'test_indices': [p,q],
        'alpha_T0':str(alpha),
        'test_function':f'W=(1-x)^2(1-y^2)^2*(T_{p}(2*x-1)+({alpha})*T_0(2*x-1))*T_{q}(y)*(1+i*y)',
        'N_Re_interval':[short(x) for x in N_re],
        'N_Im_interval':[short(x) for x in N_im],
        'D_interval':[short(x) for x in D],
        'min_squared_N':short(Nr2_min),
        'strictly_gt_original_target':Nr2_min>eps*eps*D[1],
        'numerical_lower_bound_display':(float(Nr2_min/D[1]))**0.5,
        'pi_interval_width':short(pi[1]-pi[0]),
    }
    levels=[Q(13,10**6),Q(14,10**6),Q(145,10**7),Q(147,10**7),Q(15,10**6),Q(18,10**6),Q(183,10**7),Q(1839,10**8),Q(23,10**6),Q(2308,10**8)]
    result['rigorous_lower_thresholds_V_m']=[str(t) for t in levels if Nr2_min>t*t*D[1]]
    if False and p==2 and q==0 and alpha==Q(-2,5):
        floor_re=Q('1.65398');floor_im=Q('1.36849');ceiling_D=Q('8646360000')
        assert N_re[0]>floor_re and N_im[0]>floor_im and D[1]<ceiling_D
        assert floor_re**2+floor_im**2>Q(2308,10**8)**2*ceiling_D
        result['public_exact_small_rational_witness']={
            'Re_N_gt':str(floor_re),'Im_N_gt':str(floor_im),'D_lt':str(ceiling_D),
            'fractional_squared_margin':str(floor_re**2+floor_im**2-Q(2308,10**8)**2*ceiling_D),
            'strict_lower_bound_V_m':'2308/100000000',
        }
    if False and p==2 and q==0 and alpha==0:
        # audit-friendly small decimal fractions checked STRICTLY, not rounded comparisons
        positive=(N_re[0]>0 and N_im[0]>0)
        floor_re=Q('1.012049');floor_im=Q('0.867563');ceiling_D=Q('5252747000')
        assert positive and N_re[0]>floor_re and N_im[0]>floor_im and D[1]<ceiling_D
        assert floor_re**2+floor_im**2>Q(183,10**7)**2*ceiling_D
        result['public_exact_small_rational_witness']={
          'Re_N_gt':str(floor_re),'Im_N_gt':str(floor_im),'D_lt':str(ceiling_D),
          '((Re_floor)^2+(Im_floor)^2) > (1.83e-5)^2*(D_ceiling)':True,
        }
    result['_raw_intervals']=(N_re,N_im,D)
    return result

def main():
    started=time.perf_counter()
    arr=np.load(ARR_PATH)['E_phi']
    assert arr.shape==(18,12)
    res={"version":"R82","data":"repaired R81 binary64 18x12 TE0 array","sha256":sha256(ARR_PATH.read_bytes()).hexdigest(),"angular_mode":"m=0 TE phi","formal_maxwell_dual_identity":"eta_w >= | integral x*conj(W)*H F dx dy | /sqrt(integral |L W|^2 dx dy)","tests":[]}
    for p,q,alpha in [(2,0,Q(-2,5)),(2,0,Q(0)),(0,0,Q(0)),(3,0,Q(0))]:
        x=build(p,q,arr,alpha)
        res['tests'].append(x)
        print('W',p,q,'alpha',alpha,'N',x['N_Re_interval'][0],x['N_Im_interval'][0],'D',x['D_interval'][1],'LB',x['numerical_lower_bound_display'],'thresholds',x['rigorous_lower_thresholds_V_m'],flush=True)
    assert res['tests'][0]['rigorous_lower_thresholds_V_m'][-1]==str(Q(2308,10**8))
    assert res['tests'][1]['rigorous_lower_thresholds_V_m'][-1]==str(Q(1839,10**8))
    assert not res['tests'][3]['strictly_gt_original_target'] # previous repaired test
    from math import factorial
    b=Q(1887,800)
    t=lambda j:b**(2*j)/factorial(j)**2
    m=13
    theta2=2*t(m)/(m+2)+2*t(m+1)/(m+3)+4*t(m+2)/((m+4)*(1-b*b/(m+3)**2))
    d_plus_e_floor=Q('0.000022702')
    assert Q('0.00002308')**2>theta2+d_plus_e_floor**2
    res['R81_handoff_incompatibility']={
        'theta13_squared_exact':str(theta2),
        'verified_d_plus_e_must_exceed_V_m':str(d_plus_e_floor),
        'proof':'eta_w>2.308e-5, eta_w^2 <= theta13^2+(d+e)^2, so d+e>2.2702e-5 by exact fraction comparison',
        'R81_d_plus_e_required_at_most_V_m':'3/250000',
        'frozen_repaired_R81_array_cannot_meet_R81_gate':True,
        'scope':'Only this frozen 18x12 TE0 array, or any full 27-mode array sharing its exact m=0 component.',
    }
    res['conclusion']='R81 one-witness correction cannot meet original 1.3e-5 whole-volume Maxwell residual; the independent T2-(2/5)T0 compact-support witness is a certified local obstruction. Entire 27-mode residual cannot be smaller for any field with the same m0 component.'
    (HERE/'R82_CERTIFICATE.json').write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n')
    print('seconds',time.perf_counter()-started)
if __name__=='__main__':main()

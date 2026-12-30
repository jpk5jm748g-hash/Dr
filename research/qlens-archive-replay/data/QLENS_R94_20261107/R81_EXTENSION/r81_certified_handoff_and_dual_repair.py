#!/usr/bin/env python3
"""Q-LENS R81: exact-rational a-posteriori modal Maxwell handoff,
quantitative rejection of two frozen R79 trials, and binary64 TE0
single-functional repair. No full-Maxwell residual enclosure is claimed.

Uses R79's polynomial quadrature identities (locally bundled reference) and
R80 exact-rational input bounds. The new output interval verification is over
unrounded fractions; mpmath is used only to PROPOSE binary64 coefficients.
"""
from __future__ import annotations
from pathlib import Path
from fractions import Fraction as F
import json, hashlib
import numpy as np
import mpmath as mp
import r79_reference_checker as r

HERE=Path(__file__).resolve().parent
ORIGINAL=HERE/'R75_TE0_18x12_ORIGINAL.npz'
REPAIRED=HERE/'R81_TE0_18x12_DUAL_REPAIRED.npz'

b=F(1887,800)

def t(j):
    from math import factorial
    return b**(2*j)/factorial(j)**2

def theta2(m):
    z=b*b/(m+3)**2
    assert 0<z<1
    return 2*t(m)/(m+2)+2*t(m+1)/(m+3)+4*t(m+2)/((m+4)*(1-z))

def rational_handoff():
    eps=F(13,10**6)
    S=theta2(13)
    accepted=F(120,10**7) # 1.20e-5
    near_max=F(12315,10**9) # 1.2315e-5
    benchmark=F(1271,10**8) # 1.271e-5
    assert S+accepted**2<benchmark**2<eps**2
    assert S+near_max**2<eps**2
    # Use exact R79/R80 previously certified strict lower/upper bounds.
    M=F(295027,500)
    exact_P_3800_upper=F(658,10**8)
    tol=F(1,10**8)
    floors={
      '14x10':(F(169,10**7)-exact_P_3800_upper)/M,
      '18x12':(F(163,10**7)-exact_P_3800_upper)/M,
    }
    assert all(x>tol for x in floors.values())
    r80=json.loads((HERE/'R80_UPPER_REFERENCE.json').read_text())
    r79=json.loads((HERE/'R79_LOWER_REFERENCE.json').read_text())
    assert F(r80['operator_B_norm_strict_lt'])==M
    assert r80['exact_U2_lt_1p29860eminus5_squared'] is True
    assert r80['robust_a_posteriori_bridge']['executed_array_satisfies_required_norm_bound'] is False
    assert [F(q['certified_lower_bound_gt_V_m']) for q in r79['certificates']]==[F(169,10**7),F(163,10**7)]
    return {'Theta13_squared_exact':str(S),'Theta13_squared_decimal_display':float(S),
      'residual_budget_simple_V_m':str(accepted),'certified_full_eta_upper_V_m':str(benchmark),
      'residual_budget_near_limit_V_m':str(near_max),
      'direct_handoff':'if q_h is a continuous 27-mode field and continuous B_h q_h is reconstructed in L2, d=||Pi13 c-B_h q_h||/sqrt(C), e=||(B-B_h)q_h||/sqrt(C), then eta_w^2 <= Theta13^2+(d+e)^2',
      'necessary_warning':'A collocation or vector-matrix residual alone is not d, and empirical quadrature differences are not e.',
      'R80_target_n':3800,'R80_target_eta_lt_V_m':str(exact_P_3800_upper),
      'R80_required_Q_error_budget_V_m':str(tol),
      'R79_frozen_trials_distance_from_R80_polynomial_gt_V_m':{k:str(v) for k,v in floors.items()},
      'frozen_trials_fail_R80_Q_budget':True}


def mpfrac(x):
    return mp.mpf(x.numerator)/x.denominator

def basis_functionals(nx,ny):
    a=F(1,40); L=F(1,100); beta=F(1,2); delta=F(3,100)
    A=F(4)/a**2; B=F(4)/L**2
    ux=r.cheb([F(-1),F(2)],nx)
    vy=r.cheb([F(0),F(1)],ny)
    R=r.mul([F(1),F(-2),F(1)],r.cheb([F(-1),F(2)],4)[3])
    Z0=[F(1),F(0),F(-2),F(0),F(1)]; Z1=r.mul(Z0,[F(0),F(1)])
    Zi=[[r.int11(r.mul(z,v)) for v in vy] for z in (Z0,Z1)]
    Zii=[[r.int11(r.mul(z,r.deriv(v,2))) for v in vy] for z in (Z0,Z1)]
    Rw=r.mul([F(0),F(1)],R); R2w=r.mul([F(0),F(0),F(1)],R)
    ri0=[r.int01(r.mul(Rw,r.add(r.mul([F(0),F(1)],r.deriv(v,2)),r.scale(r.deriv(v),F(2))))) for v in ux]
    ri1=[r.int01(r.mul(Rw,v)) for v in ux]
    ri2=[r.int01(r.mul(R2w,v)) for v in ux]
    chi0=(-beta/(1+delta**2),beta*delta/(1+delta**2))
    linear_const=[];linear_mass=[]
    for i in range(nx):
        nr=[]; nm=[]
        for j in range(ny):
            bz=(Zi[0][j],-Zi[1][j]);bz2=(Zii[0][j],-Zii[1][j])
            diff=r.cadd(r.cscale(bz,A*ri0[i]),r.cscale(bz2,B*ri1[i]))
            mass=r.cadd(r.cscale(bz,ri1[i]),r.cmul(r.cscale(bz,ri2[i]),chi0))
            nr.append(diff);nm.append(mass)
        linear_const.append(nr);linear_mass.append(nm)
    Qr=r.scale(r.add(r.mul([F(0),F(1)],r.deriv(R,2)),r.scale(r.deriv(R),F(2))),A)
    d0=d1=d2=F(0)
    for z in (Z0,Z1):
        zz=r.scale(r.deriv(z,2),B)
        h2=r.intp(Qr,Qr,r.int01)*r.intp(z,z,r.int11)+2*r.intp(Qr,R,r.int01)*r.intp(z,zz,r.int11)+r.intp(R,R,r.int01)*r.intp(zz,zz,r.int11)
        hc=r.intp(Qr,R,r.int01)*r.intp(z,z,r.int11)+r.intp(R,R,r.int01)*r.intp(zz,z,r.int11)
        c2=r.intp(R,R,r.int01)*r.intp(z,z,r.int11)
        d0+=h2;d1+=2*hc;d2+=c2
    return linear_const,linear_mass,(d0,d1,d2)


def exact_interval_output(arr,L0,L1,dcoef):
    N0=(F(0),F(0));N1=(F(0),F(0))
    nx,ny=arr.shape
    for i in range(nx):
        for j in range(ny):
            z=arr[i,j]
            cf=(F(float(z.real)), F(float(z.imag)))
            N0=r.cadd(N0,r.cmul(cf,L0[i][j]))
            N1=r.cadd(N1,r.cmul(cf,L1[i][j]))
    pi=r.isub(r.iscale(r.atan_interval(F(1,5),100),F(16)),r.iscale(r.atan_interval(F(1,239),35),F(4)))
    k2=r.iscale(r.imul(pi,pi), (F(2)*F(30_000_000_000)/F(299_792_458))**2)
    Nre=r.iadd(r.iexact(N0[0]),r.iscale(k2,N1[0]))
    Nim=r.iadd(r.iexact(N0[1]),r.iscale(k2,N1[1]))
    D=r.iadd(r.iadd(r.iexact(dcoef[0]),r.iscale(k2,dcoef[1])),r.iscale(r.imul(k2,k2),dcoef[2]))
    assert D[0]>F(6934227006), 'denominator lower out of range'
    return (Nre,Nim),D,k2


def exact_bound_dual(N,D):
    numerator_upper=max(abs(N[0][0]),abs(N[0][1]))**2+max(abs(N[1][0]),abs(N[1][1]))**2
    if numerator_upper<F(1,10**30)*D[0]:
        bound=F(1,10**15)
    elif numerator_upper<F(1,10**28)*D[0]:
        bound=F(1,10**14)
    else:
        raise AssertionError('Binary64 corrected candidate did not close the single dual target')
    return bound


def short(q, n=20):
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec=n+14
        return format(Decimal(q.numerator)/Decimal(q.denominator), f'.{n}g')


def main():
    payload={'version':'R81','date_KST':'2026-11-06','handoff_exact_fraction':rational_handoff()}
    data=np.load(ORIGINAL)
    old=np.array(data['E_phi'],copy=True)
    nx,ny=old.shape
    assert (nx,ny)==(18,12)
    L0,L1,Dcoef=basis_functionals(nx,ny)
    mp.mp.dps=95
    k2=(2*mp.pi*mp.mpf(30_000_000_000)/mp.mpf(299_792_458))**2
    sens=np.empty_like(old)
    for i in range(nx):
        for j in range(ny):
            sens[i,j]=complex(
                mp.mpc(mpfrac(L0[i][j][0]),mpfrac(L0[i][j][1]))
                + k2*mp.mpc(mpfrac(L1[i][j][0]),mpfrac(L1[i][j][1])))
    N_old=np.sum(old*sens)
    correction=-N_old*np.conj(sens)/np.sum(np.abs(sens)**2)
    new=old+correction
    exact_delta_norm_squared=F(0);coef_l1_upper=F(0)
    for i in range(nx):
        for j in range(ny):
            dre=F(float(new[i,j].real))-F(float(old[i,j].real))
            dim=F(float(new[i,j].imag))-F(float(old[i,j].imag))
            exact_delta_norm_squared+=dre*dre+dim*dim
            coef_l1_upper+=abs(dre)+abs(dim)
    assert exact_delta_norm_squared < F(71,10**6)**2
    assert coef_l1_upper<F(2,1000)
    # Actual saved binary64 numbers are independently certified below; the
    # high-precision correction above is ONLY a proposal, never a proof.
    out={k:data[k] for k in data.files}
    out['E_phi']=new
    out['notes']=np.array('R81 binary64 m=0 TE array with one exactly certified Maxwell PDE-dual obstruction cancelled; NOT a certified 27-mode outgoing Maxwell field')
    np.savez_compressed(REPAIRED,**out)
    reloaded=np.load(REPAIRED)['E_phi'];assert np.array_equal(new,reloaded)
    N_old_exact,D_old,_=exact_interval_output(old,L0,L1,Dcoef)
    N_new_exact,D_new,_=exact_interval_output(reloaded,L0,L1,Dcoef)
    assert D_old==D_new
    assert N_old_exact[0][0]>F('0.9600762461489') and N_old_exact[1][0]>F('0.9685627520572')
    new_bound=exact_bound_dual(N_new_exact,D_new)
    # Strict zero-witness bound: this is |<phi,L0 rho>| /sqrt(D), NOT eta.
    assert new_bound==F(1,10**15)
    p=REPAIRED
    repair={
     'source_original_sha256':hashlib.sha256(ORIGINAL.read_bytes()).hexdigest(),
     'new_binary64_sha256':hashlib.sha256(REPAIRED.read_bytes()).hexdigest(),
     'array_shape':list(reloaded.shape),
     'proposal_method':'minimum Euclidean-norm rank-one correction to the R79 Maxwell PDE-dual functional, then round every complex coefficient to IEEE-754 binary64 and recompute exactly',
     'exact_dyadic_coefficient_l2_change_squared_lt':str(F(71,10**6)**2),
     'exact_dyadic_coefficient_l1_change_upper_lt':'1/500',
     'certified_new_single_PDE_dual_projection_lt_V_m':str(new_bound),
     'new_dual_N_re_abs_upper_display':short(max(abs(N_new_exact[0][0]),abs(N_new_exact[0][1]))),
     'new_dual_N_im_abs_upper_display':short(max(abs(N_new_exact[1][0]),abs(N_new_exact[1][1]))),
     'N_old_numeric_display':[float(N_old_exact[0][0]),float(N_old_exact[1][0])],
     'N_new_numeric_display':[float(N_new_exact[0][0]),float(N_new_exact[1][0])],
     'D_strict_gt':str(F(6934227006)),
     'independent_fraction_proof':'New N0,N1 formed from exact binary64 coefficient fractions; pi from a Machin rational interval; exact cross-multiplication proves |N|^2 < 1e-30 D_lower',
     'realized_full_27_mode_Maxwell_residual_lt_target':False,
     'scope':'one fixed compactly supported PDE test (R79). Neither the entire PDE residual nor outgoing boundary data are certified.',
    }
    payload['actual_binary64_dual_repair']=repair
    payload['R81_closed']=['rigorous direct modal residual handoff condition','quantitative R80 L2 handoff failure for R79 fixed arrays','single R79 PDE dual projection removed by actual new binary64 18x12 coefficient array']
    payload['R81_not_closed']=['verified residual d_h and operator error e_h for an actual full 27-mode field','full 3D weighted Maxwell residual <= 1.3e-5 V/m']
    (HERE/'R81_CERTIFICATE.json').write_text(json.dumps(payload,indent=2,ensure_ascii=False)+'\n')
    print('R81 rational modal direct gate PASS; 14x10 and 18x12 R80 numerical handoff FAIL')
    print('R81 new actual binary64 TE0 corrected array one dual projection < 1e-15 V/m: PASS')
    print('N_old',repair['N_old_numeric_display'])
    print('N_new',repair['N_new_numeric_display'])
    print('coefficient l2 change',float(exact_delta_norm_squared)**0.5)
    print('new file',p)

if __name__=='__main__':main()

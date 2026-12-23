"""Characteristic hydraulic transient and analytical mechanical/insulation screens.
Symmetric four-branch mode only; pressure/flow boundaries idealized. No FSI or cavitation model.
"""
import numpy as np,math,json,csv
import r10_plant as p
D=p.DATA;F=p.FIG;B=p.B;rho=980.; g=9.81;E=2e11;nu=.3;alpha=12e-6;yieldstress=450e6;allow=yieldstress/2; thermal=E*alpha*60

def surge(m,a,closure,dx,duration=120.,trip=False):
    lengths=[2300,2000,2300]; n=[round(L/dx) for L in lengths];assert all(abs(L-j*dx)<1e-9 for L,j in zip(lengths,n));A=np.pi*np.array([.25,.18,.25])**2/4*np.array([1,4,1]);Z=rho*a/A;dt=dx/a;Q0=m/rho;f=np.array([p.flow(m,.25)[2],p.flow(m/4,.18)[2],p.flow(m,.25)[2]]);diam=np.array([.25,.18,.25]);# lump minor and surface losses over associated legs
    r=rho*(f/diam+np.array([6/2300,10/2000,6/2300]))/(2*A*A);r[0]+=30000/(Q0*Q0*2300)
    base=5e5;head=float(np.dot(r,lengths)*Q0*Q0);P=[];Q=[];depth=[];start=base+head
    for j,L in enumerate(lengths):
        s=np.linspace(0,L,n[j]+1);P.append(start-r[j]*Q0*Q0*s);Q.append(np.full(n[j]+1,Q0));start=P[-1][-1];depth.append(np.minimum(s,2000) if j==0 else np.full(n[j]+1,2000.) if j==1 else np.minimum(L-s,2000.))
    assert abs(start-base)<1e-8;hist=[];lo=1e20;hi=-1e20;lr=1e20;hr=-1e20;max_junction=0.
    for it in range(round(duration/dt)+1):
        t=it*dt;abs_p=[pp+rho*g*z for pp,z in zip(P,depth)];l=min(v.min() for v in abs_p);h=max(v.max() for v in abs_p);lo=min(lo,l);hi=max(hi,h);lr=min(lr,min(v.min() for v in P));hr=max(hr,max(v.max() for v in P));hist.append((t,P[0][0],P[-1][-1],Q[0][0],Q[-1][-1],l,h))
        if it==round(duration/dt):break
        cp=[P[j][:-1]+Z[j]*Q[j][:-1]-r[j]*dx*Q[j][:-1]*abs(Q[j][:-1]) for j in range(3)];cm=[P[j][1:]-Z[j]*Q[j][1:]+r[j]*dx*Q[j][1:]*abs(Q[j][1:]) for j in range(3)]
        for j in range(3):P[j][1:-1]=(cp[j][:-1]+cm[j][1:])/2;Q[j][1:-1]=(cp[j][:-1]-cm[j][1:])/(2*Z[j])
        P[0][0]=base if trip else base+head;Q[0][0]=(P[0][0]-cm[0][0])/Z[0]
        for j in range(2):
            q=(cp[j][-1]-cm[j+1][0])/(Z[j]+Z[j+1]);pp=cp[j][-1]-Z[j]*q;P[j][-1]=P[j+1][0]=pp;Q[j][-1]=Q[j+1][0]=q;max_junction=max(max_junction,abs(pp-(cm[j+1][0]+Z[j+1]*q)))
        if trip: P[-1][-1]=base;Q[-1][-1]=(cp[-1][-1]-base)/Z[-1]
        else:Q[-1][-1]=Q0*max(0.,1-(t+dt)/closure) if closure>0 else 0.;P[-1][-1]=cp[-1][-1]-Z[-1]*Q[-1][-1]
    assert max_junction<1e-7
    return dict(m_kg_s=m,wave_m_s=a,closure_s=closure,dx_m=dx,trip=trip,min_abs_MPa=lo/1e6,max_abs_MPa=hi/1e6,min_reduced_MPa=lr/1e6,max_reduced_MPa=hr/1e6,below_vapor_screen=bool(lo<40000),above_25MPa_abs=bool(hi>25e6),max_junction_residual_Pa=max_junction,dt_s=dt),np.array(hist)

def mechanical():
    out=[]
    for name,di,do,th in [('lateral',.18,.23,thermal),('vertical carrier',.25,.31,thermal),('vacuum outer jacket candidate',.41,.53,thermal)]:
        a=di/2+.002;b=do/2;A=np.pi*(b*b-a*a);I=np.pi/4*(b**4-a**4)
        coeff=np.sqrt(3)*b*b/(b*b-a*a);pmax=np.sqrt(allow**2-th**2)/coeff;Lcrit=np.pi*np.sqrt(E*I/(A*th)) # pinned unsupported length with full axial restraint only
        for dp in [25e6,35e6,53e6]:
            vm=np.hypot(coeff*dp,th);out.append(dict(section=name,ID_m=di,OD_m=do,remaining_wall_m=b-a,differential_MPa=dp/1e6,VM_MPa=vm/1e6,allow_MPa=allow/1e6,screen_pass=bool(vm<=allow),max_diff_MPa=pmax/1e6,thermal_only_euler_length_m=Lcrit))
    # secant blackbody bound for both cylinder surfaces <= 348.15 K
    r1=.155;r2=.205;eps=.02;T=348.15;sig=5.670374419e-8;den=1/eps+r1/r2*(1/eps-1);g_rad=2*np.pi*r1*sig*4*T**3/den;budget=.1-g_rad
    ins=dict(inner_radius_m=r1,outer_radius_m=r2,emissivity=eps,max_temperature_K=T,conductance_radiation_bound_W_mK=g_rad,nonradiative_budget_W_mK=budget,ideal_radiation_only_R_min_K_m_W=1/g_rad,emissivity_equal_limit_zero_bridges= (1+r1/r2)/((2*np.pi*r1*sig*4*T**3)/.1+r1/r2))
    # accumulator: polytropic compression, pabs 0.5 to 0.8 MPa, n=1.4; 10.305m3 displaced
    dv=p.mechanical()['water_expansion_m3'];ins.update(expansion_m3=dv,ideal_isothermal_gas_m3=dv/(1-.5/.8),adiabatic_gas_m3=dv/(1-(.5/.8)**(1/1.4)))
    return out,ins

def main():
    rows=[];selected={};raw={}
    for m in [14.,36.]:
      for a in [900.,1200.,1500.]:
       for close in [0.,2.,10.,30.]:
        z,h=surge(m,a,close,50.);rows.append(z);raw[f"case_{len(rows):02d}"]=h
        if m==14 and a==1200: selected[f'closure_{close:g}']=h
       z,h=surge(m,a,0,50.,trip=True);rows.append(z);raw[f"case_{len(rows):02d}"]=h
    for dx in [25.,10.]:
      for close in [0.,10.,30.]:
       z,h=surge(14.,1200.,close,dx);rows.append(z);raw[f"case_{len(rows):02d}"]=h
    np.savez_compressed(D/"r11_all_surge_histories.npz",**raw)
    p.writecsv('r11_surge_cases.csv',rows);np.savez_compressed(D/'r11_surge_histories.npz',**selected)
    out,ins=mechanical();p.writecsv('r11_mechanical.csv',out);(D/'r11_insulation.json').write_text(json.dumps(ins,indent=2));print('transient cases',len(rows),'max absolute MPa',max(r['max_abs_MPa'] for r in rows),'min absolute MPa',min(r['min_abs_MPa'] for r in rows),'cavitation flags',sum(r['below_vapor_screen'] for r in rows));print('jacket',ins)
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,4))
    for k,h in selected.items(): ax.plot(h[:,0],h[:,2]/1e6,label=k.replace('closure_','closure ')+' s')
    ax.set(xlabel='Time (s)',ylabel='Outlet valve pressure (MPa abs.)');ax.legend(ncol=2);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(F/'r11_surge.pdf');plt.close(fig)
if __name__=='__main__':main()

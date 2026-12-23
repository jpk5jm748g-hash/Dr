"""Extinction fold of the CH4/air counterflow flame (GRI-Mech 3.0, width 20 mm, air:fuel mass flux 2)
on nested grids. Numerical continuation, not a proof."""
import cantera as ct,numpy as np,json,sys,time,os
LV=int(sys.argv[1]);S0=float(sys.argv[2]);STEP=float(sys.argv[3]);T0=time.time();LIM=float(os.environ.get('LIM','1500'))
g=ct.Solution('gri30.yaml');g.TP=300,ct.one_atm
def setup(f):
    f.fuel_inlet.T=300;f.fuel_inlet.X='CH4:1';f.oxidizer_inlet.T=300;f.oxidizer_inlet.X='O2:1,N2:3.76'
def rec(f,tag,**k):
    a=float(f.density[0]*f.velocity[0]);b=float(-f.density[-1]*f.velocity[-1])
    d=dict(tag=tag,Tmax=float(max(f.T)),fuel=a,ratio=b/a,strain=float(f.strain_rate('max')),n=len(f.grid),sec=round(time.time()-T0),**k);print(json.dumps(d),flush=True);return d
f=ct.CounterflowDiffusionFlame(g,width=.02);setup(f);f.set_max_grid_points(f.flame,12000);f.set_refine_criteria(ratio=4,slope=.12,curve=.15)
for a in [1.,4.,8.,12.,15.,17.,18.]:
    f.fuel_inlet.mdot=.1*a;f.oxidizer_inlet.mdot=.2*a;f.solve(loglevel=0,auto=(a==1.))
f.set_refine_criteria(ratio=3,slope=S0,curve=1.25*S0);f.solve(loglevel=0,auto=False);rec(f,'base')
for l in range(LV):
    z=np.array(f.grid);zn=np.sort(np.r_[z,.5*(z[1:]+z[:-1])])
    old=f;names=[n for n in old.flame.component_names]
    if l==0:print('names',names[:8],flush=True)
    vals={}
    for n in names:
        try:vals[n]=np.array(old.flame.values(n))
        except Exception:
            try:vals[n]=np.array(old.flame.profile(n))
            except Exception:vals[n]=np.array(old.profile(old.flame,n))
    f=ct.CounterflowDiffusionFlame(g,grid=zn);setup(f);f.fuel_inlet.mdot=old.fuel_inlet.mdot;f.oxidizer_inlet.mdot=old.oxidizer_inlet.mdot
    f.set_initial_guess()
    for n,v in vals.items():
        try:f.set_profile(n,(z-z[0])/(z[-1]-z[0]),v)
        except Exception:f.flame.set_profile(n,(z-z[0])/(z[-1]-z[0]),v)
    f.set_max_grid_points(f.flame,12000);f.solve(loglevel=0,refine_grid=False,auto=False);rec(f,'level%d'%(l+1))
f.two_point_control_enabled=True;f.flame.set_bounds(spread_rate=(-1e-5,1e20));f.max_time_step_count=100
out=[];turn=0;best=0;step=STEP*4;tshift=0.
while time.time()-T0<LIM:
    back=f.to_array();Tm=max(f.T);tc=float(min(f.T)+.75*(Tm-min(f.T)));f.set_left_control_point(tc);f.set_right_control_point(tc)
    tl0,tr0=f.left_control_point_temperature,f.right_control_point_temperature
    def trial(d):
        f.from_array(back);f.two_point_control_enabled=True;f.set_left_control_point(tc);f.set_right_control_point(tc)
        f.left_control_point_temperature=tl0-step;f.right_control_point_temperature=tr0-step+d;f.solve(loglevel=0,refine_grid=False)
        a=float(f.density[0]*f.velocity[0]);b=float(-f.density[-1]*f.velocity[-1]);return b/a-2
    try:
        d0,d1=tshift,tshift+.3;e0=trial(d0)
        for k in range(8):
            if abs(e0)<1e-7:break
            e1=trial(d1)
            if abs(e1)<1e-7 or e1==e0:break
            d0,d1,e0=d1,d1-float(np.clip(e1*(d1-d0)/(e1-e0),-10,10)),e1
    except Exception as e:
        print('retry',step,str(e)[:200].replace('\n',' '),flush=True);f.from_array(back);step/=2
        if step<.1:break
        continue
    r=rec(f,'fold',step=step);out.append((r['Tmax'],r['fuel'],r['ratio'],r['strain']))
    if r['fuel']>best:best=r['fuel']
    if best-r['fuel']<.01*best and r['fuel']>1.75:step=STEP
    if r['fuel']<best-1e-5:turn+=1
    if turn>=6:break
o=np.array(out);i=int(np.argmax(o[:,1]));s=slice(max(0,i-4),i+5);q=o[s]
if len(q)>=4:
    x=q[:,0]-q[:,0].mean();c=np.polyfit(x,q[:,1],3 if len(q)>6 else 2);r=[t.real for t in np.roots(np.polyder(c)) if abs(t.imag)<1e-9 and np.polyval(np.polyder(c,2),t.real)<0]
    r=min(r,key=abs) if r else float('nan');print('RESULT',json.dumps(dict(level=LV,slope=S0,n=len(f.grid),fold_flux=float(np.polyval(c,r)),fold_Tmax=float(r+q[:,0].mean()),curvature=float(np.polyval(np.polyder(c,2),r)),sampled=float(o[i,1]),passed=bool(i<len(o)-2))),flush=True)

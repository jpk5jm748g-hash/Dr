"""Exact straight tension-only line geometry in symmetric locked reduced model.
Constant generalized masses, bare-hull linear radiation memory, nonlinear calm hydrostatics;
not a coupled nonlinear fluid or certified mooring simulation. Internal NumPy/Numba."""
from advance_v6 import *
@njit
def lines(q,pret):
    z,b=q[0],q[1]/6.; c=np.cos(b);s=np.sin(b)
    ff=np.zeros(3);U=-3*pret*z;ts=np.empty(3);l0=113-pret/1e6
    for j in range(3):
        x=6*np.cos(j*2*np.pi/3);dx=x*(c-1);dz=113+z+x*s
        l=np.sqrt(dx*dx+dz*dz);ext=max(0.,l-l0);t=1e6*ext;ts[j]=t
        U+=.5*1e6*(ext*ext-(113-l0)**2)
        ff[0]+=t*dz/l;ff[1]+=t*(dx*(-x*s/6)+dz*x*c/6)/l
    ff[0]-=3*pret
    return ff,U,ts
@njit
def rhs8(y,F,M,K,a,weights,om,ga,idx,pret):
    n=len(weights);q=y[:3];v=y[3:6];x=y[6:6+n];z=y[6+n:6+2*n];rad=np.zeros(3);rd=0.
    for j in range(n):
        rad[idx[j]]+=weights[j]*z[j];rd+=2*ga[j]*weights[j]*z[j]**2
    fh=K*q;fh[0]=hydro(q[0],K[0],a,0)[0];fr,U,ts=lines(q,pret)
    acc=(F-fh-fr-(D+Dr)*v-rad)/(M+Mr)
    out=np.zeros_like(y);out[:3]=v;out[3:6]=acc;out[6:6+n]=z;out[6+n:6+2*n]=v[idx]-2*ga*z-om**2*x;out[-2]=F@v;out[-1]=D*(v@v)+Dr@(v*v)+rd
    return out,Mr*acc+fr+Dr*v,ts
@njit
def en8(y,M,K,a,weights,om,pret):
    n=len(weights);q=y[:3];v=y[3:6];x=y[6:6+n];z=y[6+n:6+2*n]
    return .5*((M+Mr)@(v*v)+K[1:]@(q[1:]*q[1:])+weights@(z*z+om**2*x*x))+hydro(q[0],K[0],a,0)[1]+lines(q,pret)[1]
@njit
def run8(F,dt,M,K,a,weights,om,ga,idx,pret):
    n=len(weights);y=np.zeros(8+2*n);mx=np.zeros(5);minT=pret;slack=0;U=np.linalg.inv(station.T);minh=0.
    N=(len(F)-1)//2
    for j in range(N):
        k1,fr,ts=rhs8(y,F[2*j],M,K,a,weights,om,ga,idx,pret)
        k2,_,_=rhs8(y+.5*dt*k1,F[2*j+1],M,K,a,weights,om,ga,idx,pret);k3,_,_=rhs8(y+.5*dt*k2,F[2*j+1],M,K,a,weights,om,ga,idx,pret);k4,_,_=rhs8(y+dt*k3,F[2*j+2],M,K,a,weights,om,ga,idx,pret)
        mx[0]=max(mx[0],np.max(np.abs(U@fr)));mx[1]=max(mx[1],abs(y[0]));mx[2]=max(mx[2],np.max(ts));mx[3]=max(mx[3],abs(y[1]));mx[4]=max(mx[4],en8(y,M,K,a,weights,om,pret));minT=min(minT,np.min(ts));minh=min(minh,y[0]);slack+=np.min(ts)<=0.
        y+=dt/6*(k1+2*k2+2*k3+k4)
    res=abs(en8(y,M,K,a,weights,om,pret)-y[-2]+y[-1])/max(1.,abs(y[-2]));return np.concatenate((mx,np.array([minT,slack/N,minh,res])))
def main():
    f,F,M,K,a,weights,om,ga,idx=setup(0);rows=[]
    for T0,Hs in [(8.,6.),(12.,10.)]:
      S=spec(f,T0,Hs);rng=np.random.default_rng(121);amp=np.sqrt(S)*(rng.standard_normal(len(f))+1j*rng.standard_normal(len(f)))
      for dt in [.05,.025]:
        times=np.arange(round(1500*2/dt)+1)*dt/2;wave=(F*amp)@np.exp(-2j*np.pi*f[:,None]*times[None,:]);FF=np.c_[wave[0].real,wave[1].real,np.zeros(len(times))].copy()
        for pret in [5e5,1e6,1.5e6]:
          r=run8(FF,dt,M,K,a,weights,om,ga,idx,pret);row=dict(Hs=Hs,T=T0,dt=dt,pretension_N=pret,**dict(zip(['peak_lock_N','peak_heave_m','peak_line_N','peak_normalized_pitch_m','peak_energy_J','min_line_N','sampled_slack_fraction','min_heave_m','energy_residual'],map(float,r))));rows.append(row);print(row,flush=True)
    rng=np.random.default_rng(68);err=0.
    for _ in range(100):
      q=np.r_[rng.uniform(-1.,1.,2),0.];u=lines(q,5e5)[0];eps=1e-5
      v=np.array([(lines(q+eps*np.eye(3)[i],5e5)[1]-lines(q-eps*np.eye(3)[i],5e5)[1])/(2*eps) for i in [0,1]])
      err=max(err,float(np.max(abs(u[:2]-v))))
    (p/'mooring_v8.json').write_text(json.dumps(dict(rows=rows,gradient_max_absolute_N=err,scope='Symmetric locked two-coordinate reduced model, exact static tension-only lines; changes to pretension require rebalancing buoyancy. Hydrodynamic coefficients and effective mass held fixed for sensitivity only. Sampled extrema; no physical safety certificate.'),indent=2))
if __name__=='__main__':main()

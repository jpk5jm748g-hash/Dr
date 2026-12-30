"""Heat for carrying 5 kg with the linked rings when the slot follows the harness.
The field in the slot is that of the two charged pole faces (core of uniform flux density B0 behind the faces).
(a) flat slot, faces w x h, harness loop of radius a crossing it once; (b) ring-shaped slot along the whole harness.
Uniform current density J in the copper: lift F=J*int(B_r)dV, heat P=rho*J^2*V, so P=(Mg)^2*rho*V/(int B_r dV)^2."""
import numpy as np, json, sys
m=int(sys.argv[1]);re_,rm_,g0=1.72e-8,8960.,9.80665;lg=np.polynomial.legendre.leggauss;fill=.6
def rect(w,h,g,B0,pts):                    # field component across the slot of faces at -g/2 (+) and +g/2 (-), exact rectangle integral
    def one(x,y,z):                        # B_z of a uniformly charged rectangle, solid angle / 4 pi
        s=0
        for i,X in((1,w/2-x),(-1,-w/2-x)):
            for j,Y in((1,h/2-y),(-1,-h/2-y)):s=s+i*j*np.arctan2(X*Y,z*np.sqrt(X*X+Y*Y+z*z))
        return s/(4*np.pi)*B0
    x,y,z=pts.T;return one(x,y,z+g/2)+one(x,y,g/2-z)
def flat(w,h,g,B0,a,Mc,cr,M):              # copper section cr (radial) x cz with fill; loop centre so that the crossing lies in the slot
    A=Mc/rm_/(2*np.pi*a)/fill;cz=A/cr;t,wt=lg(200*m);u,wu=lg(8*m);S=0.
    for p,wp in zip(u,wu):
        for q,wq in zip(u,wu):
            r=a+p*cr/2;th=t*1.2;P=np.c_[r*np.sin(th),np.full_like(th,q*cz/2),r*np.cos(th)-a]
            S+=wp*wq/4*(rect(w,h,g,B0,P)*np.cos(th)*wt*1.2*r).sum()   # component of B across the wire
    return S,cz                            # m*T: effective B*l of one ring wire
def ring(h,g,B0,a,Mc,cr):
    V=Mc/rm_;A=V/(2*np.pi*a)/fill;cz=A/cr;ph=(np.arange(400*m)+.5)*2*np.pi/(400*m);zf,wf=lg(24*m);u,wu=lg(8*m);S=0.
    fl=B0*h*2*np.pi*a                      # same flux through both faces
    for p,wp in zip(u,wu):
        for q,wq in zip(u,wu):
            r=a+p*cr/2;z=q*cz/2;b=0.
            for s,R in((1,a-g/2),(-1,a+g/2)):
                dx=r-R*np.cos(ph)[:,None];dy=-R*np.sin(ph)[:,None];dz=z-(zf*h/2)[None,:];b+=s*fl*((dx/(dx*dx+dy*dy+dz*dz)**1.5).mean(0)*wf/2).sum()/(4*np.pi)
            S+=wp*wq/4*b*2*np.pi*r
    return S,cz
def row(kind,S,cz,a,Mc,M,**k):
    V=Mc/rm_;L=2*np.pi*a;Acu=V/L;GG=S*S/(re_*L/Acu);P=(M*g0)**2/GG;return dict(kind=kind,S_mT_m=S*1e3,copper_kg=Mc,bundle_z_mm=cz*1e3,G2_over_R=GG,heat_W=P,N_for_022=.22/S,R_at_022=.22**2/GG,I_at_022=M*g0/.22,**k)
rows=[]
for B0 in(.2,.4,1.):
  for g in(.012,.014):
    S,cz=flat(.05,.014,g,B0,.1,.49,g-.003,5.);rows.append(row('flat',S,cz,.1,.49,5.,B0=B0,gap_mm=g*1e3))
    S,cz=flat(.08,.02,g,B0,.1,.7,g-.003,5.);rows.append(row('flat80x20',S,cz,.1,.7,5.,B0=B0,gap_mm=g*1e3))
    S,cz=ring(.02,g,B0,.1,1.,g-.003);rows.append(row('ring',S,cz,.1,1.,5.,B0=B0,gap_mm=g*1e3))
print(json.dumps(dict(device='harness',refine=m,rows=rows),indent=1))

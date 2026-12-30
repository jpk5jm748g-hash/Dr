"""Linked rings of Table 18.1 with a slot in the source core under the harness crossing.
Outside a slotted, uniformly magnetized core the field is that of the two pole faces. dPhi/dz of the harness (2800 turns, square bundle)
for a vertical displacement, flux 2e-5 Wb, by direct sums."""
import numpy as np, json, sys
m=int(sys.argv[1]);Rc=.05;rho=np.sqrt(1e-4/np.pi);ah,d=.3427050983,.3027050983;Phi=2e-5;N=2800;side=np.sqrt(N*np.pi*.3e-3**2/4/.6)
xi=(Rc**2+d**2-ah**2)/(2*d);yi=np.sqrt(Rc**2-xi**2)
gr,wr=np.polynomial.legendre.leggauss(8*m);rr=rho*np.sqrt((gr+1)/2);ph=np.arange(16*m)*2*np.pi/(16*m)
def poles(c,t,g):
    a=np.array([-t[1],t[0],0]);z=np.array([0,0,1.]);D=np.array([r*(np.cos(f)*a+np.sin(f)*z) for r in rr for f in ph]);w=np.repeat(wr/2,len(ph))/len(ph)*Phi
    return np.vstack([c+D-g/2*t,c+D+g/2*t]),np.r_[w,-w]           # flux leaves the first face into the slot
def field(x,P,w):
    R=x[:,None]-P[None];r=np.linalg.norm(R,axis=2);return (w[None,:,None]*R/(4*np.pi*r[...,None]**3)).sum(1)
def wire(dy,dz,lift,n):
    th=np.pi+np.linspace(-1,1,n)*1.2;s=.5*(th[1:]+th[:-1]);R=ah+dy
    f=lambda t:np.c_[d+R*np.cos(t),R*np.sin(t),dz+lift*np.exp(-((R*np.sin(t)-yi)/.03)**2)-lift*np.exp(-((R*np.sin(t)+yi)/.03)**2)]
    return f(s),np.diff(f(th),axis=0)
gb,wb=np.polynomial.legendre.leggauss(4*m);res=dict(refine=m,bundle_side_mm=side*1e3,rows=[])
t1=np.array([-yi,xi,0])/Rc;t2=np.array([yi,xi,0])/Rc;c1=np.array([xi,yi,0]);c2=np.array([xi,-yi,0])
for gap in(.005,.01,.015,.02):
  P1=poles(c1,t1,gap);P2=poles(c2,t2,gap)
  for clear in(.001,.003):
    lift=rho+side/2+clear;v=np.zeros((2,3))
    for i in range(3):
        for a,wa in zip(gb,wb):
            for b,wc in zip(gb,wb):
                x,dl=wire(a*side/2,b*side/2+(i-1)*5e-4,lift,400*m)
                for k,PP in enumerate((P1,P2)):
                    B=field(x,*PP);v[k,i]+=N*wa*wc/4*float((B*np.cross([0,0,1.],dl)).sum())
    G1,G2=v[0,1],v[1,1];res['rows'].append(dict(gap_mm=gap*1e3,clear_mm=clear*1e3,centre_height_mm=lift*1e3,dPhidz_upper=float(G1),dPhidz_lower=float(G2),sum_abs=float(abs(G1)+abs(G2)),slope=[float((v[k,2]-v[k,0])/1e-3) for k in(0,1)]))
print(json.dumps(res,indent=1))

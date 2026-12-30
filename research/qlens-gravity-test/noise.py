"""Force-noise test of a classical mediator: two bodies, H = K x1 x2, units hbar = K = m = 1, trap so that the diagonal stiffness is 1 (band 0 < w^2 < 2).
Records y_i = x_i + n_i with S_x = 1/(4 beta) and back action beta contained in the force noise sigma.  Estimate of S_i from smooth test functions (no
boundary terms: the equation of motion is moved to the test function).  sigma = 0.5: quantum mediator; sigma = 1: the least noise a classical one can have."""
import numpy as np, json
beta=.25; dt=.04
def run(sig,N,runs,rng):
    T=N*2*np.pi/np.sqrt(2)*1.0; n=int(T/dt); t=(np.arange(n)+.5)*dt
    x=np.zeros((runs,2)); v=np.zeros((runs,2)); w=np.linspace(.12,1.36,int(N*1.24/np.sqrt(2)))
    s=np.pi*t/T; W=np.sin(s)**2; W1=2*np.sin(s)*np.cos(s)*np.pi/T; W2=2*(np.cos(s)**2-np.sin(s)**2)*(np.pi/T)**2; norm=np.sum(W**2)*dt
    acc=np.zeros((runs,2,len(w)),complex)
    for k in range(n):
        f=rng.normal(size=(runs,2))*np.sqrt(sig/dt); y=x+rng.normal(size=(runs,2))*np.sqrt(1/(4*beta)/dt)   # imprecision of the sample
        e=np.exp(1j*w*t[k]); g=W[k]*e; g2=(W2[k]+2j*w*W1[k]-w*w*W[k])*e
        acc+=dt*(y[:,:,None]*(g2+g)+y[:,::-1,None]*g)
        # leapfrog
        a=-x-x[:,::-1]+f; v+=a*dt; x=x+v*dt
    P=abs(acc)**2/norm; tot=P-(1/(4*beta))*((1-w*w)**2+1); return tot.mean(2), np.sqrt((P**2).mean(2)/len(w))
rng=np.random.default_rng(3)
for N in (150,625):
    for sig in (.5,1.):
        m,_=run(sig,N,200,rng); g=np.sqrt(np.clip(m[:,0],0,None)*np.clip(m[:,1],0,None))
        print('SIM',json.dumps(dict(N=N,sigma=sig,mean=m.mean(0).tolist(),std=m.std(0).tolist(),geo_mean=g.mean(),geo_std=g.std(),below=float((g<1).mean()),q=np.quantile(g,[.005,.05,.5,.95,.995]).tolist())),flush=True)
# numbers of the design
hb,G,kB,c=1.054571817e-34,6.6743e-11,1.380649e-23,299792458.; M=6.6464731e-27
for name,rho,r,gap in (('tungsten 5 cm',19250.,.05,.005),('tungsten 1 cm',19250.,.01,.001),('gold 0.23 mm (1 mg)',19300.,(3*1e-6/(4*np.pi*19300))**(1/3),2.3e-5)):
    m=4/3*np.pi*r**3*rho; d=2*r+gap; K=2*G*m*m/d**3; fg=np.sqrt(K/m)/2/np.pi
    P=beta*hb*K*c*c/(4*hb*2*np.pi*c/1.55e-6)
    row=dict(name=name,m=m,d=d,K=K,mHz=fg*1e3,force=np.sqrt(2*hb*K),acc=np.sqrt(2*hb*K)/m,days=625/(np.sqrt(2)*fg)/86400,laser_W=P,Sx=np.sqrt(2*hb/(4*beta*K)))
    for T in (4.,.01):
        drag=4*np.pi/3*r*r*(1+np.pi/8)*np.sqrt(8*M/(np.pi*kB*T)); row['p_%g'%T]=.25*hb*K/(2*kB*T*drag); row['gamma_%g'%T]=.25*hb*K/(2*kB*T*m)
    print('DES',json.dumps(row))

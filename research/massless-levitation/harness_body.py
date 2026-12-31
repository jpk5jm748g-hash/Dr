"""Body with six pickup loops in a linear static field: rank of the coupling matrix, full nonlinear motion with the circuits,
energy balance, and the dynamic mass read from the motion."""
import json,math
import numpy as np
R=.1;s=.04;N=100;A=s*s;M=5.;J=M*(2*R)**2/6;S=np.diag([-.2,-.8,1.]);B0=np.zeros(3)
r_w=2.5e-3;mu=4e-7*math.pi;L=N*N*2*mu*s/math.pi*(math.log(s/r_w)-.774);Rw=1.72e-8*N*4*s/(math.pi*(.25e-3)**2)
e=np.eye(3)
def loops(kind):
    q=[[(R*e[i],e[i],1.)] for i in range(3)]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        if kind=='radial':q.append([(R*e[j],e[j],1.),(-R*e[j],e[j],-1.)])
        else:q.append([(R*e[j],e[k],1.),(-R*e[j],e[k],-1.)])       # half loops at +-j with tangential normal k -> axis i
    return q
def flux(lp,X,Q,S,B0):return np.array([sum(c*N*A*(Q@n)@(B0+S@(X+Q@r)) for r,n,c in l) for l in lp])
def G(lp,X,Q,S,B0):
    g=np.zeros((6,6))
    for k,l in enumerate(lp):
        for r,n,c in l:
            m=Q@n;x=Q@r;B=B0+S@(X+x);g[k,:3]+=c*N*A*S@m;g[k,3:]+=c*N*A*(np.cross(m,B)+np.cross(x,S@m))
    return g
I=np.eye(3);O={'L':L,'Rw':Rw}
for kd in('radial','tangential'):
    for nm,SS,b in(('three',S,np.zeros(3)),('bias',S,np.array([.02,.03,-.01])),('axial',np.diag([-.5,-.5,1.]),np.zeros(3)),('skew',np.array([[.1,.4,.2],[.4,-.6,.3],[.2,.3,.5]]),np.array([.02,.03,-.01]))):
        O[kd+'_'+nm]=np.linalg.svd(G(loops(kd),np.zeros(3),I,SS,b),compute_uv=False).round(9).tolist()
lp=loops('tangential');g0=G(lp,np.zeros(3),I,S,B0);O['G']=np.diag(g0[:3,:3]).tolist()+[g0[3,3],g0[4,4],g0[5,5]]
# nonlinear motion: state X,V,Q,w,I,q ; circuits L dI/dt + R I + q/C = -dPhi/dt ; force G^T I
f0=5.;C=1/((2*math.pi*f0)**2*L)
def rhs(y,F):
    X,V=y[:3],y[3:6];Q=y[6:15].reshape(3,3);w=y[15:18];i=y[18:24];q=y[24:30];g=G(lp,X,Q,S,B0);u=np.concatenate([V,w]);f=g.T@i
    W=np.array([[0,-w[2],w[1]],[w[2],0,-w[0]],[-w[1],w[0],0]])
    return np.concatenate([V,(f[:3]+F)/M,(W@Q).ravel(),f[3:]/J,(-Rw*i-q/C-g@u)/L,i])
def run(F,T,h,y):
    n=int(round(T/h));H=0;wk=0;out=[]
    for k in range(n):
        t=k*h;a=rhs(y,F(t));b=rhs(y+h/2*a,F(t+h/2));c=rhs(y+h/2*b,F(t+h/2));d=rhs(y+h*c,F(t+h));z=y+h/6*(a+2*b+2*c+d)
        ym=(y+z)/2+h/8*(a-d);H+=h/6*Rw*(y[18:24]@y[18:24]+4*ym[18:24]@ym[18:24]+z[18:24]@z[18:24]);wk+=h/6*(F(t)@y[3:6]+4*F(t+h/2)@ym[3:6]+F(t+h)@z[3:6]);y=z;out.append(y.copy())
    return y,H,wk,np.array(out)
def en(y):return .5*M*y[3:6]@y[3:6]+.5*J*y[15:18]@y[15:18]+.5*L*y[18:24]@y[18:24]+.5/C*y[24:30]@y[24:30]
y=np.zeros(30);y[6:15]=I.ravel();y[3:6]=[.02,-.03,.05];y[15:18]=[.4,-.3,.5];E0=en(y);z,H,wk,o=run(lambda t:np.zeros(3),4.,2e-4,y)
O['energy']=dict(E0=E0,E=en(z),heat=H,residual=abs(en(z)+H-E0)/E0,tilt=float(np.degrees(np.arccos((np.trace(z[6:15].reshape(3,3))-1)/2))))
# dynamic mass along z from the forced motion at f : M + G^2 C/(1-w^2LC - i w R C)
def dm(f):
    w=2*math.pi*f;y=np.zeros(30);y[6:15]=I.ravel();n=12*max(4,int(8*f/1.));T=n/f if n/f<8 else round(8*f)/f;h=1/f/2000
    # ring down first by starting in the steady solution
    g=g0[2,2];m=M+g*g*C/(1-w*w*L*C-1j*w*Rw*C);Fa=.05;v=Fa/(-1j*w*m);x=v/(-1j*w);qh=-g*x*C/(1-w*w*L*C-1j*w*Rw*C);ih=-1j*w*qh
    y[2]=x.real;y[5]=v.real;y[20]=ih.real;y[26]=qh.real
    z,H,wk,o=run(lambda t:np.array([0,0,Fa*math.cos(w*t)]),6/f,h,y);k=2000;s=o[-4*k:,5];t=(np.arange(len(o))+1)[-4*k:]*h;vm=2*np.mean(s*np.exp(1j*w*t));return [f,(Fa/(-1j*w*vm)).real,m.real,(Fa/(-1j*w*vm)).imag,m.imag]
O['mass']=[dm(f) for f in(2.,4.,4.8,6.,10.)];O['C']=C
print('RESULT',json.dumps(O))

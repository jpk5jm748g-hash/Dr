#!/usr/bin/env python3
"""Numerical samples of the exact Jacobi-Anger modal projection of R109 trial.
The analytic projection, not an interpolating spline, has the theorem's residual bound.
Special-function sampling is diagnostic, not a directed enclosure of each node.
"""
from r109_full_gram import *
name='RF_SUB128';N=128;a=.025;L=.01;T=.104;k=2*pi*30e9/299792458;alpha=.3;beta=.5;delta=.03;n=np.arange(-N//2,N//2)
with np.load(O/(name+'_FROZEN_POLARIZATION.npz')) as d:
 grid=np.zeros((3,N**3),complex);grid[:,d['mask_flat_index']]=d['polarization_samples'];grid=grid.reshape((3,N,N,N))
p=np.fft.fftshift(fft(grid,(1,2,3))/N**3,axes=(1,2,3));del grid
ph=cis(-2*pi*n*(-.5+.5/N));p*=ph[None,:,None,None]*ph[None,None,:,None]*ph[None,None,None,:]
qx=2*pi*(n+.5)/T;Q=np.ix_(qx,qx,qx);q=np.sqrt(sum(x*x for x in Q));R=T/2
kinc=k*np.array([alpha,0,np.sqrt(1-alpha*alpha)]);c=-beta/(1+1j*delta);f=pi*a*a*L/T**3
R1,_=radial(n,n,F('.025'),F('.104'),F(1,2)-F(30_000_000_000,299792458)*F('.104')*F('.3'),F(1,2));zi=sinc((qx-kinc[2])*L/2)
with np.load(O/(name+'_TWO_SOURCE_RAW.npz')) as d:w=d['weights']
p*=w[0];p[1]+=w[1]*c*f*R1[:,:,None]*zi[None,None,:]
def I(t):x=t*R/2;return R*cis(x)*sinc(x)
h=(I(k+q)-I(k-q))/(2j*q);dot=sum(Q[i]*p[i] for i in range(3));t=np.empty_like(p)
for i in range(3):t[i]=h*(k*k*p[i]-Q[i]*dot)
del h,dot,p,q
r=(np.arange(20)+.5)*a/20;z=-L/2+(np.arange(16)+.5)*L/16;orders=np.arange(-12,14);x,y=np.meshgrid(qx,qx,indexing='ij');rho=np.sqrt(x*x+y*y).ravel();theta=np.arctan2(y,x).ravel();rho2=((2*n[:,None]+1)**2+(2*n[None,:]+1)**2).ravel();uniq,inv=np.unique(rho2,return_inverse=True);rv=pi/T*np.sqrt(uniq)
Z=cis(qx[:,None]*z[None,:]);Tz=(t.reshape(3,N*N,N)@Z);del t
# m cylindrical coefficients need Cartesian m-1,m+1 and m.
cart={}
for m in range(orders[0]-1,orders[-1]+2):
 B=special.jv(m,r[:,None]*rv[None,:])[:,inv]*(1j**int(m))*np.exp(-1j*m*theta)[None,:]
 A=np.array([B@Tz[i] for i in range(3)]);A[1]+=(1j**int(m))*special.jv(m,kinc[0]*r[:,None])*np.exp(1j*kinc[2]*z[None,:]);cart[m]=A
modal=[]
for m in orders:
 a0,b0=cart[m-1],cart[m+1];modal.append([(a0[0]+b0[0])/2+(a0[1]-b0[1])/(2j),-(a0[0]-b0[0])/(2j)+(a0[1]+b0[1])/2,cart[m][2]])
modal=np.array(modal)
# Independent sampled angular transform at one actual radial/axial node.
ir,iz=10,7;ph=np.arange(1024)*2*pi/1024;vals=[]
for i in range(0,len(ph),32):
 pp=ph[i:i+32];B=np.exp(1j*r[ir]*(np.cos(pp)[:,None]*x.ravel()[None,:]+np.sin(pp)[:,None]*y.ravel()[None,:]));v=B@Tz[:,:,iz].T;v[:,1]+=np.exp(1j*(kinc[0]*r[ir]*np.cos(pp)+kinc[2]*z[iz]));vals.extend(v)
v=np.array(vals);pol=np.array([v[:,0]*np.cos(ph)+v[:,1]*np.sin(ph),-v[:,0]*np.sin(ph)+v[:,1]*np.cos(ph),v[:,2]]);check=(np.fft.fft(pol,axis=1)/len(ph))[:,orders%len(ph)].T;er=float(np.max(abs(check-modal[:,:,ir,iz])));assert er<1e-10
np.savez_compressed(O/'R109_RF26_ANALYTIC_PROJECTION_SAMPLES.npz',m_orders=orders,E_r=modal[:,0],E_phi=modal[:,1],E_z=modal[:,2],radius_nodes_m=r,z_nodes_m=z,trial_weights=w,spot_check_dft=check,spot_check_indices=[ir,iz],sample_enclosure_certified=False)
res={'scope':'Jacobi-Anger formula sampled on 20x16 grid, exact modal trial defined by analytic formula; samples are diagnostic, not a certified spline','mode_count':len(orders),'spot_check_max_complex_difference':er,'target_pass':False}
(O/'R109_RF26_PROJECTION.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))

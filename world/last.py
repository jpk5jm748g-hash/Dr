"""Tests: road to zero nuclear weapons; the end is not fate."""
import numpy as np
r=np.random.default_rng(5);b=0
for _ in range(20000):
    q,G,D=r.uniform(.02,.9),r.uniform(.1,100),r.uniform(.1,5);t=np.log(1+G/D)/np.log(1/(1-q))
    for T in(max(0,int(np.floor(t))-0),int(np.floor(t))+1):u=(1-q)**T;b+=(u*G-(1-u)*D<=1e-12)!=(T>=t-1e-12)
    g,L=r.uniform(.1,5,2);p=r.uniform(g/(g+L),1);b+=(1-p)*g-p*L>1e-12
print('road to zero: 20000 cases, %d violations; example q=1/2, G/D=100: %.2f months'%(b,np.log(101)/np.log(2)))
q,G,D,T=.5,100,1,7;x=r.random((10**6,T))<q;s=~x.any(1);print('  simulated worth of secret building in 7 months: %.3f deposits'%np.where(s,G,-D).mean())
b=0
for _ in range(5000):
    h0,a=r.uniform(0,.3),r.uniform(.01,.9);p=np.prod(1-h0*(1-a)**np.arange(4000));b+=p<1-h0/a-1e-9
    eta,pi=r.uniform(1e-6,.2),r.uniform(.01,.95);t=np.arange(3000);k=np.ceil((np.log(1/eta)+(t+1)*np.log(2))/np.log(1/pi));b+=1-np.prod(1-pi**k)>eta+1e-12
print('survival: 5000 cases, %d violations'%b)
n=200000;alive=np.ones(n,bool);eta,pi=.05,.3
for t in range(60):
    k=int(np.ceil((np.log(1/eta)+(t+1)*np.log(2))/np.log(1/pi)));alive&=~(r.random((n,k))<pi).all(1) if k<40 else True
print('  simulated: chance that all places are ever lost %.4f, bound %.2f'%(1-alive.mean(),eta))
print('  constant danger of one in a thousand a year: chance to live 10000 years %.2e'%(.999**10000))
from math import comb,exp
b=0
for _ in range(20000): # option to give up, repeated tries; keys
    q,G,D=r.uniform(.02,.9),r.uniform(.1,100),r.uniform(.1,5);T=int(r.integers(1,60));V=G
    for _k in range(T):V=max(0,(1-q)*V-q*D)
    u=(1-q)**T;b+=(V>1e-12)!=(u*G-(1-u)*D>1e-12) and abs(u*G-(1-u)*D)>1e-9
for _ in range(1500):
    N=int(r.integers(3,60));bb,th,a=np.sort(r.uniform(0,1,3));m=int(np.ceil(th*N));P=lambda p:sum(comb(N,k)*p**k*(1-p)**(N-k) for k in range(m,N+1))
    b+=1-P(a)>exp(-2*N*(a-th)**2)+1e-12;b+=P(bb)>exp(-2*N*(th-bb)**2)+1e-12
print('giving up, trying again, keys: %d violations'%b)
b=0
for _ in range(300):
    pi,K=r.uniform(.2,.8),int(r.integers(1,5));t=r.geometric(pi**K,40000).mean();b+=t<.97*pi**-K
print('few places: %d violations'%b);t=np.arange(10**6);print('danger 1/(t+2): chance to live a million years %.1e; danger 1/(t+2)^2: %.4f'%(np.prod(1-1/(t+2.)),np.prod(1-1/(t+2.)**2)))

exec(open('mocktest.py').read().split("Z={}")[0])
def ci2(f,edges,n=40):
    x,wt=np.polynomial.legendre.leggauss(n); tot=0
    for u,v in zip(edges[:-1],edges[1:]):
        tot+=sum(wt*np.array([f((u+v)/2+(v-u)/2*xx,True) for xx in x]))*(v-u)/2
    return tot
T=M['T']; e=np.concatenate([np.linspace(0,0.1,400),np.linspace(0.1,T,1200)[1:]])
Z=lambda D: M['pre']*(ci2(M['f_theta'](D),np.linspace(0,np.pi/2,50))+ci2(M['f_t'](D),e))
Z11=Z(0); print('Z11',Z11)
for D in [5,10,20,40]:
    Z21=Z(D); o=optima(Z11,Z21,np.sqrt)
    print(D,'%.7f %.5f'%(Z21.real,Z21.imag),' '.join('%s=%.7g'%(k,v) for k,v in o.items()), 'L*=%.7f'%(o['x_star']/M['w']))

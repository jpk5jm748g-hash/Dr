"""Continuous search for the best positions of three devices inside a circular site (common controller), then an enclosure of the optimum found.
usage: R start_index minutes. Starts from the best triangles of the interaction model (search.py), sides given in S. Simplex search over all six coordinates; positions outside the site are projected, spacing below 26 m is penalized."""
import sys,time,numpy as np,layout as L,enclose
R,k,mins=float(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); pw=1-L.cnt.sum()/L.tot; T0=time.time()
rim=lambda *t:np.array([[R*np.cos(np.radians(x)),R*np.sin(np.radians(x))] for x in t])
S={28.8675135:[(47.151,47.153,26.187),(47.259,47.204,26.177),(46.5,46.5,26.6)],46.1880215:[(64.75,65.11,89.27)]}[R]
iso=L.solve([(0.,0.)],12,[0.]); cache={}; warm=[(278000.,246000.)]
def proj(x):
    p=x.reshape(3,2).copy(); r=np.hypot(p[:,0],p[:,1]); return p*np.minimum(1,R/np.maximum(r,1e-9))[:,None]
def energy(p):
    m=L.model([tuple(q) for q in p],12,iso); b=L.optimum(m,3); return b,m
def f(x):
    p=proj(x); d=min(np.hypot(*(p[a]-p[b])) for a,b in((0,1),(0,2),(1,2)))
    if d<25.99: return 1e3*(25.99-d)
    b,m=energy(p); q=(b[0],p.copy(),b[1]); 
    if 'best' not in cache or q[0]>cache['best'][0]: cache['best']=q; print('IMPROVE %.4f'%q[0],np.round(p,3).tolist(),'t %.0f'%(time.time()-T0),flush=True)
    cache['n']=cache.get('n',0)+1; return -b[0]
def tri(a,b,c):
    q=np.array([[0,0],[c,0],[(a*a-b*b+c*c)/(2*c),0]]);q[2,1]=np.sqrt(a*a-q[2,0]**2);u=(a*a+c*c-b*b)
    # circumcentre
    A=2*np.array([q[1],q[2]]);o=np.linalg.solve(A,[(q[1]**2).sum(),(q[2]**2).sum()]);return q-o
x0=tri(*S[k]).ravel(); X=[x0]+[x0+np.eye(6)[i]*(3. if i%2 else -3.) for i in range(6)]; F=[f(x) for x in X]
while time.time()-T0<60*mins:
    o=np.argsort(F); X=[X[i] for i in o]; F=[F[i] for i in o]
    if max(np.abs(X[i]-X[0]).max() for i in range(1,7))<.05: break
    c=np.mean(X[:-1],0); xr=2*c-X[-1]; fr=f(xr)
    if fr<F[0]:
        xe=3*c-2*X[-1]; fe=f(xe); X[-1],F[-1]=(xe,fe) if fe<fr else (xr,fr)
    elif fr<F[-2]: X[-1],F[-1]=xr,fr
    else:
        xc=.5*(c+(xr if fr<F[-1] else X[-1])); fc=f(xc)
        if fc<min(fr,F[-1]): X[-1],F[-1]=xc,fc
        else:
            for i in range(1,7): X[i]=.5*(X[0]+X[i]); F[i]=f(X[i])
e,p,c=cache['best']; b,m=energy(p); u,n=enclose.enclose(m,b[0],L.HG,pw); a=np.degrees(np.arctan2(p[:,1],p[:,0]))
print('FINAL R %g start %d lower %.4f upper %.4f D %.0f I %.0f radii %s angles %s evals %d'%(R,k,b[0],u,*b[1],np.round(np.hypot(p[:,0],p[:,1]),3).tolist(),np.round(a%360,2).tolist(),cache['n']))

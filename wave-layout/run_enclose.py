"""Enclosure of the annual optimum (one common controller) of every layout of a site. usage: R step shard nshards ; step 15: all layouts of layout.py; step 7.5: the additional rim triangles only"""
import sys,time,numpy as np,layout as L,enclose
R,st,sh,ns=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); pw=1-L.cnt.sum()/L.tot
if st==15: S=L.layouts(R)
else:
    n=round(360/st); S=[]
    for a in range(1,n):
        for b in range(a,n):
            c=n-a-b
            if c>=b and 2*R*np.sin(np.pi*a/n)>=25.99 and (a%2 or b%2): S.append(('rim %g %g %g'%(a*st,b*st,c*st),[(R*np.cos(np.radians(x)),R*np.sin(np.radians(x))) for x in(0,a*st,(a+b)*st)]))
iso=L.solve([(0.,0.)],12,[0.]); print('N',len(S),flush=True)
for name,pos in S[sh::ns]:
    t=time.time(); m=L.model(pos,12,iso); b=L.optimum(m,3); u,k=enclose.enclose(m,b[0],L.HG,pw)
    print('ENCLOSE R %g %s lower %.4f upper %.4f D %.0f I %.0f boxes %d t %.0f'%(R,name,b[0],u,*b[1],k,time.time()-t),flush=True)

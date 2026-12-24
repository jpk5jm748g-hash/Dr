# One shard: certify full rank of the gauge-reduced Jacobian at depth N+1 for each N in the given list.
import sys, json, time
from rank109b import jacobian, lu_full_rank
Ns=[int(a) for a in sys.argv[1].split(',')]; deadline=time.time()+float(sys.argv[2]) if len(sys.argv)>2 else 1e18
res=[]
for N in Ns:
    t=time.time(); J,q,w=jacobian(N,1); ok,d=lu_full_rank(J,q)
    res.append(dict(N=N,q=q,w=w,seed=1,fullrank=bool(ok),det=int(d) if ok else None,sec=round(time.time()-t,1)))
    json.dump(res,open(f'res_{Ns[0]}.json','w'),indent=1); print(res[-1],flush=True)
    if time.time()>deadline: break

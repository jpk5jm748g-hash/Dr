"""V10 private exact search. Unknown is not UNSAT. Budget is at most G."""
import argparse,itertools,json,time,hashlib,pathlib
import z3 as z
p=argparse.ArgumentParser();p.add_argument("--case",type=int,default=1);p.add_argument("--ms",type=int,default=120000);p.add_argument("--mode",choices=["gray8","word18","word19"],default="gray8");a=p.parse_args()
if a.mode=="gray8":
    Cs=[c for c in itertools.permutations(range(4)) if c<tuple(2*(x&1)+(x>>1) for x in c)]
    C=Cs[a.case];E=lambda x:C[x%4]+4*C[x//3]
    xs=[(C[h]+4*E(b),C[(h+4*(b%3))//3]) for b in range(12) for h in range(4)]
    n=6;m=2;G=8
else:
    xs=[(x+16*y,(x//3)+4*(x%3)+16*((y//3)+4*(y%3))) for x,y in itertools.product(range(12),repeat=2)]
    n=m=8;G=int(a.mode[-2:])
N=len(xs);M=(1<<N)-1
L=[0,M]+[sum(((x>>i)&1)<<j for j,(x,y) in enumerate(xs)) for i in range(n)]
T=[sum(((y>>i)&1)<<j for j,(x,y) in enumerate(xs)) for i in range(m)]
w=(len(L)+G-1).bit_length()
S=z.SolverFor("QF_BV");S.set(timeout=a.ms)
V=[z.BitVecVal(x,N) for x in L];ops=[]
def sel(a,V):
    t=V[-1]
    for i in range(len(V)-2,-1,-1):t=z.If(a==i,V[i],t)
    return t
for i in range(G):
    x,y=z.BitVecs(f"a{i} b{i}",w);op=z.BitVec(f"op{i}",2);g=z.BitVec(f"g{i}",N)
    S.add(z.ULT(x,y),z.ULE(y,len(V)-1),z.ULE(op,2))
    u,v=sel(x,V),sel(y,V);S.add(g==z.If(op==0,u&v,z.If(op==1,u|v,u^v)))
    V.append(g);ops.append((x,y,op))
for t in T:S.add(z.Or(*[v==t for v in V]))
base=f"{a.mode}_{a.case}";pathlib.Path(base+".smt2").write_text(S.to_smt2())
t=time.monotonic();r=S.check()
rec=dict(mode=a.mode,case=a.case,gates=G,rows=N,solver=z.get_version_string(),status=str(r),elapsed_s=time.monotonic()-t)
if r==z.sat:
    model=S.model();ops=[[model.eval(x,model_completion=True).as_long() for x in op] for op in ops];values=L[:]
    for x,y,o in ops:values.append((values[x]&values[y],values[x]|values[y],values[x]^values[y])[o])
    assert all(x in values for x in T);rec.update(ops=ops,outputs=[values.index(x) for x in T],verified=True)
elif r==z.unknown:rec["reason"]=S.reason_unknown()
pathlib.Path(base+".json").write_text(json.dumps(rec,indent=2)+"\n");print(json.dumps(rec),flush=True)

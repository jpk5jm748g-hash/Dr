"""Private exact two-word synthesis: every one of the 144 valid inputs.
Budget is AT MOST g: unused or duplicate gates may pad a smaller circuit.
SAT is independently evaluated; UNKNOWN is never an UNSAT claim.
"""
import argparse, itertools, json, time
import z3 as z
p=argparse.ArgumentParser();p.add_argument("gates",type=int);p.add_argument("--ms",type=int,default=180000);a=p.parse_args()
G=a.gates;xs=list(itertools.product(range(12),repeat=2));N=len(xs);M=(1<<N)-1
L=[0,M]+[sum(((x[i//4]>>(i%4))&1)<<j for j,x in enumerate(xs)) for i in range(8)]
T=[sum(((((x[i//4]//3)|((x[i//4]%3)<<2))>>(i%4))&1)<<j for j,x in enumerate(xs)) for i in range(8)]
w=(len(L)+G-1).bit_length()
def select(i,v):
    out=v[-1]
    for j in range(len(v)-2,-1,-1):out=z.If(i==j,v[j],out)
    return out
s=z.SolverFor("QF_BV");s.set(timeout=a.ms)
v=[z.BitVecVal(x,N) for x in L];ops=[]
for i in range(G):
    x,y=z.BitVecs(f"a{i} b{i}",w);op=z.BitVec(f"op{i}",2);g=z.BitVec(f"g{i}",N)
    s.add(z.ULT(x,y),z.ULE(y,len(v)-1),z.ULE(op,2))
    u,b=select(x,v),select(y,v)
    s.add(g==z.If(op==0,u&b,z.If(op==1,u|b,u^b)))
    v.append(g);ops.append((x,y,op))
for t in T:s.add(z.Or(*[q==t for q in v[len(L):]]))
open(f"word_{G}.smt2","w").write(s.to_smt2())
start=time.monotonic();r=s.check();record=dict(gates=G,domain=N,solver=z.get_version_string(),status=str(r),seconds=time.monotonic()-start)
if r==z.sat:
    m=s.model();o=[[m.eval(q,model_completion=True).as_long() for q in triple] for triple in ops];masks=L[:]
    for x,y,op in o:masks.append((masks[x]&masks[y],masks[x]|masks[y],masks[x]^masks[y])[op])
    assert all(t in masks for t in T);record["ops"]=o;record["outputs"]=[masks.index(t) for t in T];record["valid_rows"]=N
elif r==z.unknown:record["reason"]=s.reason_unknown()
open(f"word_{G}.json","w").write(json.dumps(record,indent=2)+"\n")
print(json.dumps(record),flush=True)

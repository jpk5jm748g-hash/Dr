"""drops of every size between breakup and x=22 D: sat.py out.txt"""
import sys,collections,math
D=collections.defaultdict(list)
for l in open(sys.argv[1]):
    if l[0]=='D':
        t,j,v,x,u,a,b=l.split()[1:];D[float(t)].append((float(a),float(b),float(v),float(x),float(u)))
T=[t for t in sorted(D) if t>max(D)-(float(sys.argv[4]) if len(sys.argv)>4 else 20)];d=lambda v:(6*v/math.pi)**(1/3)
print('SAT times',len(T),'from',T[0],'to',T[-1])
X0,X1=(float(sys.argv[2]),float(sys.argv[3])) if len(sys.argv)>3 else (17.,22.)
m=[(d(v),u,v) for t in T for a,b,v,x,u in D[t] if a>.2 and X0<x<X1 and d(v)>1.2];f=0.697019/math.pi
if m:
    print('SAT main n %d d %.4f min %.4f max %.4f speed %.4f; volume per period %.4f of inflow'%(len(m),sum(q[0] for q in m)/len(m),min(q[0] for q in m),max(q[0] for q in m),sum(q[1] for q in m)/len(m),sum(q[2] for q in m)/len(m)*f/(math.pi/4)))
L=[max([b for a,b,v,x,u in D[t] if a<.2] or [0]) for t in T];print('SAT breakup %.3f min %.3f max %.3f'%(sum(L)/len(L),min(L),max(L)))
for lo in range(9,22):
    h=collections.Counter()
    for t in T:
        for a,b,v,x,u in D[t]:
            if a>.2 and lo<=x<lo+1 and d(v)>.1:h[round(d(v)*10)/10]+=1
    print('SAT x',lo,sorted(h.items()))
# life of small drops
s=[(t,round(x,2),round(d(v),3),round(u,3)) for t in T for a,b,v,x,u in D[t] if a>.2 and .1<d(v)<1.2]
print('SAT small',len(s),s[:60])
# volume passing x=20 per time from main drops
P=[];pr=None
for t in T:
    c=sum(v for a,b,v,x,u in D[t] if a>20);P.append((t,round(c,4)))
print('SAT main sizes',sorted(collections.Counter(round(d(v),2) for t in T for a,b,v,x,u in D[t] if a>.2 and d(v)>1.2).items()))

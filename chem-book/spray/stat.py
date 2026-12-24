import sys,collections,math
D=collections.defaultdict(list)
for l in open(sys.argv[1]):
    if l[0]=='D':
        t,j,v,x,u,a,b=l.split()[1:];D[float(t)].append((float(a),float(b),float(v),float(x),float(u)))
T=sorted(D);lb=[]
for t in T:
    r=sorted(D[t]);lb.append((t,r[0][1] if r[0][0]<.2 else 0.))
late=[x for t,x in lb if t>T[-1]-15];print('STAT breakup length mean %.3f min %.3f max %.3f'%(sum(late)/len(late),min(late),max(late)),'tend',T[-1])
dr=[]
for t in T:
    if t>T[-1]-15:
        for a,b,v,x,u in D[t]:
            if a>.2 and 17<x<22:dr.append(((6*v/math.pi)**(1/3),x,u))
m=[d for d in dr if d[0]>1.2];s=[d for d in dr if .15<d[0]<=1.2];f=lambda q:'%d mean %.4f min %.4f max %.4f'%(len(q),sum(d[0] for d in q)/len(q),min(d[0] for d in q),max(d[0] for d in q)) if q else 'none'
print('STAT main',f(m));print('STAT satellite',f(s));print('STAT speed',sum(d[2] for d in m)/max(1,len(m)))

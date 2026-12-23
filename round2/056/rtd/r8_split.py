"""Exact parameter subdivision of high R7 rectangles; each subbox inherits all parent results."""
import r6_crossing as c6,r7_cross as c7
from r5_global import Q
import json,sys
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data';p6=json.load(open(D/'r6_crossing.json'))['rows'];p7=json.load(open(D/'r7_cross.json'))['rows'];p8=json.load(open(D/'r8_range.json'));rangebounds={r['index']:Q(r['upper_exact']) for r in p8['groups']};old=[min(Q(r['upper_exact']),rangebounds.get(i,Q(1))) for i,r in enumerate(p7)];file=D/'r8_split.json'
def children(k):
 r=p7[k];a,b=map(Q,r['Vs']);c,d=map(Q,r['Gr_mS']);x=(a+b)/2;y=(c+d)/2
 return [(l,h,s,t) for l,h in [(a,x),(x,b)] for s,t in [(c,y),(y,d)]]
def parents(k):
 r={x['case']:Q(x['eta_exact']) for x in p6[k]['cases']};
 if p7[k]['method']=='R7 weighted':r['cross']=min(r['cross'],Q(p7[k]['cross_exact']))
 return {k2:min(old[k],r.get(k2,old[k])) for k2 in ['min_ge_a','max_le_b','cross']}
def solve(k):
 cs=[];pa=parents(k)
 for a,b,c,d in children(k):
  ca=[c6.solve(a,b,c,d,s,pa[s]) for s in pa];top=max(Q(z['eta_exact']) for z in ca);r=dict(Vs=list(map(str,[a,b])),Gr_mS=list(map(str,[c,d])),cases=ca,upper_exact=str(top));w=c7.solve(r);r['weighted']=w;r['upper_exact']=w['upper_exact'];cs.append(r)
 return dict(index=k,children=cs,upper_exact=str(max(Q(x['upper_exact']) for x in cs)))
def replay(x):
 b=old.copy();seen=set();count=0
 for group in x['groups']:
  k=group['index'];assert k not in seen;seen.add(k);pa=parents(k);tops=[];assert len(group['children'])==4
  for row,(v0,v1,g0,g1) in zip(group['children'],children(k)):
   assert row['Vs']==list(map(str,[v0,v1])) and row['Gr_mS']==list(map(str,[g0,g1]));cs={}
   assert {r['case'] for r in row['cases']}==set(pa)
   for r in row['cases']:
    s=r['case'];eta=Q(r['eta_exact']);assert eta<=pa[s]
    if r['method']=='inherited':assert eta==pa[s]
    else:
     assert r['method']=='R6 crossing';w=list(map(Q,r['weights_exact']));assert w[0]==eta and min(w[:-1])>=0;m=c6.verify(w,list(c6.tensors(v0,v1,g0,g1,s=='cross')),c6.mask(s));assert m==Q(r['minimum_exact']) and m>=0;count+=1
    cs[s]=eta
   top=max(cs.values());r=row['weighted'];assert Q(r['prior'])==top
   if r['method']=='R6 inherited':assert Q(r['upper_exact'])==top
   else:
    assert r['method']=='R7 weighted';H=[list(map(Q,h)) for h in r['profiles']];w=list(map(Q,r['weights_exact']));assert all(min(h)>=0 and len(h)==c7.nb for h in H);assert w[0]==Q(r['cross_exact']) and len(w)==5+len(H) and min(w[:-1])>=0;m=c7.verify(w,list(c7.tensors(v0,v1,g0,g1,H)));assert m==Q(r['minimum_exact']) and m>=0;top=max(w[0],cs['min_ge_a'],cs['max_le_b']);count+=1
   assert Q(row['upper_exact'])==Q(r['upper_exact'])==top;tops.append(top)
  assert max(tops)==Q(group['upper_exact'])<=b[k];b[k]=max(tops)
 assert max(b)==Q(x['upper_exact']);return dict(new_certificates=count,refined_parent_boxes=len(seen),total_parent_boxes=len(b),upper_exact=str(max(b)),upper_percent=float(100*max(b)))
if __name__=='__main__':
 if '--replay' in sys.argv:
  r=replay(json.load(open(file)));json.dump(r,open(D/'r8_split_replay.json','w'),indent=2);print(r);sys.exit()
 out=[];b=old.copy()
 for k in sorted(range(len(b)),key=lambda k:b[k],reverse=True)[:int(sys.argv[1])]:
  q=solve(k);out.append(q);b[k]=Q(q['upper_exact']);file.write_text(json.dumps(dict(groups=out,upper_exact=str(max(b))),indent=2));print(k,float(old[k]),float(b[k]),float(max(b)),flush=True)

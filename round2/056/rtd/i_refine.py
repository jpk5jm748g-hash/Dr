"""Group I continuation of the R8 subdivision (paper 056).
Leaves = R8 leaves. Repeatedly split the current worst leaf into 4 midpoint children,
each child inherits the parent's proven case bounds and tries new R6-crossing and R7-weighted
certificates.  Acceptance only via exact rational Bernstein verification (c6.verify / c7.verify).
Run: python3 i_refine.py NSPLITS   (appends to ../data/i_refine.json);  --replay re-verifies all.
"""
import sys,json,time
import r6_crossing as c6, r7_cross as c7
from r5_global import Q
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'; OUT=D/'i_refine.json'
p6=json.load(open(D/'r6_crossing.json'))['rows'];p7=json.load(open(D/'r7_cross.json'))['rows']
p8=json.load(open(D/'r8_range.json'));rb={r['index']:Q(r['upper_exact']) for r in p8['groups']}
sp=json.load(open(D/'r8_split.json'))
def casebounds_parent(k):
 old=min(Q(p7[k]['upper_exact']),rb.get(k,Q(1)))
 r={x['case']:Q(x['eta_exact']) for x in p6[k]['cases']}
 if p7[k]['method']=='R7 weighted':r['cross']=min(r['cross'],Q(p7[k]['cross_exact']))
 return {s:min(old,r.get(s,old)) for s in ['min_ge_a','max_le_b','cross']},old
def casebounds_row(row):
 cs={r['case']:Q(r['eta_exact']) for r in row['cases']};w=row['weighted']
 if w['method']=='R7 weighted':cs['cross']=min(cs['cross'],Q(w['cross_exact']))
 up=Q(row['upper_exact']);return {s:min(up,cs[s]) for s in cs},up
def initial_leaves():
 L=[];split={g['index']:g for g in sp['groups']}
 for k in range(len(p7)):
  if k in split:
   for ch in split[k]['children']:
    cb,up=casebounds_row(ch);L.append(dict(Vs=ch['Vs'],Gr_mS=ch['Gr_mS'],cb={s:str(v) for s,v in cb.items()},up=str(up),src='r8split:%d'%k))
  else:
   cb,up=casebounds_parent(k);L.append(dict(Vs=p7[k]['Vs'],Gr_mS=p7[k]['Gr_mS'],cb={s:str(v) for s,v in cb.items()},up=str(up),src='r7/r8range:%d'%k))
 return L
def kids(Vs,Gr):
 a,b=map(Q,Vs);c,d=map(Q,Gr);x=(a+b)/2;y=(c+d)/2
 return [(l,h,s,t) for l,h in [(a,x),(x,b)] for s,t in [(c,y),(y,d)]]
def split(leaf):
 pa={s:Q(v) for s,v in leaf['cb'].items()};up=Q(leaf['up']);out=[]
 for a,b,c,d in kids(leaf['Vs'],leaf['Gr_mS']):
  ca=[c6.solve(a,b,c,d,s,pa[s]) for s in ['min_ge_a','max_le_b','cross']]
  top=max(Q(z['eta_exact']) for z in ca)
  r=dict(Vs=list(map(str,[a,b])),Gr_mS=list(map(str,[c,d])),cases=ca,upper_exact=str(top))
  w=c7.solve(r);r['weighted']=w;r['upper_exact']=w['upper_exact'];out.append(r)
 return out
def leaf_of(row):
 cb,up=casebounds_row(row);return dict(Vs=row['Vs'],Gr_mS=row['Gr_mS'],cb={s:str(v) for s,v in cb.items()},up=str(up),src='i')
def replay(X):
 L=initial_leaves();cnt=0
 for st in X['steps']:
  j=next(i for i,l in enumerate(L) if l['Vs']==st['Vs'] and l['Gr_mS']==st['Gr_mS']);par=L.pop(j);pa={s:Q(v) for s,v in par['cb'].items()}
  assert len(st['children'])==4
  for row,(v0,v1,g0,g1) in zip(st['children'],kids(par['Vs'],par['Gr_mS'])):
   assert row['Vs']==list(map(str,[v0,v1])) and row['Gr_mS']==list(map(str,[g0,g1]));cs={}
   for r in row['cases']:
    s=r['case'];eta=Q(r['eta_exact']);assert eta<=pa[s]
    if r['method']=='inherited':assert eta==pa[s]
    else:
     w=list(map(Q,r['weights_exact']));assert w[0]==eta and min(w[:-1])>=0
     m=c6.verify(w,list(c6.tensors(v0,v1,g0,g1,s=='cross')),c6.mask(s));assert m>=0;cnt+=1
    cs[s]=eta
   assert set(cs)=={'min_ge_a','max_le_b','cross'}
   top=max(cs.values());r=row['weighted']
   if r['method']=='R7 weighted':
    H=[list(map(Q,h)) for h in r['profiles']];w=list(map(Q,r['weights_exact']));assert all(min(h)>=0 and len(h)==c7.nb for h in H)
    assert w[0]==Q(r['cross_exact']) and len(w)==5+len(H) and min(w[:-1])>=0
    m=c7.verify(w,list(c7.tensors(v0,v1,g0,g1,H)));assert m>=0;cnt+=1;top=max(w[0],cs['min_ge_a'],cs['max_le_b'])
   assert Q(row['upper_exact'])==top;L.append(leaf_of(row))
 U=max(Q(l['up']) for l in L);return dict(certificates=cnt,splits=len(X['steps']),leaves=len(L),upper_exact=str(U),upper_percent=float(100*U))
if __name__=='__main__':
 if '--replay' in sys.argv:
  r=replay(json.load(open(OUT)));print(r);json.dump(r,open(D/'i_refine_replay.json','w'),indent=2);sys.exit()
 X=json.load(open(OUT)) if OUT.exists() else dict(steps=[])
 L=initial_leaves()
 for st in X['steps']:
  j=next(i for i,l in enumerate(L) if l['Vs']==st['Vs'] and l['Gr_mS']==st['Gr_mS']);L.pop(j);L.extend(leaf_of(r) for r in st['children'])
 print('start upper',float(max(Q(l['up']) for l in L)),len(L),flush=True)
 for it in range(int(sys.argv[1])):
  t=time.time();j=max(range(len(L)),key=lambda i:Q(L[i]['up']));par=L.pop(j)
  ch=split(par);X['steps'].append(dict(Vs=par['Vs'],Gr_mS=par['Gr_mS'],parent_up=par['up'],children=ch));L.extend(leaf_of(r) for r in ch)
  OUT.write_text(json.dumps(X,indent=1))
  print(it,par['Vs'],par['Gr_mS'],float(Q(par['up'])),'->',[round(float(Q(r['upper_exact'])),7) for r in ch],'global',float(max(Q(l['up']) for l in L)),'%.0fs'%(time.time()-t),flush=True)

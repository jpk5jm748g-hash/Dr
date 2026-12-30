"""Score the test of the gap (rules in DRAW.md). Usage: python3 score.py coder_A.csv coder_B.csv
Without arguments: selftest with invented numbers; it prints nothing about the real outcomes of the 20 agreements.
Both files must be complete and public before this is run with them, because the outcomes are opened here."""
import csv,sys,io,urllib.request,itertools,hashlib
from math import comb
def stat(gap,fail):
    b=[g for g,f in zip(gap,fail) if f];k=[g for g,f in zip(gap,fail) if not f]
    return sum((x>y)+.5*(x==y) for x in b for y in k),len(b)*len(k)
def ptest(gap,fail):
    """exact chance that a random order gives a count at least as high (all choices of the broken ones)"""
    n=len(gap);m=sum(fail);r=[sum((g>h)+.5*(g==h) for h in gap)-.5 for g in gap];off=m*(m-1)/2
    u,tot=stat(gap,fail);c=0
    # number of subsets of size m by sum of (twice the) ranks
    w=[{} for _ in range(m+1)];w[0][0]=1
    for x in (round(2*v) for v in r):
        for j in range(m,0,-1):
            for s,v in w[j-1].items(): w[j][s+x]=w[j].get(s+x,0)+v
    c=sum(v for s,v in w[m].items() if s/2-off>=u-1e-9)
    return u,tot,c/comb(n,m)
def read(fn):
    d={}
    for r in csv.DictReader(open(fn,encoding='utf-8-sig')):
        try:d[int(r['ucdp_id'])]=float(r['war_after_costs'].replace(',',''))-float(r['peace_offered'].replace(',',''))
        except ValueError:pass
    return d
def outcomes():
    import pandas as pd,numpy as np
    u='https://ucdp.uu.se/downloads/peace/ucdp-peace-agreements-222.xlsx'
    d=pd.read_excel(io.BytesIO(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'one-ledger-research (academic use)'}),timeout=120).read()))
    t0=pd.to_datetime(d['pa_date'],errors='coerce');t1=pd.to_datetime(d['duration'],errors='coerce');e=pd.to_numeric(d['ended'],errors='coerce');yrs=(t1-t0).dt.days/365.25
    e=e.mask(e.isna()&d['duration'].isna()&d['c_duration'].isna(),0).fillna(0)
    return {int(p):bool(a==1 and y<=5) for p,a,y in zip(d['paid'],e,yrs)}
def report(name,g,o):
    ids=[i for i in g if i in o];f=[o[i] for i in ids];x=[g[i] for i in ids]
    if not 0<sum(f)<len(f):print(name,'cannot be tested: all outcomes equal');return
    u,t,p=ptest(x,f);print(f'{name}: {len(ids)} agreements, {sum(f)} broken; pairs with the larger difference on the broken side {u} of {t}; p = {p:.4f}; '+('PASSED' if p<.05 else 'NOT PASSED'))
if len(sys.argv)==3:
    A,B=map(read,sys.argv[1:]);ids=[int(r['ucdp_id']) for r in csv.DictReader(open('results/draw20.csv'))]
    for f in sys.argv[1:]:print('SHA-256',f,hashlib.sha256(open(f,'rb').read()).hexdigest())
    print('no numbers from either coder:',[i for i in ids if i not in A and i not in B]);o=outcomes()
    report('coder A',A,o);report('coder B',B,o)
    # the mean is taken where both have numbers; where only one has, that one
    report('mean',{i:(A[i]+B[i])/2 if i in A and i in B else A.get(i,B.get(i)) for i in ids if i in A or i in B},o)
else:
    import random
    random.seed(1);print('selftest with invented numbers')
    # 1. exact p against listing every order, small case with ties
    g=[3,1,2,2,5,4,2,0];f=[1,0,1,0,1,0,0,0];u,t,p=ptest(g,f);l=[stat(g,[i in c for i in range(8)])[0] for c in itertools.combinations(range(8),3)]
    print('p',p,'by listing',sum(x>=u for x in l)/len(l));assert abs(p-sum(x>=u for x in l)/len(l))<1e-12
    # 2. false alarms at random order, 20 agreements, 7 broken
    k=sum(ptest([random.random() for _ in range(20)],[1]*7+[0]*13)[2]<.05 for _ in range(4000));print('passed by chance',k/4000,'(at most 0.05 expected)')
    # 3. perfect order and reversed order
    print('perfect order p',ptest(list(range(20,0,-1)),[1]*7+[0]*13)[2],'reversed p',ptest(list(range(20)),[1]*7+[0]*13)[2])

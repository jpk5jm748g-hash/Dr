"""verify all leaves of one shard of roots and check that they tile the box: vstage.py id shard total procs dirs..."""
import sys,os,pickle,glob,re,time
os.environ['OPENBLAS_NUM_THREADS']='1'
from multiprocessing import Pool
from verify import *
import stage_roots
ID,sh,T,NP=map(int,sys.argv[1:5]);dirs=sys.argv[5:];d=DS[ID]
def one(a):
    k,root,L,P=a
    if not covers(L,root):return k,len(L),False,'tiling'
    ok,m=verify(ID,P,L,d['box'],constrained=True);return k,len(L),ok,m
if __name__=='__main__':
    P,C=stage_roots.roots(ID);A={};opn=set()
    for D in dirs:
        for f in glob.glob(f'{D}/**/part{ID}_*.pkl',recursive=True):
            k=int(re.search(r'_(\d+)\.pkl',f)[1]);A.setdefault(k,[])
            if k%T==sh:A[k]=pickle.load(open(f,'rb'))
        for f in glob.glob(f'{D}/**/leaf{ID}_*.pkl',recursive=True):
            for k,v in pickle.load(open(f,'rb')).items():
                A.setdefault(k,[])
                if k%T==sh:A[k]+=v
    if dirs:
        for f in glob.glob(f'{dirs[-1]}/**/open{ID}_*.pkl',recursive=True):opn|={k for k,_ in pickle.load(open(f,'rb'))}
    want=[k for k in range(1024) if k%T==sh];miss=[k for k in want if k not in A or k in opn];t0=time.time();bad=[];w=9;nc=0
    with Pool(NP) as p:
        for k,n,ok,m in p.imap_unordered(one,[(k,C[k],A[k],P) for k in want if k not in miss]):
            nc+=n
            if ok:w=min(w,m)
            else:bad.append((k,n,m));print('BAD',k,n,m,flush=True)
    print('VERIFIED',ID,sh,'roots',len(want)-len(miss)-len(bad),'of',len(want),'cells',nc,'margin',w,'missing',miss,'bad',len(bad),round(time.time()-t0),flush=True)

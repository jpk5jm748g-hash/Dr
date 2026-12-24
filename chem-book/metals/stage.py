"""one shard of the cover with strong branching: stage.py id shard total procs seconds [previous-dir]"""
import sys,os,json,pickle,time,glob
os.environ['OPENBLAS_NUM_THREADS']='1'
from bb2 import *
import drvstep as D
from multiprocessing import Pool
ID,sh,T,NP=map(int,sys.argv[1:5]);LIM=float(sys.argv[5]);d=DS[ID];P=np.load(f'R{ID}.npz')['P']
def roots():
    PB=P@np.kron(net(d)[1]-net(d)[0],I3)
    def split(c):
        w=[np.linalg.norm(PB[:,3*j:3*j+3]@(H(d,j,c[j][1])-H(d,j,c[j][0])),2) for j in range(d['N'])];j=int(np.argmax(w));L=d['L'][j];m=.5*sum(c[j])
        if c[j][0]+1e-3<L<c[j][1]-1e-3:m=L
        a=[list(b) for b in c];b=[list(q) for q in c];a[j][1]=m;b[j][0]=m;return [a,b]
    C=[[list(b) for b in d['box']]]
    for _ in range(10):C=[y for c in C for y in split(c)]
    return C
def step(it):
    r,n=it;return r,D.step(d,P,n)
if __name__=='__main__':
    t0=time.time();prev=sys.argv[6] if len(sys.argv)>6 else ''
    if prev:
        st=[]
        for f in sorted(glob.glob(f'{prev}/**/open{ID}_*.pkl',recursive=True)):st+=pickle.load(open(f,'rb'))
    else:
        C=roots();st=[(r,(C[r],0,'')) for r in json.load(open('todo.json'))[str(ID)]]
    tot=len(st);st.sort(key=lambda q:(len(q[1][2]),q[0]));st=st[sh::T];out={};n=0
    import heapq,itertools;ct=itertools.count();H=[(len(q[1][2]),next(ct),q) for q in st];heapq.heapify(H)
    vol=lambda:sum(2.**-h[0] for h in H);print('START',ID,sh,'open',len(H),'volume',round(vol(),4),flush=True)
    with Pool(NP) as p:
        run=[]
        while H or run:
            while H and len(run)<NP and time.time()-t0<LIM:run.append(p.apply_async(step,(heapq.heappop(H)[2],)))
            if not run:break
            q=[r for r in run if r.ready()]
            if not q:time.sleep(.02);continue
            for r in q:
                run.remove(r);k,(e,key,ch)=r.get();n+=1
                for b,(x,(t,res)) in enumerate(ch):
                    if t<0:out.setdefault(k,[]).append(res)
                    else:heapq.heappush(H,(len(key)+1,next(ct),(k,(x,e+1,key+str(b)))))
                if n%200==0:print(n,'open',len(H)+len(run),'leaves',sum(map(len,out.values())),round(time.time()-t0),flush=True)
    v=vol();st=[h[2] for h in H]
    os.makedirs('res',exist_ok=True);pickle.dump(out,open(f'res/leaf{ID}_{sh}.pkl','wb'));pickle.dump(st,open(f'res/open{ID}_{sh}.pkl','wb'))
    print('STAGE',ID,sh,'of',tot,'steps',n,'leaves',sum(map(len,out.values())),'open',len(st),'open roots',len({k for k,_ in st}),'volume',round(v,4),round(time.time()-t0),flush=True)

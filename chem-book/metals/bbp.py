import sys,os,pickle,time
os.environ['OPENBLAS_NUM_THREADS']='1'
from bb2 import *
from fast import cell
from multiprocessing import Pool
i=int(sys.argv[1]);PF=sys.argv[2];LV=int(sys.argv[3]);d=DS[i];P=np.load(PF)['P'];PB=P@np.kron(net(d)[1]-net(d)[0],I3)
W=lambda c:[np.linalg.norm(PB[:,2*j:2*j+2]@(H(d,j,c[j][1])-H(d,j,c[j][0])),2) for j in range(d['N'])]
def split(c):
    w=W(c);j=int(np.argmax(w));L=d['L'][j];m=.5*sum(c[j])
    if c[j][0]+1e-3<L<c[j][1]-1e-3:m=L
    a=[list(b) for b in c];b=[list(q) for q in c];a[j][1]=m;b[j][0]=m;return [a,b]
def work(a):
    k,c=a;fn=f'part{i}_{k}.pkl'
    if os.path.exists(fn):return k,len(pickle.load(open(fn,'rb'))),0
    t0=time.time();st=[(c,0)];done=[]
    while st:
        c,e=st.pop();t,Pi,pr,tau,act,*_=cell(d,c,P);t=t if t==t else 1e-5;q=split(c) if t>=0 else None
        if t<0:done.append((c,t,Pi,pr,tau,act))
        else:
            if e>40:return k,-1,time.time()-t0
            st+=[(x,e+1) for x in q] if t<4e-4 else [(y,e+2) for x in q for y in split(x)]
    pickle.dump(done,open(fn,'wb'));return k,len(done),time.time()-t0
if __name__=='__main__':
    C=[[list(b) for b in d['box']]]
    for _ in range(LV):C=[y for c in C for y in split(c)]
    print('roots',len(C),flush=True);t0=time.time();n=0
    sh=[int(v) for v in sys.argv[4].split('/')] if len(sys.argv)>4 else (0,1)
    T=[(k,c) for k,c in enumerate(C) if k%sh[1]==sh[0]]
    with Pool(int(os.environ.get('NP','2'))) as p:
        for k,m,s in p.imap_unordered(work,T):n+=1;print(f'{n}/{len(T)} root {k} cells {m} {s:.0f}s total {time.time()-t0:.0f}',flush=True)

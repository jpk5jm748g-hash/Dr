import numpy as np, itertools
exec(open('iep2.py').read().split("if __name__")[0])
y1=np.linalg.eigvalsh(np.diag(b)+E); y2=np.array([4,9,16,25,36,49,64,91],float)
def detail(t):
    y=np.sort((1-t)*y1+t*y2); out=[]
    for c in prefilter(y):
        perm=PERM[c]; d,res,_=solve_pi(y,perm)
        if res>1e-9: continue
        u=A@(d-b)
        k=int(np.argmax(np.abs(u)))
        out.append((tuple(perm),8-np.max(np.abs(u)),d[0]-3,d[1]-3,k,u[k]))
    return out
def Nt(t): return count(np.sort((1-t)*y1+t*y2))[0]
for lo,hi in ((0.65,0.70),(0.85,0.90)):
    for _ in range(40):
        mid=.5*(lo+hi)
        if Nt(mid)==Nt(lo): lo=mid
        else: hi=mid
    print('wall between t=%.12f and %.12f : N %d -> %d'%(lo,hi,Nt(lo),Nt(hi)))
    for rec in detail(lo):
        print('   perm',rec[0],' box slack %.6f  d1-3 %.4f  d2-3 %.4f  binding row %d (u=%.6f)'%(rec[1],rec[2],rec[3],rec[4],rec[5]))
print()
print('t=0 solutions:')
for rec in detail(0.0): print('   perm',rec[0],' box slack %.6f  d1-3 %.4f  d2-3 %.4f'%(rec[1],rec[2],rec[3]))

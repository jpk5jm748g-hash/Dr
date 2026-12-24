"""Builds the exactly symmetric integer inputs of bnb.cpp.
Interaction comes from the two-device BEM run; the single-device part is replaced by the ring-source values:
excitation of each body is multiplied by F_ring/F_bem of the isolated device, added mass gets the additive correction,
and damping is the Haskind average over 72 headings, which is positive semidefinite."""
import sys,json,numpy as np,ring
cnt=np.array([[279,4321,891,0,0],[197,3258,1460,108,0],[102,1733,914,220,26],[32,615,327,103,13],[2,190,118,32,19],[0,97,21,8,8],[0,16,2,0,2]]); tot=17225
Ts=[4.5,5.5,6.5,7.5,8.5,9.5,10.5]; g,h,rho=9.81,25.,1025.
D={}
for l in open(sys.argv[1]):
    if l.startswith('DATA '): d=json.loads(l[5:]); D[d['pitch'],d['N'],d['T']]=d
R={T:ring.single(T) for T in Ts}
cx=lambda d:np.array(d['Fr'])+1j*np.array(d['Fi'])
for T in Ts:
    r=R[T]; d=D[0,24,T]; f=cx(d)[0]; print('SINGLE T %.1f ring A %.0f B %.0f Haskind %.0f |F| %.0f %.0f ; BEM/ring A %.4f B %.4f |F| %.4f %.4f phase %.4f'%(T,r['A'][0,0],r['B'][0,0],r['H'][0,0],*abs(r['F']),d['A'][0][0]/r['A'][0,0],d['B'][0][0]/r['B'][0,0],*abs(f/r['F']),np.angle(f/r['F'])[0]))
def write(name,n,H,W,rows):
    with open(f'{sys.argv[2]}/{name}.txt','w') as o:
        print(n,7,H,file=o); print(*map(repr,W),file=o); print(repr(1-int(cnt.sum())/tot),file=o); print(113809,24589,947685,2066974,.175,file=o)
        for i,(T,(A,B,F)) in enumerate(zip(Ts,rows)):
            print(repr(round(2*np.pi/T,9)),*[repr(int(x)/tot) for x in cnt[i]],file=o)
            for M in(A,B):
                for r in np.rint((M+M.T)/2).astype(int): print(*r,file=o)
            for r in F: print(*[int(round(y)) for x in r for y in(x.real,x.imag)],file=o)
write('single',2,1,[1.],[(R[T]['A'],R[T]['H'],R[T]['F'][None]) for T in Ts])
q=[2,3,0,1]; W=[(1 if i in(0,36) else 2)/72 for i in range(37)]
for p,N in sorted({k[:2] for k in D}):
    if p==0 or not all((x,N,T) in D for T in Ts for x in(p,0)): continue
    rows=[]
    for T in Ts:
        d=D[p,N,T]; s=D[0,N,T]; r=R[T]; f=cx(s)[0]; c=np.tile(r['F']/f,2); F=cx(d)*c; F=(F+F[::-1][:,q])/2; A=np.array(d['A']);A=(A+A.T)/2;A=(A+A[np.ix_(q,q)])/2; S=np.array(s['A']); dA=r['A']-(S+S.T)/2
        A=A+np.block([[dA,0*dA],[0*dA,dA]]); full=np.concatenate([F,F[1:-1]]); w=2*np.pi/T; k=r['k']; cg=w/k/2*(1+2*k*h/np.sinh(2*k*h)); B=k/(4*rho*g*cg)*(full.T@full.conj()/72).real
        rows.append((A,B,F))
    write(f'p{p:g}_n{N}',4,37,W,rows); print('PAIR',p,N,'B11/B11single',[round(float(x[1][0,0]/R[T]['H'][0,0]),4) for T,x in zip(Ts,rows)])

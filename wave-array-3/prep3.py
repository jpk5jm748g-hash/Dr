"""Exactly symmetric integer inputs of bnb3.cpp from the three-device run. Same correction by the ring-source values as for two devices."""
import sys,json,numpy as np,ring
cnt=np.array([[279,4321,891,0,0],[197,3258,1460,108,0],[102,1733,914,220,26],[32,615,327,103,13],[2,190,118,32,19],[0,97,21,8,8],[0,16,2,0,2]]); tot=17225
Ts=[4.5,5.5,6.5,7.5,8.5,9.5,10.5]; g,h,rho=9.81,25.,1025.
D={}
for l in open(sys.argv[1]):
    if l.startswith('DATA '): d=json.loads(l[5:]); D[d['pitch'],d['T']]=d
cx=lambda d:np.array(d['Fr'])+1j*np.array(d['Fi'])
for p in sorted({k[0] for k in D if k[0]}):
    with open(f'{sys.argv[2]}/t{p:g}.txt','w') as o:
        print(repr(1-int(cnt.sum())/tot),file=o); print(113809,24589,947685,2066974,.175,file=o)
        for i,T in enumerate(Ts):
            r=ring.single(T); s=D[0,T]; d=D[p,T]; c=r['F']/cx(s)[0]; F=cx(d)[:,:2]*c; f0=np.concatenate([F,F[1:-1][::-1]]); S=np.array(s['A']); dA=r['A']-(S+S.T)/2
            A=np.array(d['A']); A=(A+A.T)/2; Ad=sum(A[2*j:2*j+2,2*j:2*j+2] for j in range(3))/3+dA; Ao=sum(A[2*a:2*a+2,2*b:2*b+2] for a in range(3) for b in range(3) if a!=b)/6; Ao=(Ao+Ao.T)/2
            w=2*np.pi/T; k=r['k']; cg=w/k/2*(1+2*k*h/np.sinh(2*k*h)); q=k/(4*rho*g*cg); B=lambda s_:q*(f0.T@np.roll(f0,24*s_,axis=0).conj()/72).real
            Bd=B(0); Bo=(B(1)+B(2))/2; Bo=(Bo+Bo.T)/2; Bb=np.array(d['B'])
            print(repr(round(w,9)),*[repr(int(x)/tot) for x in cnt[i]],file=o)
            for M in(Ad,Ao,Bd,Bo):
                M=np.rint((M+M.T)/2).astype(int); print(M[0,0],M[0,1],M[1,0],M[1,1],file=o)
            print(*[int(round(y)) for x in f0 for z in x for y in(z.real,z.imag)],file=o)
            print('T %.1f pitch %g Bd/B1 %.4f Bo/B1 %.4f BEM off-diagonal B/Bo %.4f  B modes min eig %.1f %.1f'%(T,p,Bd[0,0]/r['H'][0,0],Bo[0,0]/r['H'][0,0],Bb[0][2]/Bo[0,0],np.linalg.eigvalsh(Bd+2*Bo)[0],np.linalg.eigvalsh(Bd-Bo)[0]))

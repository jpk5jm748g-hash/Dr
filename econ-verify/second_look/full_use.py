"""Growth in the funded economy of Chapters 44-50 when nothing is idle and nothing is left to catch up.
usage: python3 full_use.py sectors.csv"""
import sys,itertools,math
rows=[list(map(int,l.split(',')[:8])) for l in open(sys.argv[1]).read().split('\n')[1:34]]
W=17801080; w=[r[7] for r in rows]; assert sum(w)==W
P=[(),(1,2,3),(1,3,2),(2,1,3),(2,3,1),(3,1,2),(3,2,1)]
WD=[[0]*4]+[[p[q%3] for q in range(4)] for p in P[1:]]; NM=[''.join('0DKL'[c] for c in x) for x in WD]
SC=[[0]*7 for _ in range(7)]
for a in range(7):
  for c in range(7):
    h=WD[a][2:]+WD[c]
    SC[a][c]=sum(w[j] for q in range(2,6) for j,r in enumerate(rows) if [h[q-r[1]],h[q-r[2]],h[q-r[3]]]==[1,2,3])/W
GW=[10000,6065,1353,111,3]; T=[1.04,1.06,1.08,1.10,1.12]
def eq(s,m,a):
  K1,K2,B1,B2,R,J=s; K=K1+K2; tx=.2+a/2; M=1.01*(B1+B2)
  c1=8+a/2-tx/4+1.01*B1; c2=12-a/2-.75*tx+1.01*B2
  r=(.75*c1+.5*c2+tx-M)/(2*K-.75*K1-.5*K2); I1=c1+r*K1; I2=c2+r*K2; p=math.sqrt(r)/m; Q=2*r*K
  b1,b2=.03*I1,.04*I2; G=tx+b1+b2-M
  labour=8+12-I1/4-I2/2
  mg=min(G,8-I1/4,12-I2/2,.26*Q-b1-b2,R*(1.4+a/10)-(2.25*Q+tx+M+b1+b2+a/2+.2))
  n=(.75*K1+I1/8/p,.75*K2+I2/10/p,b1,b2,.9*R+(I1/16+I2/20+G/4)/p,.8*J+G/(2*p))
  return Q/p,n,mg,labour,Q,G,tx
def f(J,S,doses,z=.95,beta=.3):
  t=len(doses)-1; hs=sum(1/(i+1) for i in range(t+1)); gs=sum(GW[:t+1])
  H=sum(doses[t-i]*(1/(i+1)) for i in range(t+1))/hs; Z=sum(doses[t-i]*GW[i] for i in range(t+1))/gs
  return 1+beta*z*J/(1+J)*S*doses[-1]*(1+(H+Z)/8)
def rest(m):
  s=(5.,6.7,0,0,47,1)
  for _ in range(3000): s=eq(s,m,0)[1]
  return s
def path(s,m,Y0,word,z=.95,beta=.3,cap=2.):
  D=[];Yp=Y0;pr=0;out=[]
  for t in range(5):
    S=SC[pr][word[t]]
    def g(a):
      mm=m*f(s[5],S,D+[a],z,beta); e=eq(s,mm,a); return e,mm
    a=0.
    if g(0)[0][0]<T[t]*Yp:
      if S==0 or g(cap)[0][0]<T[t]*Yp: return None
      lo,hi=0.,cap
      for _ in range(45):
        x=(lo+hi)/2
        if g(x)[0][0]<T[t]*Yp: lo=x
        else: hi=x
      a=hi
    e,mm=g(a)
    if e[2]<-1e-9: return None
    out.append((a,e[0]/Yp-1,mm/m-1,sum(e[1][:2])/sum(s[:2])-1,e[6]/e[4],e[3])); D.append(a);Yp=e[0];s=e[1];m=mm;pr=word[t]
  return sum(D),out
if __name__=="__main__":
  s0=(201/40,267/40,0,0,3753/80,1.)
  def best(s,m,Y0,**k):
    b=None
    for wd in itertools.product(range(7),repeat=5):
      r=path(s,m,Y0,wd,**k)
      if r and (b is None or r[0]<b[0]): b=(r[0],[NM[i] for i in wd],r[1])
    return b
  def show(b):
    if not b: print("  no path");return
    print("  total dose %.4f, tax %.4f, words %s"%(b[0],1+b[0]/2,b[1]))
    for t,o in enumerate(b[2]): print("  year %d dose %.3f growth %.2f%% productivity %+.2f%% capital next year %+.2f%% tax/GDP %.3f hours %.3f"%(t+1,o[0],100*o[1],100*o[2],100*o[3],o[4],o[5]))
  print("book start (check: sum near 2.98)"); show(best(s0,1.2,21.))
  s=rest(1.2); e=eq(s,1.2,0); print("rest point: growth zero, capital %.3f output %.3f research stock %.3f margin %.3f"%(s[0]+s[1],e[0],s[5],e[2])); 
  print("start at the rest point, no idle factor, no catching up"); show(best(s,1.2,e[0]))
  def balanced(g,m=1.2):
    s=rest(m); u=1+g
    for _ in range(4000):
      n=eq(s,m,0)[1]; s=(n[0]/u**2,n[1]/u**2,n[2],n[3],n[4]/u**2,n[5]/u**2)
    return s[:4]+(rest(m)[4],s[5])   # settlement stock that the rest point needs
  def pathg(s,m,Y0,wd,beta,gx,cap=2.):   # productivity also grows by gx a year by itself
    global f
    f0=f; f=lambda *a,**k:(1+gx)*f0(*a,**k)
    try: return path(s,m,Y0,wd,beta=beta,cap=cap)
    finally: f=f0
  def bestg(s,m,Y0,beta,gx):
    b=None
    for wd in itertools.product(range(7),repeat=5):
      r=pathg(s,m,Y0,wd,beta,gx)
      if r and (b is None or r[0]<b[0]): b=(r[0],[NM[i] for i in wd],r[1])
    return b
  gx=math.sqrt(1.024)-1; sb=balanced(gx); Yb=eq(sb,1.2,0)[0]/1.024
  # output of the year before: stocks of the balanced path one year earlier
  n=eq(sb,1.2,0); print("balanced path: growth without policy %.3f%%"%(100*(eq(n[1],1.2*(1+gx),0)[0]/n[0]-1)))
  sg,mg,Yg=n[1],1.2,n[0]
  print("start on a balanced path that grows 2.4 percent, full use"); show(bestg(sg,mg,Yg,.3,gx))
  def thr(fn):
    lo,hi=.05,.3
    for _ in range(9):
      x=(lo+hi)/2
      if fn(x): hi=x
      else: lo=x
    return hi
  print("least conversion, rest point      %.3f"%thr(lambda b:best(s,1.2,e[0],beta=b)))
  print("least conversion, balanced 2.4%%   %.3f"%thr(lambda b:bestg(sg,mg,Yg,b,gx)))
  # exact scaling: output at rest is proportional to m squared
  print("rest output ratio for m 1.2 -> 1.32: %.6f (1.1 squared = 1.21)"%(eq(rest(1.32),1.32,0)[0]/e[0]))
  # rounded doses with the shocks at both ends
  b=best(s,1.2,e[0]); D=[math.ceil(o[0]*1000)/1000+.002 for o in b[2]]; print("rounded doses",D,"sum",sum(D))
  for z in (.95,1.,1.05):
    q,m,Y,pr,dd=s,1.2,e[0],0,[]; g=[]; mn=9
    for t,a in enumerate(D):
      c=NM.index(b[1][t]); dd.append(a); m*=f(q[5],SC[pr][c],dd,z); u=eq(q,m,a); g.append(100*(u[0]/Y-1)); mn=min(mn,u[2]); q,Y,pr=u[1],u[0],c
    print(" shock",z,["%.3f"%x for x in g],"smallest margin %.3f"%mn)

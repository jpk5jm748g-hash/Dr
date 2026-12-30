"""Machine proofs with Z3 over all reals: each statement is negated; 'unsat' means proved for every value.
Part two attacks the general forms (any preference, dependent crises, any weights) numerically."""
from z3 import *
import numpy as np,math
bad=0
def P(name,hyp,concl):
    global bad
    s=Solver();s.set('timeout',60000);s.add(*hyp);s.add(Not(concl));r=s.check();bad+=r!=unsat
    print(f"{'PROVED' if r==unsat else 'NOT PROVED: '+str(r):<12} {name}",flush=True)
R=lambda n:Reals(n)
a,A,hS,hO,r,q=R('a A hS hO r q')
P('69.42(i) own strength never rises, opponents never fall',[0<=hS,hS<=a,0<=hO,hO<=A-a,0<a,a<A],And(a-hS<=a,(A-a-hO)+(hS+hO)>=A-a))
P('69.42(i) war gain never above today; payments suffice',[Real('w1')<=Real('w0'),Real('y')>=Real('w0')-Real('d')],Real('d')+Real('y')>=Real('w1'))
aT=Real('aT');hT=Real('hT');hR=Real('hR')
P('69.42(i) attack on one victim, others aside',[0<=hS,0<=hT,hT<=aT,0<=hR],aT-hT+(hS+hT+hR)>=aT+hS)
P('69.42(ii) arms matched, stronger side',[0<=hS,hS<=a,0<=r,q>=r,0<a,a<A,Not(a>A-a)],Not(a-hS+r>A-a+hS+q))
o,m_=R('o rr')
P('69.42(ii) arms matched R times, ratio',[a>0,o>0,m_>=o/a,r>=0,q>=m_*r],(o+q)*a>=o*(a+r))
f,s_,x,y=R('f s x y')
P('69.42(iii) equal parts, common force absent',[0<f,f<1,0<=s_,s_<1],((1-s_)*f>(1-s_)*(1-f))==(f>1-f))
for k in(1,2,3,4,5):
    P(f'69.42(iii) worst split, {k} keys',[0<f,f<1,0<=s_,s_<=1,Or(s_<1,True)],Implies(And(s_>=0,Not(And(s_==1,f==1-f))),((1-s_)*f+s_*f**k>(1-s_)*(1-f)+s_*(1-f)**k)==(f>1-f)))
P('69.42(iv) half handed over gives c>=national forces',[A>0,s_>=Q(1,2),s_<=1],s_*A>=(1-s_)*A)
p,V,D=R('p V D')
P('69.39(iv) no attack worth it',[0<=p,p<=1,V>0,D>0,p<D/(V+D)],p*V-(1-p)*D<0)
v,z,G,b,Pp,m=R('v z G b P m')
P('69.43(i) silence needs b>=vr-z',[Pp>0,Pp*b>=Pp*(v*r-z)],b>=v*r-z)
P('69.43(i) total above the prize',[m>=2,v*r>z+G/m],m*(v*r-z)>G)
B=Real('B')
P('69.43(ii) bound for a sum laid out',[m>=2,z>=0,B>=m*(B-z)],B*(m-1)<=m*z)
g,sg,n=R('g sg n')
P('69.44(ii) verified with v',[v>0,D>g/v],g-v*D<0)
P('69.44(iii) spite',[n>=2,sg>=0,(1-sg*(n-1))*D>g],g+sg*(n-1)*D-D<0)
l,hh=R('l h')
P('70.1(ii) iff',[hh>=0],((g-D)-hh*(D-l)<0)==(D>(g+hh*l)/(1+hh)))
P('70.1(ii) max is enough',[hh>=0,D>g,D>l],D>(g+hh*l)/(1+hh))
lk=Real('lk')
P('70.1(iii) every group after a breach',[lk>=0,l>0,D>g,D>l],And(g-D<0,D*lk/l-lk>=0))
y1,y2,h1,h2=R('y1 y2 h1 h2')
P('70.1(iv) only if',[y1>=0,y2>=0,h1>=0,h2>=0,y1>h1*y2,y2>h2*y1],h1*h2<1)
P('70.1(iv) if',[h1>=0,h2>=0,h1*h2<1],Exists([y1,y2],And(y1>=0,y2>=0,y1>h1*y2,y2>h2*y1)))
pl,ph,qq,u,c=R('pl ph qq u c')
P('70.2 guarantee gives the ratio of the high belief',[0<pl,pl<ph,ph<1,qq>0,u>0,c==u*(1-pl*(1-ph)/((1-pl)*ph))],And(c>0,c<u,pl*qq*(1-ph)*u==ph*qq*(1-pl)*(u-c)))
v1,v2,e,L=R('v1 v2 e L')
P('70.3(ii) partner payment exists iff',[],Exists([x],And(x<=v2,v1+e+x>=L))==(v1+v2+e>=L))
Ux,Us,Hx,Hs,be=R('Ux Us Hx Hs be')
P('70.4(ii) best below the limit is the limit, any shape',[be>0,be<=1,Us-Hs>=Ux-Hx,Hs>=Hx],Us-be*Hs>=Ux-be*Hx)
rr,r2,J,k,W=R('rho rho2 J k W')
P('70.5(i) iff',[0<rr,rr<1,0<=r2,r2<rr,J>0],((k+r2*J)/(1-r2)<rr*J/(1-rr))==(k<(rr-r2)*J/(1-rr)))
P('70.5(ii) iff',[],(k+r2*(J+W)<rr*(J+W))==(k<(rr-r2)*(J+W)))
d,Sg,T,lam,ka=R('d Sg T lam kap')
SD,DT,pp,dl=R('SD DT pp dl')
RR,cc,xx,vs,vn,nn=R('RR cc xx vs vn nn')
P('70.5(iii) iff',[pp>0,d>0,Sg>0,SD>0,DT>0,lam>0,ka>0],(pp*d/Sg*(lam-RR+ka*SD)<pp*ka*DT)==(d*(lam-RR+ka*SD)<ka*DT*Sg))
P('70.5(iii) every offender, every length',[d>0,Sg>0,SD>0,DT>0,ka>0,RR>lam,SD*d<=DT*Sg],d*(lam-RR+ka*SD)<ka*DT*Sg)
P('70.5(iii) long sentences',[0<dl,dl<1,d>0,T>=1,lam>=RR,ka>0,Sg>=d*(T+(1-dl)/dl*T*(T+1)/2),T*(T+1)*ka*(1-dl)>2*(lam-RR)*dl],d*(lam-RR+ka*T)<ka*Sg)
ph,WW,ya,yb,za,zb=R('ph WW ya yb za zb')
P('70.5(iii) search paid by the convicted',[d>0,T>=1,Sg>=T*d,ka>0,ph>0,RR>=0],d*(ka*T-RR)<ka*(Sg+ph))
P('70.6(i) gain before loss',[WW>=ya,WW+za-ya>=yb,za<=ya,zb>yb],And(WW>=yb,WW+zb-yb>=ya))
P('70.6(i) two losses',[WW>=ya,WW+za-ya>=yb,za<=ya,zb<=yb,za<=zb],And(WW>=yb,WW+zb-yb>=ya))
qg,ql,qh,qF,qth,qc,qA,qe,qk=R('qg ql qh qF qth qc qA qe qk')
P('69.5(ii) with hatred of any degree',[qh>=0,qF>=qg,qF>=ql],qg+qh*ql-(1+qh)*qF<=0)
P('69.23, 69.39, 69.40 all forces cut in step',[qth>0,qc>=qA,qA+qe*qc<qk*(qA+qc)],And(qth*qc>=qth*qA,qth*qA+qe*qth*qc<qk*(qth*qA+qth*qc)))
def fields():
    j,i,u,b,g,e,ta,lam,x,y1,y2,s1,s2,D12,q1=R('j i u b g e ta lam x y1 y2 s1 s2 D12 q1')
    P('home: winner with little more than a quarter',[j>=0,i>=0],And(4*(j+1)*(i+1)>(2*j+1)*(2*i+1)))
    P('home: runoff example, screens lose 2 eps',[x>=0,y1-y2>=0,s1<=y2+0,s1>=s2-2*x],s2-s1<=2*x)
    P('home: wage floor hires, markdown',[e>0,b>0,u==b*e/(1+e)],b==u*(1+1/e))
    P('home: top rate solves first-order condition',[e>0,a>1,0<=g,g<1,ta==(1-g)/(1-g+a*e)],And(0<ta,ta<1,(1-g)*(1-ta)==a*e*ta))
    P('home: wealth tax as tax on return',[r>0],1+r-ta*(1+r)==1+r*(1-ta*(1+r)/r))
    P('home: merger sign',[q1>0],(q1*(D12*(y2+s2)-s1)<=0)==(s1>=D12*(y2+s2)))
    P('home: one round of forced sales',[lam>=1,0<x,x*lam<1],((1-x)-(1-lam*x))==(lam-1)*x)
    P('home: births first-order condition',[g>0,b>0,e>0,u==g/(1+g)*b/e],And(b-e*u>0,g*(b-e*u)==e*u))
    P('home: race symmetric',[x>1,b>0,e==b*(x-1)/x**2],b*(x*e-e)==(x*e)**2)
    P('home: working life share',[0<s1,s1<s2,x>0],(s1+x*s1/s2)*s2==s1*(s2+x))
    p=Real('pr')
    P('home: right to try',[0<=p,p<=1,b>0,y1>b,p>0],p*y1+(1-p)*b>b)
    P('home: newcomers half paid',[],(1-u>b/2)==(2*(1-u)>b))
    P('home: unemployment budget slope',[0<u,u<1,b>0],(u/(1-u))*(1+e/(1-u))==u/(1-u)+b*(e*u/b)/(1-u)**2)
    P('world: import of a shielded shortfall',[0<=u,u<1,b>0,x>0],x/((1-u)*b)>=x/b)
    P('world: justice, heaviest punishment',[p>0,y1>=y2,x==(y1-y2)/p],And(x>=0,y1-p*x==y2))
fields()
def fields2():
    a,b,c,d,e,f,g,h,k,m,n,o=R('a b c d e f g h k m n o')
    P('more: dues for leaving, sign and others unharmed',[d==a-b-c],And((e-d>b)==(e+c>a),c+d==a-b))
    P('more: list or majority',[a>=0,b>=0,0<=c,c<=1],((1-c)*b>=b-a)==(a>=c*b))
    P('more: deposit separates honest from bought',[a>0,b>=0,0<e,e<c],((a+b)/c<a/e)==(c/e>(a+b)/a))
    P('more: refusals in the assembly',[0<a,a<=1,0<=b,b<=Q(1,2),a*(Q(1,2)+b)>Q(1,2)],a*(Q(1,2)+b)>a*(Q(1,2)-b)+(1-a))
    P('more: longer service, fewer in arms',[a>0,b>a,c>b],c/(c-a)<b/(b-a))
    P('more: top rate with a side door',[a>1,b>=0,c>0,0<=d,d<1,e==(1+a*d*b)/(1+a*(b+c))],1-e==a*((b+c)*e-d*b))
    P('more: top rate, all doors closed',[a>1,b>=0,c>0,e==1/(1+a*c)],e*(1+a*(b+c))==1+a*e*b)
    P('more: dismissal charge',[],(a<b+c-c)==(a<b))
    P('more: sale of a rival always possible',[a>=b+c],a-b>=c)
    P('more: debt falls with the price',[a>b,b>0,0<c,c<1],(1-c)*a/((1-c)*a-(1-c)*b)==a/(a-b))
    P('more: tax on the race',[a>0,b>0],a-b*a/(1+b)==a/(1+b))
    P('more: retirement age, balance',[a>0,b>0,c>0,d>=0,e==(a+d*b)/(1+d)],e-a==d*(b-e))
    P('more: order of treatment',[a>0,b>0,c>0,d>0],(a*d-c*b<0)==(a/b<c/d))
    P('more: deposit replaces trust',[a>0,b>0,b<=1,c>a/b],a-b*c<0)
    P('more: floor with a share kept',[a>0,0<b,b<1,c>=0],Or(And(a-b*c>=0,c+a-b*c>=a),And(a-b*c<0,c>=a)))
fields2()
def ring():
    from itertools import combinations
    g1,g2,g3,q1,q2,q3,D=R('g1 g2 g3 q1 q2 q3 D')
    H=[g1>0,g2>0,g3>0,0<q1,q1<=q2,q2<=q3,q3<=1]
    P('ring: one deposit, any dependence, 3 rules',H+[D*q1>=g1,D*q2>=g1+g2,D*q3>=g1+g2+g3],And(g1<=D*q1,g2<=D*q2,g3<=D*q3,g1+g2<=D*q2,g1+g3<=D*q3,g2+g3<=D*q3,g1+g2+g3<=D*q3))
    P('ring: one deposit at most the separate ones',H,And((g1+g2)/q2<=g1/q1+g2/q2,(g1+g2+g3)/q3<=g1/q1+g2/q2+g3/q3))
    P('ring: capture price',[g1>0,g2>0,D<3*g1],Or(D/3<g1,False))
    v=c=0
    for n in range(2,13):
        for m in range(1,n):
            for k in range(1,n):
                for S in combinations(range(n),k):
                    if 0 not in S: continue
                    s=set(S);o=sum(1 for j in range(n) if j not in s and any((j-d)%n in s for d in range(1,m+1)));c+=1;v+=o<min(m,n-k)
    print('ring: outside watchers, all sets up to 12 offices: cases',c,'violations',v)
    v=0
    for q in np.linspace(.02,1,50):
        x=[k/(1-(1-q)**k) for k in range(1,60)];v+=any(b<a-1e-12 for a,b in zip(x,x[1:]))
    print('ring: k/(1-(1-q)^k) rises: violations',v)
ring()
P('69.31 allowance for every falling v',[nn>=2,cc>0,0<=xx,xx<cc,vs>0,(xx+(nn-1)*cc)*vn<=nn*cc*vs],xx*vn<cc*vs)
F,ya,yb,za,zb=R('F ya yb za zb')
P('70.6(i) exchange of neighbours',[ya>=yb,yb>=0,za>ya,zb>yb,F>=ya,F+za-ya>=yb],And(F>=yb,F+zb-yb>=ya))
Rb,sb,eb,bb=R('Rb sb eb bb')
P('70.7(i) below the ceiling stays',[Rb>1,sb>eb,eb>=0,bb<=(sb-eb)/(Rb-1)],Rb*bb+eb-sb<=(sb-eb)/(Rb-1))
P('70.7(i) above it grows by R',[Rb>1,sb>eb,bb>(sb-eb)/(Rb-1)],Rb*bb+eb-sb-(sb-eb)/(Rb-1)==Rb*(bb-(sb-eb)/(Rb-1)))
ell,Ee,pp,ex=R('ell Ee pp ex')
P('70.7(iv) chord in expectation, any dependence',[ex>=1,Ee<=pp*L,Ee>=0,L>0],(1-Ee/L)+(Ee/L)*ex<=(1-pp)+pp*ex)
pi_,Pm,De,D0,D1=R('pi_ Pm De D0 D1')
P('69.18, 69.31 no equilibrium below the joint best, any demand',[pi_>0,pi_<Pm,De>0,D0>0,(pi_+De)*D1<=pi_*D0,(Pm+De)*D1>=Pm*D0],False)
la,La,dQ,cm=R('la La dQ cm')
P('69.16 buyers never choose more sources than society',[0<la,la<La,dQ>=0,la*dQ>=cm],La*dQ>=cm)
W1,W2,W3,q1,q2,q3,KK=R('W1 W2 W3 q1 q2 q3 KK')
z1,z2=R('z1 z2')
P('69.2 three sides, iff',[],Exists([z1,z2],And(z1+q1*KK>W1,z2+q2*KK>W2,V-KK-z1-z2+q3*KK>W3))==(W1+W2+W3<V+(q1+q2+q3-1)*KK))
vN,dv,NN,nn=R('vN dv NN nn')
P('69.31 the charge makes the best amount a stationary choice',[NN>0,nn>=2,vN+NN*dv==0],vN+NN/nn*dv==(1-1/nn)*vN)
ch,ee,MM=R('chi ee MM')
P('70.8(ii) deposit collected in part',[hh>=0,ch>0,D>g/ch,D>l/ch],g+hh*l-(1+hh)*ch*D<0)
P('70.8(iii) errors of judgment',[hh>=0,ee>=0,ch*D>g+2*ee,ch*D>l+2*ee],(1+hh)*ch*D-g-hh*l>2*ee)
Gm_,eta,cm_,Am,ct,At=R('Gm eta cm Am ct At')
P('70.8(ii),(iii) any deposit rule',[ch>0,ee>=0,ch*D>Gm_+2*ee],Gm_-ch*D<-2*ee)
P('70.8(v) strengths known in part',[0<=eta,eta<1,Am>0,ct*(1+eta)>=cm_,At*(1-eta)<=Am,cm_*(1-eta)>=(1+eta)*Am],ct>=At)

# ---- December 30, second part
_x,_c,_o=Real('_x'),Real('_c'),Real('_o');_A,_aS=Real('_A'),Real('_aS')
P('69.40(iv) attackers with less than A of their own lose',[_A>0,_c>0,0<=_x,_x<=1,_aS<_A,(1-2*_x)*_c>=_A],_aS+_x*_c<(1-_x)*_c)
_g=Real('_g');_s1,_s2,_s3,_x1,_x2,_x3=[Real('_%s%d'%(q,i)) for q in 'sx' for i in(1,2,3)];_X=_x1+_x2+_x3
P('69.44(iii) three members, sigma=1 impossible',[_g>0,_s1>=0,_s2>=0,_s3>=0,_s1*(1+_s2)*(1+_s3)+_s2*(1+_s1)*(1+_s3)+_s3*(1+_s1)*(1+_s2)==(1+_s1)*(1+_s2)*(1+_s3),(1+_s1)*_x1-_s1*_X>_g,(1+_s2)*_x2-_s2*_X>_g],Not((1+_s3)*_x3-_s3*_X>_g))
_r1,_r2,_g1,_g2,_M=[Real('_'+q) for q in('r1','r2','g1','g2','M')]
P('69.68(iv) two rules ask for no more than the dearer one',[0<=_r1,_r1<1,0<=_r2,_r2<1,_g1>0,_g2>0,_M*(1-_r1)>=_g1*_r1,_M*(1-_r2)>=_g2*_r2],_M*(1-_r1*_r2)>=(_g1+_g2)*_r1*_r2)
_P,_G,_D,_S=[Real('_'+q) for q in('P','G','D','S')]
P('69.68(iv) value of a plan',[0<_P,_P<=1],((1-_P)*_S+_P*(_G-_D)<=0)==(_D*_P>=_G*_P+(1-_P)*_S))
_e0,_e1,_c0,_c1,_ga=[Real('_'+q) for q in('e0','e1','c0','c1','ga')]
P('70.64(ii) one ledger at two levels',[0<=_c0,_c0<=1,0<=_c1,_c1<=1,_ga>=_c0*_e0+_c1*_e1],_e0+_e1-_ga<=(1-_c0)*_e0+(1-_c1)*_e1)
_p1,_B,_n0,_n1,_p0=[Real('_'+q) for q in('p1','B','n0','n1','p0')]
P('70 right to try, balance',[],(_n1*_B+0)-(_n1*(1-_p1)*_B+_n0*(1-_p0)*_B)==_p1*_n1*_B-(1-_p0)*_n0*_B)
print('statements not proved by machine:',bad)
# numerical attack on general forms
g_=np.random.default_rng(7);viol=t=0
for _ in range(20000):
    n_=g_.integers(1,6);ls=g_.exponential(1,n_);l_=ls.sum();g0=g_.uniform(0,5);D_=max(g0,l_)*(1+g_.uniform(1e-6,1))
    hw=g_.exponential(2,n_);al=g_.uniform(.2,3)
    U=lambda own,oth:np.arctan(own/3)-(hw*np.sign(oth)*np.abs(oth)**al).sum()
    ba=g_.uniform(-2,2);bo=g_.uniform(-2,2,n_);t+=1;viol+=U(ba+g0-D_,bo-ls+D_*ls/l_)>=U(ba,bo)
print('70.1(iii) random curved preferences',t,'violations',viol)
def th(p,e,L):
    f=lambda x:p*math.exp(x*L*(1-p-e))+(1-p)*math.exp(-x*L*(p+e))-1
    a_,b_=1e-9,1.
    while f(b_)<0:b_*=2
    for _ in range(200):
        c_=(a_+b_)/2
        if f(c_)<0:a_=c_
        else:b_=c_
    return a_
for nm in('runs of crises','random sizes'):
    p_,L_,e_=.1,10.,.05;q_=th(p_,e_,L_);Z=math.log(20)/q_;X=np.zeros(20000);hit=np.zeros(20000,bool);cnt=np.zeros(20000)
    for _ in range(2000):
        if nm=='runs of crises': # adversary: conditional mean exactly pL, larger bets when debt is high
            sz=np.where(X>Z/2,L_,L_/2);pr=p_*L_/sz;cost=np.where(g_.random(20000)<pr,sz,0)
        else:sz=g_.uniform(2,L_,20000);cost=np.where(g_.random(20000)<np.minimum(1,p_*L_/sz),sz,0)
        X+=cost-(p_+e_)*L_;hit|=X>=Z
    print('70.7(iv)',nm,'share above the 5% ceiling',hit.mean(),'violation' if hit.mean()>.055 else 'ok')
# general demand: equilibria found by best replies on a grid, random falling step demands
g2=np.random.default_rng(11);v_=t=0
for _ in range(3000):
    n_=300;Dm=np.sort(g2.random(n_)**g2.uniform(.3,4))[::-1]*(np.arange(n_)<n_-1);k_=g2.integers(2,5);p_=np.zeros(k_,int)+g2.integers(1,60,k_)
    ok=False
    for _i in range(200):
        old=p_.copy()
        for i in range(k_):
            o_=p_.sum()-p_[i];x=np.arange(0,max(1,n_-o_));y=x*Dm[np.minimum(x+o_,n_-1)];p_[i]=x[y.argmax()] if y.max()>0 else p_[i]
        if (old==p_).all():ok=True;break
    if not ok or p_.sum()>=n_ or Dm[p_.sum()]<=0 or (p_<=0).any():continue
    x=np.arange(n_);t+=1;v_+=p_.sum()<x[(x*Dm).argmax()]
print('69.18 random step demands: equilibria',t,'violations',v_)

# ---- attack on 70.63: random economies, exact formula, bounds
q=np.random.default_rng(3);w1=w2=w3=0.;N_=0
for _ in range(20000):
    n_=q.integers(1,9);A_=q.random((n_,n_))*(q.random((n_,n_))<q.uniform(.2,1));A_*=q.uniform(.05,.97)/max(1e-12,A_.sum(0).max());l_=q.uniform(.01,1,n_);f_=q.exponential(1,n_)*(q.random(n_)<.8)+1e-6
    s_=q.uniform(0,.95,n_)*(q.random(n_)<.6);I_=np.eye(n_);x_=np.linalg.solve(I_-A_,f_);p_=np.linalg.solve(I_-A_.T,l_);T_=1-s_;pn=np.linalg.solve(I_-(A_*T_).T,l_*T_);cn=l_+A_.T@pn
    L0=p_@f_;L1=pn@f_;w1=max(w1,abs(L1-(L0-(s_*cn*x_).sum()))/L0);w2=max(w2,(cn-p_).max()/p_.max(),(l_-cn).max());N_+=1
    u=q.uniform(0,.9);Lu=np.linalg.solve(I_-(A_*(1-u)).T,l_*(1-u))@f_;R_=np.linalg.solve(I_-A_.T,p_)@f_/L0;w3=max(w3,(1-u)**R_-Lu/L0)
print('70.63 economies',N_,'largest error of the formula',w1,'bounds broken by',max(w2,0),'Jensen bound broken by',max(w3,0))
# ---- attack on 69.68(iv): best adaptive plan by full search
w=0.;N_=0
for _ in range(20000):
    n_=q.integers(1,7);g_v=q.exponential(1,n_);qq_=q.uniform(.02,1,n_);D_=g_v.sum()+((1-qq_)/qq_*g_v).max();best=-9.;tight=-9.
    for S in range(1,2**n_):
        m=[(S>>i)&1==1 for i in range(n_)];pr=1-np.prod(1-qq_[m]);v=(1-pr)*g_v[m].sum()+pr*(g_v.sum()-D_);best=max(best,v)
    w=max(w,best);N_+=1
    assert best>-1e-9 and D_<=(g_v/qq_).sum()+1e-9
print('69.68(iv) deposits',N_,'largest gain of any plan',w,'(zero means exact)')
# ---- 69.40(iv): the lot, five keys, officers true to their oath with o=1/7, everybody else follows the attackers
M_=400000;units=(q.random((M_,5))<1/7).any(1).mean();print('69.40(iv) units left to the attacked side',units,'needed',.5*(1+.064/.936))

# the same in exact fractions, spectral radius below one checked by nonnegative inverse; first run scaled by the eigenvalue, which is zero for tables without cycles
from fractions import Fraction as F
import random
random.seed(5)
def solve(M,b):
    n=len(b);M=[r[:]+[b[i]] for i,r in enumerate(M)]
    for i in range(n):
        p=next(r for r in range(i,n) if M[r][i]!=0);M[i],M[p]=M[p],M[i];d=M[i][i];M[i]=[v/d for v in M[i]]
        for r in range(n):
            if r!=i and M[r][i]!=0:
                m=M[r][i];M[r]=[v-m*w for v,w in zip(M[r],M[i])]
    return [r[n] for r in M]
ok=0
for _ in range(400):
    n=random.randint(1,5);A=[[F(random.randint(0,9),random.randint(10*n,14*n)) for _ in range(n)] for _ in range(n)];l=[F(random.randint(1,9),7) for _ in range(n)];f=[F(random.randint(1,9),5) for _ in range(n)];sv=[F(random.randint(0,9),10) for _ in range(n)]
    I=lambda i,j:F(int(i==j));At=lambda t:[[I(i,j)-A[j][i]*t[i] for j in range(n)] for i in range(n)]
    x=solve([[I(i,j)-A[i][j] for j in range(n)] for i in range(n)],f);p=solve(At([1]*n),l);t=[1-v for v in sv];pn=solve(At(t),[a*b for a,b in zip(l,t)])
    c=[l[i]+sum(A[j][i]*pn[j] for j in range(n)) for i in range(n)];L=sum(a*b for a,b in zip(p,f));L1=sum(a*b for a,b in zip(pn,f))
    assert L1==L-sum(sv[i]*c[i]*x[i] for i in range(n)) and all(l[i]<=c[i]<=p[i] for i in range(n));ok+=1
print('70.63 in exact fractions: economies',ok,'violations 0')

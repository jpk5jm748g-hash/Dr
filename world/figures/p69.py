import sys; sys.argv=['x']; import lib; from lib import *
D=json.load(open('/home/claude/dr/world/results/figdata.json')); H=json.load(open('/home/claude/dr/world/results/hours4.json')); W=json.load(open('/tmp/wb.json')); OUT='/home/claude/n/'
R='#b03a48'
def F(k,n=2,h=2.45,w=None):
    def d(fn):
        f,a=plt.subplots(1,n,figsize=(5.93,h),gridspec_kw=dict(width_ratios=w) if w else None); fn(f,a); f.tight_layout(w_pad=2.0,pad=.3); f.savefig(OUT+k+'.pdf',backend='pgf'); plt.close(f); print(k,flush=True)
    return d
@F('f69_a')
def _(f,a):
    n=range(1,121)
    for q,c,l,p in (('0.4',T,r'$0.4$',(4,.62)),('0.2',B,r'$0.2$',(32,.62)),('0.1',O,r'$0.1$',(62,.62)),('0.05',G,r'$0.05$',(102,.48))): a[0].plot(n,D['war'][q],color=c); lab(a[0],*p,l)
    a[0].axhline(.9,color=K,lw=.8,ls='--'); lab(a[0],84,.8,r'$g/(g+\Lambda)=0.9$'); a[0].set_ylim(0,1.02); t(a[0],'Five or more survive, by $\\sigma$','warheads $n$','probability $\\rho_n$')
    q=[float(x) for x in D['war']]; ns=[next((i+1 for i,v in enumerate(D['war'][k]) if v>=.9),None) for k in D['war']]
    a[1].bar(range(4),[v or 120 for v in ns],color=[T if v else LT for v in ns],width=.62)
    for i,v in enumerate(ns): lab(a[1],i,(v or 120)+3,str(v) if v else 'above 120',ha='center')
    a[1].set_xticks(range(4)); a[1].set_xticklabels([str(x) for x in q]); a[1].set_ylim(0,136); t(a[1],'Safe number $n^*$','chance $\\sigma$ that a warhead survives','warheads')
@F('f69_b',w=[1.45,1])
def _(f,a):
    r=[('all parties',29.9,37.7),('commission',26.9,37.4),('power, funds',32.3,33.7),('peacekeepers',39.1,32.4)]
    for i,(s,x,y) in enumerate(r[::-1]):
        a[0].plot([x,y],[i,i],color=G,lw=1.2); a[0].plot(x,i,'o',color=T,ms=5.5); a[0].plot(y,i,'o',color='w',mec=K,ms=5.5)
    a[0].set_yticks(range(4)); a[0].set_yticklabels([x[0] for x in r[::-1]]); a[0].grid(axis='x'); a[0].grid(False,axis='y'); a[0].set_xticks([25,30,35,40]); a[0].set_xlim(24,42); a[0].set_ylim(-.5,3.75)
    lab(a[0],26.9,2.22,'with',ha='center'); lab(a[0],37.4,2.22,'without',ha='center'); t(a[0],'Agreements broken in five years','percent')
    a[1].bar(range(5),[46.2,30.1,31.3,25.0,37.5],color=T,width=.62)
    for i,(v,n) in enumerate(zip([46.2,30.1,31.3,25.0,37.5],[65,133,115,24,8])): lab(a[1],i,v+1,str(n),ha='center',color='#5b6068')
    a[1].set_ylim(0,54); a[1].set_xticks(range(5)); t(a[1],'Broken, percent','number of the four terms present')
@F('f70_a')
def _(f,a):
    for d,c,p in (('0.03',G,(150,.25)),('0.05',B,(300,.06)),('0.1',T,(48,.03))):
        r=np.array(D['ass'][d]); a[0].plot(r[:,0],r[:,1],color=c); a[0].plot(r[:,0],r[:,2],color=c,ls=':',lw=1); lab(a[0],*p,'$d='+d+'$')
    a[0].set_ylim(0,.5); t(a[0],'Wrong decision of an assembly','people drawn by lot','probability')
    for e,c,p in (('0.03',O,(5.6,.05)),('0.06',T,(.15,.02))):
        r=np.array(D['deb'][e]); a[1].semilogy(r[:,0],r[:,1],color=c,marker='o',ms=3); a[1].semilogy(r[:,0],r[:,2],color=c,ls=':',lw=1); lab(a[1],*p,r'$\epsilon='+e+'$')
    a[1].set_ylim(3e-3,1.3); t(a[1],'Debt for crises ever passes $Z$','$Z$ in crises','probability')
@F('f71_a',w=[1,1.35])
def _(f,a):
    v=[29.7,18.7,1.9]; a[0].bar(range(3),v,color=[G,G,O],width=.62); [lab(a[0],i,x+.7,f'{x}',ha='center') for i,x in enumerate(v)]
    a[0].set_xticks(range(3)); a[0].set_xticklabels(['output','national\nincome','household\nincome']); a[0].set_ylim(0,34); t(a[0],'Korea, third quarter 2026',None,'percent over a year')
    r=[('K84 poorest first',37,52),('K1 research',39.3,39.3),('K46 electricity',2.5,2.5),('K66 soldiers',2.4,2.4),('K2 lottery',8/7,8/7),('K59 villages',1,1),('K54 votes',.3,.3)]
    for i,(s,x,y) in enumerate(r[::-1]):
        a[1].barh(i,y,color=T,height=.6)
        if y>x: a[1].barh(i,y-x,left=x,color=LT,height=.6)
        lab(a[1],y+.7,i-.14,f'{x:.1f} to {y:.0f}'.replace('37.0','37') if y>x else f'{x:.1f}'.replace('1.0','1'))
    a[1].set_yticks(range(7)); a[1].set_yticklabels([x[0] for x in r[::-1]]); a[1].set_xlim(0,66); a[1].grid(axis='x'); a[1].grid(False,axis='y'); t(a[1],'Policies, trillion won a year')
@F('f72_a',n=1,h=2.1)
def _(f,a):
    r=[('military spending, 2025',2887,G),('interest of developing countries, 2025',1000,G),('paying all in 54 poor countries',677,O),('minimum tax of 2 percent on billionaires',225,T),('what the poor lack, exact records',116,O),('rebuilding Ukraine, a year for ten years',58.8,B)]
    for i,(s,x,c) in enumerate(r[::-1]): a.barh(i,x,color=c,height=.6); lab(a,x+25,i-.13,{1000:'almost 1,000',225:'200 to 250',2887:'2,887',58.8:'59'}.get(x,f'{x}'))
    a.set_yticks(range(6)); a.set_yticklabels([x[0] for x in r[::-1]]); a.set_xlim(0,3250); a.grid(axis='x'); a.grid(False,axis='y'); t(a,'Billion dollars a year')
@F('f73_a',h=2.7)
def _(f,a):
    C={'L':R,'LM':O,'UM':B,'H':T}; M={'L':'v','LM':'s','UM':'^','H':'o'}; N=dict(L='low',LM='lower middle',UM='upper middle',H='high')
    for g in C:
        P=[(d[1],d[6],d[2]) for d in W.values() if d[0]==g and d[1] and d[6] is not None]; a[0].scatter([p[0] for p in P],[p[1] for p in P],s=9,color=C[g],marker=M[g],alpha=.8,lw=0,label=N[g])
        P=[(d[1],d[4]) for d in W.values() if d[0]==g and d[1] and d[4] is not None]; a[1].scatter([p[0] for p in P],[p[1] for p in P],s=9,color=C[g],marker=M[g],alpha=.8,lw=0)
    for x in a: x.set_xscale('log'); x.set_xticks([300,3000,30000]); x.set_xticklabels(['300','3,000','30,000']); x.minorticks_off(); x.set_xlabel('income per head, dollars')
    k=W['Korea, Rep.']; a[1].plot(k[1],k[4],'o',color='none',mec=K,ms=7); a[1].annotate('Korea',(k[1],k[4]),(k[1]*.09,k[4]+7),arrowprops=dict(arrowstyle='-',lw=.6,color=K),fontsize=7.4)
    a[0].legend(handletextpad=.1); a[0].set_title('Below three dollars a day, percent'); a[1].set_title('Aged 65 and over, percent')
@F('f74_a')
def _(f,a):
    x=np.linspace(0,1,200); g=.85-.6*x; a[0].plot(x,x,color=G,lw=.9); a[0].plot(x,g,color=T); xs=.85/1.6; a[0].plot(xs,xs,'o',color=T,ms=5)
    a[0].plot([0,.5],[1,1],color=O); a[0].plot([.5,1],[0,0],color=O); a[0].plot(.5,1,'o',mec=O,color='w',ms=4); a[0].plot(.5,0,'o',color=O,ms=4)
    lab(a[0],.6,.6,'comes true',xytext=(.57,.55)); lab(a[0],.05,.92,'jumps: never true',color=O); lab(a[0],.62,.30,'continuous',color=T); a[0].set_xlim(0,1); a[0].set_ylim(-.04,1.06); t(a[0],'A forecast that is heard','announced $x$','what happens $f(x)$')
    k=np.arange(1,11)
    for r,c,p in ((.5,G,(6.6,.025)),(.2,B,(5.6,3.5e-4)),(.05,T,(1.1,8e-6))): a[1].semilogy(k,r**k,color=c,marker='o',ms=3); lab(a[1],*p,f'$r={r}$')
    a[1].set_ylim(1e-6,1); t(a[1],'The two sides act differently','times the word is sent, $k$','probability')
@F('f75_a')
def _(f,a):
    for e,c,p in (('0.1',T,(20,.003)),('0.05',B,(400,.05))):
        r=np.array(D['samp'][e]); a[0].semilogy(r[:,0],r[:,1],color=c); a[0].semilogy(r[:,0],r[:,2],color=c,ls=':',lw=1); lab(a[0],*p,r'$\varepsilon='+e+'$')
    a[0].set_ylim(1e-3,1.3); a[0].set_xlim(0,620); t(a[0],'Sample misses by more than $\\varepsilon$','people drawn $m$','probability, worst case')
    b=a[1]; th=np.linspace(0,np.pi/2,100); u,v=9*np.cos(th),5*np.sin(th); b.plot(u,v,color=G); j=(u+v).argmax(); b.plot(u[j],v[j],'o',color=T,ms=5); s=u[j]+v[j]; b.plot([0,s],[s,0],color=T,lw=1); b.plot([0,7],[0,7],color=K,lw=.8,ls='--'); b.plot(s/2,s/2,'o',color=O,ms=5)
    i=abs(u-v).argmin(); b.plot(u[i],v[i],'o',color='w',mec=O,ms=5); lab(b,s/2+.35,s/2+.15,'with payments'); lab(b,.8,2.75,'without'); lab(b,u[j]+.3,v[j]+.25,'largest sum'); b.annotate('',(u[i],v[i]),(2.8,2.95),arrowprops=dict(arrowstyle='-',lw=.5,color=G)); b.set_xlim(0,11); b.set_ylim(0,8.2); t(b,'Best for the worst off','gain of the first','gain of the second')
@F('f76_a')
def _(f,a):
    d=D['fr']; h=np.array(d['h'])/sum(d['h']); a[0].bar(range(21),h,color=LT,width=.85); a[0].set_ylim(0,.56)
    for x,c,s,y in ((d['mean'],T,'mean',.5),(d['end'],B,'end of a tie',.38),(d['frm'],O,'friends of a person',.26)): a[0].axvline(x,color=c,lw=1.4,ymax=y/.56); lab(a[0],x+.5 if x<10 else 13.5,y-.02,s+f': {x:.1f}',ha='left' if x<10 else 'right',color=c)
    a[0].set_xlim(0,20.6); t(a[0],'Friends in a grown network','number of friends (last bar: 20 or more)','share of people')
    r=np.array(D['thr']); a[1].fill_between(r[:,0],r[:,1],r[:,3],color=LT,lw=0); a[1].plot(r[:,0],r[:,2],color=T); lab(a[1],1,8,'almost nobody'); lab(a[1],14.6,90,'nearly all'); a[1].set_ylim(0,103); t(a[1],'Crowd of a hundred people','spread of the thresholds, mean 25','people who join')
@F('f77_a')
def _(f,a):
    k=np.linspace(.01,9,400); fk=k**.4*1.6-.05*k; n=.12; c=fk-n*k; ks=(1.6*.4/(n+.05))**(1/.6); a[0].plot(k*0+k,c*1,color=T) if False else None
    k=np.linspace(.01,22,500); c=1.6*k**.4-.05*k-n*k; j=c.argmax(); a[0].axvspan(k[j],22,color='#f4ded0',lw=0); a[0].plot(k,c,color=T); a[0].plot(k[j],c[j],'o',color=T,ms=5); lab(a[0],k[j]+.5,.35,"too much: $f'(k)<n$"); lab(a[0],1.6,.35,"$f'(k)>n$"); a[0].set_xlim(0,22); a[0].set_ylim(0,c.max()*1.15); t(a[0],'Consumption that lasts','capital per worker $k$','per worker')
    T_=np.linspace(0,150,300); g=.02; x=np.exp(g*T_); a[1].plot(T_,x/(1+x)*1,color=O); a[1].plot(T_,np.full(300,.5),color=T); lab(a[1],20,.80,'fixed proportion',color=O); lab(a[1],78,.43,'same hours of service',color=T); a[1].set_ylim(0,1); t(a[1],'Share of work in services','years, goods improve by two percent a year')
@F('f78_a')
def _(f,a):
    for p,c,q in (('0.7',T,(30,1.02)),('0.6',B,(66,.88)),('0.55',O,(140,.80)),('0.51',G,(140,.65)),('0.45',R,(120,.17))): r=np.array(D['jury'][p]); a[0].plot(r[:,0],r[:,1],color=c); lab(a[0],*q,f'$p={p}$')
    a[0].set_ylim(0,1.08); t(a[0],'The majority is right','people','probability')
    r=np.array(D['sp']); q=np.array(D['spc'])
    for p,c,l in ((.7,T,(9,1.2e-4)),(.6,B,(31,1.3e-3)),(.55,O,(45,.045))): s=r[(r[:,0]==p)&(r[:,2]>3e-5)]; a[1].semilogy(s[:,3],s[:,2],color=c,marker='.',ms=4); lab(a[1],*l,f'$p={p}$'); z=q[q[:,0]==p][0]; a[1].plot(z[3],z[2],'o',color='none',mec=K,ms=7)
    a[1].set_xlim(0,72); t(a[1],'Fast or right','mean number of hints','error')
@F('f78_b')
def _(f,a):
    s=1.;t0=0.;x=[];y=[];al=1.5;Rr=.8;tt=[]
    while t0<30:
        dt=-s*np.log(Rr); z=np.linspace(0,dt,30); x+=list(t0+z); y+=list(np.exp(-z/s)); x.append(np.nan); y.append(np.nan); t0+=dt; tt.append(t0); s*=1+al*(1-Rr)
    a[0].plot(x,y,color=T,lw=1.3); z=np.linspace(0,8,100); a[0].plot(z,np.exp(-z),color=G,lw=1.2); a[0].axhline(.8,color=K,lw=.7,ls='--'); lab(a[0],3.2,.1,'without repetition',color='#5b6068'); lab(a[0],14,.71,'repeat at 0.8'); a[0].set_xlim(0,30); a[0].set_ylim(0,1.04); t(a[0],'Remembering','time, in units of the first strength','chance to know')
    tm=np.arange(101)*.4
    for r in D['lang']['1.3']: a[1].plot(tm[:len(r)],r,color=O,lw=1.2)
    for r in D['lang']['0.7']: a[1].plot(tm[:len(r)],r,color=T,lw=1.2)
    lab(a[1],23,.9,'$a=1.3$: one dies out',color=O); lab(a[1],23,.42,'$a=0.7$: both stay',color=T); a[1].set_ylim(-.02,1.02); t(a[1],'Speakers of a language','time','share')

import sys; sys.argv=['x']; import lib; from lib import *
D=json.load(open('/home/claude/dr/world/results/figdata.json')); H=json.load(open('/home/claude/dr/world/results/hours4.json')); W=json.load(open('/tmp/wb.json')); OUT='/home/claude/n/'
R='#b03a48'
def F(k,n=2,h=2.45,w=None):
    def d(fn):
        f,a=plt.subplots(1,n,figsize=(5.93,h),gridspec_kw=dict(width_ratios=w) if w else None); fn(f,a); f.tight_layout(w_pad=2.0,pad=.3); f.savefig(OUT+k+'.pdf',backend='pgf'); plt.close(f); print(k,flush=True)
    return d

from matplotlib.patches import Rectangle,FancyBboxPatch
@F('f79_a',w=[1.05,1],h=2.6)
def _(f,a):
    b=a[0]; b.axis('off'); b.set_xlim(0,10); b.set_ylim(0,7.4); b.grid(False)
    P=[(1.2,5.3),(2.6,3.4),(1.1,1.5),(5.6,6),(5.4,2.6),(8.6,5.2),(8.3,1.4),(7,3.8)]
    A=[(0,1),(1,2),(0,2),(3,4),(3,7),(4,7),(5,7),(6,7),(4,6),(3,5)]; C=[(0,3),(1,4),(2,4)]
    b.add_patch(FancyBboxPatch((.35,.75),3,5.4,boxstyle='round,pad=.1,rounding_size=.5',fc=LT,ec='none'))
    for i,j in A: b.plot(*zip(P[i],P[j]),color='#b9bec6',lw=1.1,zorder=1)
    for i,j in C: b.plot(*zip(P[i],P[j]),color=O,lw=2,zorder=1)
    for i,p in enumerate(P): b.plot(*p,'o',ms=10,color=T if i<3 else 'w',mec=T if i<3 else K,mew=1,zorder=3)
    b.plot([3.95,3.95],[.6,6.6],color=O,lw=.9,ls='--'); lab(b,1.7,.05,'group $A$',ha='center'); lab(b,4.15,.6,'links into $A$: $c^-(A)$',color=O); b.set_title('The narrowest place')
    r=[(x,y) for x,y in D['dis'] if y is not None]; x0=r[0][0]; a[1].axvspan(0,x0,color='#f4ded0',lw=0); a[1].plot(*zip(*r),color=T); a[1].set_xlim(0,1); a[1].set_ylim(0,3.9); lab(a[1],x0/2,1.8,'no plan\nholds',ha='center'); lab(a[1],x0+.02,3.42,'all of $\\Lambda^0$'); a[1].axhline(r[-1][1],color=K,lw=.7,ls='--'); t(a[1],'What patience is worth','weight of the future $\\delta$','gain for all $\\Lambda$')
@F('f79_b')
def _(f,a):
    d=[(.81,25.6,'3/4, 32'),(.72,18.7,'1/2, 40'),(.38,39.0,'1/2, 48'),(.27,61.1,'3/4, 40'),(.16,85.1,'3/4, 48'),(1,9.8,'1/2, 32')]
    for x,y,s in d[:5]: a[0].plot(x,y,'o',color=T,ms=5.5); lab(a[0],x+.03 if x<.7 else x-.02,y-1 if x<.7 else (y+4 if x>.8 else y-9),s,ha='left' if x<.7 else 'center')
    a[0].plot(1,9.8,'o',color='w',mec=K,ms=5.5); lab(a[0],1.0,14,'none\nenough',ha='center'); a[0].set_xlim(0,1.12); a[0].set_ylim(0,100); t(a[0],'Fear keeps people from beginning','faith that is needed, $\\pi^*$','begin with cooperation, percent')
    r=[('to Aug.\\ 2024',12.3,19.5),('to July 2025',22.5,11.0),('to July 2026',38.0,11.9),('suppliers',172,28.5)]
    for i,(s,x,y) in enumerate(r): a[1].bar(i-.2,x,width=.38,color=T); a[1].bar(i+.2,y,width=.38,color=G); lab(a[1],i-.2,x+3,f'{x:g}',ha='center'); lab(a[1],i+.22,y+3,f'{y:g}',ha='center')
    a[1].axhline(100,color=O,lw=1,ls='--'); lab(a[1],-.4,104,'promised for the countryside',color=O); a[1].set_xticks(range(4)); a[1].set_xticklabels(['to Aug.\n2024','to July\n2025','to July\n2026','suppliers']); a[1].set_ylim(0,190)
    a[1].legend(handles=[Rectangle((0,0),1,1,color=T),Rectangle((0,0),1,1,color=G)],labels=['private firms','public bodies'],loc='upper left',bbox_to_anchor=(0,1)); t(a[1],'Gifts, billion won a year')
@F('f79_c')
def _(f,a):
    x,p3,g1,g2=map(np.array,H['plan3']); p3=p3/1000; m=p3<0; a[0].fill_between(x,p3,0,where=m,color='#f4ded0',lw=0); a[0].fill_between(x,p3,0,where=~m,color=LT,lw=0); j=np.where(np.diff(x)>0)[0]
    q=p3.copy(); q[[39,79]]=q[[39,79]]; a[0].plot(x,q,color=O); a[0].plot(x,g1/1000,color=T); a[0].axhline(0,color=K,lw=.6); a[0].set_xlim(0,600); a[0].set_ylim(-12,30); lab(a[0],80,-11,'loses'); lab(a[0],395,17,'one price\nfor all',color=O,ha='right'); lab(a[0],440,3.6,'with records',color=T); t(a[0],'Gain of a household, thousand won a month','use before, kWh a month')
    g=H['agg']
    for y,c,s,p in zip(g[1:],(G,B,T),('0.1','0.2','0.3'),((131,.6),(131,3.9),(131,10.2))): a[1].plot(g[0],y,color=c); lab(a[1],*p,s,color=c if c!=G else '#5b6068')
    a[1].axhline(0,color=K,lw=.6); a[1].plot(174.9,0,'o',color=K,ms=4.5); a[1].annotate('about 175 won\nfor every response',(174.9,0),(192,7),arrowprops=dict(arrowstyle='-',lw=.6,color=K),fontsize=7.4); a[1].set_xlim(95,280); t(a[1],'Change of total use, percent','price of a kWh, won')
@F('f79_d')
def _(f,a):
    r=np.array([[1,0,98.9,0,195.8,0,290.5],[2,25.8,75.3,51.3,149.1,76.4,221.7],[4,38.4,63.2,76.3,125.3,113.7,186.3],[12,46.8,55,92.8,109.2,138.2,162.4]])
    for k,c,v,s in ((1,G,50.9,'0.1'),(3,B,101,'0.2'),(5,T,150.4,'0.3')): a[0].fill_between(r[:,0],r[:,k],r[:,k+1],color=c,alpha=.2,lw=0); a[0].plot(r[:,0],r[:,k],color=c,lw=1); a[0].plot(r[:,0],r[:,k+1],color=c,lw=1); a[0].axhline(v,color=c,lw=.8,ls='--'); lab(a[0],12.25,v+5,s,color=c if c!=G else '#5b6068')
    a[0].set_xlim(1,13.4); a[0].set_xticks([1,2,4,8,12]); a[0].set_ylim(0,295); t(a[0],'The gain that the meters show','steps $N$','billion won a year')
    for i,(lo,m,hi) in enumerate(((92,125,166),(187,255,338),(286,390,516))): a[1].plot([lo,hi],[i,i],color=LT,lw=9,solid_capstyle='butt'); a[1].plot(m,i,'o',color=T,ms=5); lab(a[1],lo-8,i-.08,str(lo),ha='right'); lab(a[1],hi+8,i-.08,str(hi))
    lab(a[1],255,1.24,'same shape of use',ha='center'); a[1].set_yticks(range(3)); a[1].set_yticklabels(['0.1','0.2','0.3']); a[1].set_ylim(-.5,2.6); a[1].set_xlim(20,570); a[1].grid(axis='x'); a[1].grid(False,axis='y'); t(a[1],'All joint tables, tariff taken as cost','billion won a year','response')
H5=json.load(open('/home/claude/dr/world/results/hours5.json')); H6=json.load(open('/home/claude/dr/world/results/hours8.json'))
@F('f79_e',h=2.6,w=[1.35,1])
def _(f,a):
    C={'s':O,'w':B,'o':T}; k=lambda m:'s' if m in (6,7,8) else 'w' if m in (11,12,1,2) else 'o'
    for y,m,d,e in H6['month']: a[0].plot(y+(m-.5)/12,d,{'s':'o','w':'s','o':'^'}[k(m)],color=C[k(m)],ms=3.4)
    a[0].axhline(40.9,color=K,lw=.8,ls='--'); a[0].axhline(23.3,color=T,lw=.8,ls='--'); lab(a[0],2019.9,42.3,'needed in summer, winter'); lab(a[0],2019.9,24.7,'needed in other months',color=T)
    a[0].plot([],[],'o',color=O,ms=3.6,label='summer'); a[0].plot([],[],'s',color=B,ms=3.6,label='winter'); a[0].plot([],[],'^',color=T,ms=3.6,label='spring, autumn'); a[0].legend(loc='upper left',bbox_to_anchor=(0,1.02),ncol=3,handletextpad=.1,columnspacing=.8); a[0].set_ylim(-4,68); a[0].set_xlim(2019.8,2027.1); a[0].set_xticks(range(2020,2028)); t(a[0],'Wholesale price: dear hours minus others, won')
    v=[tuple(H6['lines'][k][n]+(H6['lines']['tot'][n] if k=='homes' else 0) for k in ('en','tot','homes')) for n in ('summer','winter','spring, autumn')]
    for i,x in enumerate(v):
        z=(40.9,40.9,23.3)[i]
        for j,c in enumerate((G,T,O)): a[1].bar(i+(j-1)*.28,x[j],width=.26,color=c); lab(a[1],i+(j-1)*.28,(z if x[j]<z and z-x[j]<9 else x[j])+2,f'{x[j]:.0f}',ha='center',fontsize=6.8)
        a[1].plot([i-.43,i+.43],[z,z],color=K,lw=1.1,ls='--')
    a[1].set_xticks(range(3)); a[1].set_xticklabels(['summer','winter','spring,\nautumn']); a[1].set_ylim(0,142); a[1].legend(handles=[Rectangle((0,0),1,1,color=c) for c in (G,T,O)]+[plt.Line2D([],[],color=K,lw=1.1,ls='--')],labels=['fuel alone','with readiness','with lines as well','needed'],loc='upper right'); t(a[1],'All seven years, won per kWh')
@F('f79_f')
def _(f,a):
    R_=[x for x in H6['rows'] if x[0]!='all']
    for i,x in enumerate(R_):
        for j,c in enumerate((G,T,O)): y=x[1+j]; a[0].bar(i+(j-1)*.28,y,width=.26,color=c); lab(a[0],i+(j-1)*.28,y+1.2 if y>0 else y-4.6,f'{y:.0f}'.replace('-','$-$'),ha='center',fontsize=5.6)
    a[0].axhline(0,color=K,lw=.6); a[0].set_xticks(range(7)); a[0].set_xticklabels([x[0] for x in R_]); a[0].set_ylim(-54,86); a[0].legend(handles=[Rectangle((0,0),1,1,color=c) for c in (G,T,O)],labels=['fuel alone','with readiness','with lines as well'],loc='upper left',ncol=1); t(a[0],'Tariff against one price, billion won a year')
    d=np.array([10,20,30,50]); a[1].plot(np.linspace(0,50,60),np.linspace(0,50,60)**2/100,color=K,lw=1,ls='--'); a[1].plot([0,*d],[0,.32,1.28,2.83,8.07],color=T,marker='o',ms=4); lab(a[1],27,13.5,'bound $\\delta^2$'); lab(a[1],35,2,'largest found',color=T); a[1].set_xlim(0,52); a[1].set_ylim(0,26); t(a[1],'Loss if hours are unknown, percent','groups differ by at most $\\delta$, percent')
@F('f79_g')
def _(f,a):
    x,y=map(np.array,H['phi']); y=y/1000
    for lo,hi in ((0,40),(40,80),(80,140)): a[0].plot(x[lo:hi],y[lo:hi],color=T)
    a[0].axhline(0,color=K,lw=.6); ph={1:230,2:289,3:298,4:307}
    for k,v in ph.items(): a[0].plot(v,H['life']['phi'][str(k)]/1000,'o',color=O if k<3 else B,ms=4)
    a[0].annotate('one, two, three, four\npersons in a home',(262,-13.9),(125,4),arrowprops=dict(arrowstyle='-',lw=.6,color=K),fontsize=7.4); a[0].set_xlim(0,600); a[0].set_ylim(-19,17); t(a[0],'What the supplier has, thousand won a month','use under the old tariff, kWh a month')
    z=H5['thr']; a[1].plot([2,5,10,20,30],[100*v for v in z[0][1:]],color=T,marker='o',ms=3.5); a[1].plot([2,5,10,20,30],[100*v for v in z[2][1:]],color=G,marker='o',ms=3.5); s=H['life']['share']*100; a[1].axhline(s,color=O,lw=1.2); lab(a[1],30,s-3.6,'births, marriages, divorces,\ndeaths in a year: 4.5',color=O,ha='right',va='center') if False else lab(a[1],1,s-3.3,'all events of a year: 4.5',color=O)
    lab(a[1],8.5,18.5,'use up 3 percent',color=T); lab(a[1],3.2,48,'up 10 percent',color='#5b6068'); a[1].set_xlim(0,31); a[1].set_ylim(0,68); t(a[1],'Homes that may change, percent','spread of what is not foreseen, percent')
@F('f79_h',n=1,h=2.75)
def _(f,a):
    a.axis('off'); a.set_xlim(0,100); a.set_ylim(0,46)
    def box(x,y,w,h,s,fc,ec,**k): a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=1.2',fc=fc,ec=ec,lw=.8)); a.text(x+w/2,y+h/2,s,ha='center',va='center',**{**dict(fontsize=7.6,color=K),**k})
    for y,c,l,m in ((33,'#e3eefb','knowledge, new ways to produce','what the narrowest group gains'),(19,LT,'honest accounts, pledges, lasting institutions','what its neighbors can be trusted to give'),(5,'#f7e6d6','open payments, links without limits','what the links let in')):
        box(1,y,27,9,l.replace(', ',',\n',1),'w',G); box(37,y,27,9,m.replace('can be','can\nbe').replace('group','\ngroup'),c,'none'); a.annotate('',(36.4,y+4.5),(28.6,y+4.5),arrowprops=dict(arrowstyle='-|>',color=G,lw=1)); a.annotate('',(75.4,23.5),(64.6,y+4.5),arrowprops=dict(arrowstyle='-|>',color=G,lw=1))
    box(76,14.5,23,18,'',T,'none'); a.text(87.5,27.5,'$\\Lambda$',ha='center',va='center',fontsize=15,color='w'); a.text(87.5,19.2,'the sum, divided by\nthose who need it',ha='center',va='center',fontsize=7.4,color='w')
    for x,s in ((14.5,'what raises it'),(50.5,'Theorem 79.5'),(87.5,'sure gain for all')): a.text(x,44.3,s,ha='center',color='#5b6068',fontsize=7.4)

@F('f79_i')
def _(f,a):
    h=np.arange(24)+.5; a[0].axvspan(9,21,color=LT,lw=0)
    for n,c,l in (('summer',O,'summer'),('winter',B,'winter'),('spring, autumn','#5b6068','spring, autumn')): y=np.array(H6['home'][n][0]); a[0].plot(h,y/y.mean(),color=c,label=l)
    a[0].set_xlim(0,24); a[0].set_xticks(range(0,25,3)); a[0].set_ylim(.6,1.62); a[0].legend(loc='upper left',ncol=1); lab(a[0],15,.64,'dear hours',ha='center'); t(a[0],'Use of homes on weekdays','hour of the day','mean of the day = 1')
    a[1].axvspan(9,21,color=LT,lw=0); x=np.arange(24)
    a[1].bar(x+.29,100*np.array(H6['hr']['homes']),width=.4,color=O); a[1].bar(x+.71,100*np.array(H6['hr']['all']),width=.4,color=T); a[1].set_xlim(0,24); a[1].set_xticks(range(0,25,3)); a[1].set_ylim(0,26)
    a[1].legend(handles=[Rectangle((0,0),1,1,color=c) for c in (O,T)],labels=['homes alone','all users'],loc='upper left'); t(a[1],'Busiest hours of the lines, percent','hour of the day')

@F('f79_j')
def _(f,a):
    al=.5; l=2
    def S(x):
        r=0; s=[0]
        for v in x: d=v-r; s.append(s[-1]+(d if d>=0 else l*d)); r+=al*d
        return s
    T_=15; n=np.arange(T_+1)
    for x,c,lb,yy in (([1]*5+[0]*10,O,'ends after five years',-2.55),([1]*T_,B,'lasts',1.35),([1+.1*i for i in range(T_)],T,'rises',3.45)): z=S(x); a[0].plot(n,z,color=c); lab(a[0],14.8,yy,lb,ha='right',color=c)
    a[0].axhline(0,color=K,lw=.6); a[0].set_xlim(0,15); a[0].set_ylim(-3,5.4); t(a[0],'What is felt, added up','years')
    A=.9; dl=.9998; ro=dl*A/(1-dl*(1-A)); N=np.arange(1,31); w=1/(dl*A); k=[w*sum(ro**-j for j in range(m)) for m in N]; s_=[w*sum((dl*A)**-j for j in range(m)) for m in N]
    a[1].plot(N,s_,color=O); a[1].plot(N,k,color=T); a[1].plot(N,N*w,color=K,lw=1,ls='--'); a[1].set_xlim(1,30); a[1].set_ylim(0,240); a[1].set_xticks([1,10,20,30]); lab(a[1],17.5,150,'starts again\nafter a failure',ha='center',color=O); lab(a[1],29.5,4,'kept, or paid each time',ha='right',color=T); t(a[1],'Least prize, in days of effort','number of successes $N$')

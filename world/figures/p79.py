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
    for i,(lo,m,hi) in enumerate(((87,121,161),(176,247,328),(270,377,500))): a[1].plot([lo,hi],[i,i],color=LT,lw=9,solid_capstyle='butt'); a[1].plot(m,i,'o',color=T,ms=5); lab(a[1],lo-8,i-.08,str(lo),ha='right'); lab(a[1],hi+8,i-.08,str(hi))
    lab(a[1],247,1.24,'same shape of use',ha='center'); a[1].set_yticks(range(3)); a[1].set_yticklabels(['0.1','0.2','0.3']); a[1].set_ylim(-.5,2.6); a[1].set_xlim(20,570); a[1].grid(axis='x'); a[1].grid(False,axis='y'); t(a[1],'All joint tables, tariff taken as cost','billion won a year','response')
@F('f79_e',h=2.6)
def _(f,a):
    h=np.arange(1,25)
    for k,c,s,p in (('August',O,'August',(13.4,184)),('December',B,'December',(12.5,137)),('early October',T,'early October',(10.6,96))):
        y=np.array([np.nan if v is None else v for v in H[k]['work']]); a[0].step(h-.5,y,where='mid',color=c,lw=1.4); lab(a[0],*p,s,color=c)
    a[0].axvspan(9,21,color='#f1f3f5',lw=0,zorder=0); lab(a[0],15,202,'dear hours of the tariff',ha='center',color='#5b6068'); a[0].set_xlim(0,24); a[0].set_xticks([0,6,9,12,18,21,24]); a[0].set_ylim(78,210); t(a[0],'Wholesale price on weekdays, 2026','hour of the day','won per kWh')
    e=np.linspace(0,120,200); S=[('December',49.6,B,81.8,1),('August',43.6,O,81.8,0),('early October',4.9,T,46.6,0)]
    for n,d,c,ps,_i in S: y=e*(2*d-e)/1000; a[1].plot(e,y,color=c,lw=1.3); a[1].plot(ps,ps*(2*d-ps)/1000,'o',color=c,ms=5.5); a[1].plot(d,d*d/1000,'o',color='w',mec=c,ms=4.5)
    a[1].axhline(0,color=K,lw=.6); a[1].set_ylim(-2.6,3.1); a[1].set_xlim(0,112); lab(a[1],52,2.55,'December',color=B); lab(a[1],22,.75,'August',color=O); lab(a[1],50,-1.95,'early October',color=T); t(a[1],'Tariff (full) and best (open)','posted difference $e$, won','$e(2d-e)$, thousands')
@F('f79_f')
def _(f,a):
    N=['August','December','early October']; L=['summer','winter','spring,\nautumn']
    for i,n in enumerate(N):
        for j,(k,c) in enumerate((('tariff',O),('best2',LT),('hour',T))): v=H[n][k]; a[0].bar(i+(j-1)*.26,v,width=.24,color=c); lab(a[0],i+(j-1)*.26,v+.4 if v>=0 else v-1.6,f'{v:.1f}'.replace('-','$-$'),ha='center',fontsize=6.8)
    a[0].axhline(0,color=K,lw=.6); a[0].set_xticks(range(3)); a[0].set_xticklabels(L); a[0].set_ylim(-12.5,27); a[0].legend(handles=[Rectangle((0,0),1,1,color=c) for c in (O,LT,T)],labels=['tariff as posted','best two prices','price of every hour'],loc='upper right',bbox_to_anchor=(1.02,1.03),ncol=1); t(a[0],'Against one price, billion won a year')
    d=np.array([10,20,30,50]); a[1].plot(np.linspace(0,50,60),np.linspace(0,50,60)**2/100,color=K,lw=1,ls='--'); a[1].plot([0,*d],[0,.32,1.28,2.83,8.07],color=T,marker='o',ms=4); lab(a[1],27,13.5,'bound $\\delta^2$'); lab(a[1],35,2,'largest found',color=T); a[1].set_xlim(0,52); a[1].set_ylim(0,26); t(a[1],'Loss if hours are unknown, percent','groups differ by at most $\\delta$, percent')
@F('f79_g')
def _(f,a):
    x,y=map(np.array,H['phi']); y=y/1000
    for lo,hi in ((0,40),(40,80),(80,140)): a[0].plot(x[lo:hi],y[lo:hi],color=T)
    a[0].axhline(0,color=K,lw=.6); ph={1:230,2:289,3:298,4:307}
    for k,v in ph.items(): a[0].plot(v,H['life']['phi'][str(k)]/1000,'o',color=O if k<3 else B,ms=4)
    a[0].annotate('one, two, three, four\npersons in a home',(262,-13.9),(125,4),arrowprops=dict(arrowstyle='-',lw=.6,color=K),fontsize=7.4); a[0].set_xlim(0,600); a[0].set_ylim(-19,17); t(a[0],'What the supplier has, thousand won a month','use under the old tariff, kWh a month')
    r=np.array(H['life']['thr'])*100; a[1].plot(r[:,0],r[:,1],color=T,marker='o',ms=3.5); a[1].plot(r[:,0],r[:,2],color=G,marker='o',ms=3.5); s=H['life']['share']*100; a[1].axhline(s,color=O,lw=1.2); lab(a[1],30,s-3.6,'births, marriages, divorces,\ndeaths in a year: 4.5',color=O,ha='right',va='center') if False else lab(a[1],1,s-3.3,'all events of a year: 4.5',color=O)
    lab(a[1],6,27,'use up 3 percent',color=T); lab(a[1],3.6,46,'up 20 percent',color='#5b6068'); a[1].set_xlim(0,31); a[1].set_ylim(0,68); t(a[1],'Homes that may change, percent','spread of what is not foreseen, percent')
@F('f79_h',n=1,h=2.75)
def _(f,a):
    a.axis('off'); a.set_xlim(0,100); a.set_ylim(0,46)
    def box(x,y,w,h,s,fc,ec,**k): a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=1.2',fc=fc,ec=ec,lw=.8)); a.text(x+w/2,y+h/2,s,ha='center',va='center',**{**dict(fontsize=7.6,color=K),**k})
    for y,c,l,m in ((33,'#e3eefb','knowledge, new ways to produce','what the narrowest group gains'),(19,LT,'honest accounts, pledges, lasting institutions','what its neighbors can be trusted to give'),(5,'#f7e6d6','open payments, links without limits','what the links let in')):
        box(1,y,27,9,l.replace(', ',',\n',1),'w',G); box(37,y,27,9,m.replace('can be','can\nbe').replace('group','\ngroup'),c,'none'); a.annotate('',(36.4,y+4.5),(28.6,y+4.5),arrowprops=dict(arrowstyle='-|>',color=G,lw=1)); a.annotate('',(75.4,23.5),(64.6,y+4.5),arrowprops=dict(arrowstyle='-|>',color=G,lw=1))
    box(76,14.5,23,18,'',T,'none'); a.text(87.5,27.5,'$\\Lambda$',ha='center',va='center',fontsize=15,color='w'); a.text(87.5,19.2,'the sum, divided by\nthose who need it',ha='center',va='center',fontsize=7.4,color='w')
    for x,s in ((14.5,'what raises it'),(50.5,'Theorem 79.5'),(87.5,'sure gain for all')): a.text(x,44.3,s,ha='center',color='#5b6068',fontsize=7.4)

import openpyxl,sys,json
import numpy as np
from collections import defaultdict
rng=np.random.default_rng(20261224)
# delta,g,l, players, cooperation (Heller-Tubul Table 3)
T={1:(.9,.33,.11,38,74),2:(.75,.75,1.25,20,42),3:(.75,.83,.5,20,25),4:(.875,2,2,20,24),5:(.75,1,1,20,19),6:(.75,2,2,40,17),7:(.5,2,2,20,14),8:(.875,.5,3.5,20,11),9:(.75,.5,3.5,20,5),10:(.75,1,8,20,1),11:(.8,1.17,.83,36,31),12:(.75,.83,1.17,60,38),13:(.75,1.17,.83,42,36),14:(.75,.09,.57,44,76),15:(.5,.09,.57,46,35),16:(.75,2.57,1.86,44,20),17:(.5,.67,.87,50,18),18:(.5,2.57,1.86,44,10),19:(.75,.67,.87,38,59),20:(.75,.09,.57,164,62),21:(.95,2.57,1.86,36,50),22:(.5,.09,.57,140,48),23:(.9,2.57,1.86,168,33),24:(.75,2.57,1.86,114,21),25:(.5,2.57,1.86,50,9),26:(.75,1,1,22,43),27:(.75,2,2,28,21),28:(.9,1,1,102,54),29:(.75,.4,.4,50,65),30:(.875,.33,.33,48,74),31:(.75,1,.5,114,48),32:(.75,1,.25,56,55)}
# codes of the data file -> rows of the table, by paper, number of subjects and delta (checked below)
C={4:25,5:22,6:18,7:17,8:15,9:7,10:27,11:26,12:31,13:32,14:9,15:10,16:2,17:3,18:13,19:12,20:24,21:20,22:16,23:19,24:14,25:29,26:6,27:5,28:11,29:30,30:8,31:4,32:28,33:23,34:1,35:21}
assert sorted(C.values())==list(range(1,33))
ws=openpyxl.load_workbook(sys.argv[1],read_only=True).worksheets[0]
R=[]
for i,r in enumerate(ws.iter_rows(values_only=True)):
    if i and r[2] is not None: R.append((C[int(r[2])],r[1],r[3],int(r[4]),int(r[5]),r[6]=='coop',r[7]=='coop'))
print('rows',len(R))
M=defaultdict(list);pap=defaultdict(set)
for t,p,i,s,k,a,b in R: M[t,p,i,s].append((k,a,b));pap[t].add(p)
print('treatments',{t:sorted(pap[t]) for t in sorted(pap)})
print('%3s %5s %5s %5s | %4s %4s %5s %5s %6s'%('t','delta','g','l','subj','tab','coop','tab','rounds(1/(1-d))'))
out=[];B=2000
def agg(S,d,g,l):
    # S rows: per match [n, cc, cd, dc, dd, firstC, pay, dfirst&oc, dfirst&od]
    n,cc,cd,dc,dd,f,pay,d1c,d1d=S.sum(0);m=len(S)
    return n
for t in sorted({k[0] for k in M}):
    d,g,l,np_,ct=T[t];sub=defaultdict(list);gaps=0
    for (tt,p,i,s),v in M.items():
        if tt!=t: continue
        v.sort()
        if [x[0] for x in v]!=list(range(1,len(v)+1)): gaps+=1;continue
        a=np.array([x[1] for x in v]);b=np.array([x[2] for x in v])
        cc=(a&b).sum();cd=(a&~b).sum();dc=(~a&b).sum();dd=(~a&~b).sum()
        sub[p,i].append((len(v),cc,cd,dc,dd,a[0],cc-l*cd+(1+g)*dc,(~a[0])&b[0],(~a[0])&~b[0],b[1:].sum(),len(v)-1))
    assert len(sub)==np_,(t,len(sub),np_)
    ids=list(sub);A=[np.array(sub[i],float) for i in ids]
    # per subject sums
    def sums(x):
        c=x[:,5]==1
        return np.array([x[:,0].sum(),x[:,1].sum(),x[:,2].sum(),x[:,3].sum(),x[:,4].sum(),c.sum(),len(x),x[c,6].sum(),x[~c,6].sum(),x[:,7].sum(),x[:,8].sum(),x[c,9].sum(),x[c,10].sum(),x[~c,9].sum(),x[~c,10].sum()])
    Q=np.array([sums(x) for x in A])
    def stat(q):
        n,cc,cd,dc,dd,fc,m,pc,pd,d1c,d1d,oc,ocn,od,odn=q
        give=(g*cc+l*cd)/n;coop=(cc+cd)/n;first=fc/m
        D=(1-d)*(pc/max(fc,1)-pd/max(m-fc,1))
        loss=2-2*(cc-l*cd+(1+g)*dc)/n   # per pair and round; both sides of a pair are in the data on average
        # social cost of first-round defections, both orders averaged, per match, in units of one round
        s1=(d1c*(1-g+l)+d1d*1.)/m
        resp=oc/max(ocn,1)-od/max(odn,1)
        return give,coop,first,D,loss,s1,resp
    s0=np.array(stat(Q.sum(0)));bs=np.array([stat(Q[rng.integers(0,len(Q),len(Q))].sum(0)) for _ in range(B)])
    lo,hi=np.nanpercentile(bs,2.5,0),np.nanpercentile(bs,97.5,0)
    ml=Q[:,0].sum()/Q[:,6].sum()
    print('%3d %5.3f %5.2f %5.2f | %4d %4d %5.1f %5d %6.2f (%.2f) gaps %d'%(t,d,g,l,len(ids),np_,100*s0[1],ct,ml,1/(1-d),gaps))
    out.append(dict(t=t,d=d,g=g,l=l,n=len(ids),bound=d*(1+g),slack=d*(1+g)-g,rd=d-(g+l)/(1+g+l),give=s0[0],giveL=lo[0],giveH=hi[0],coop=s0[1],first=s0[2],D=s0[3],DL=lo[3],DH=hi[3],loss=s0[4],s1=s0[5],resp=s0[6],respL=lo[6],respH=hi[6]))
json.dump(out,open('results.json','w'),indent=1)
a=lambda k:np.array([o[k] for o in out])
def rank(x):
    x=np.asarray(x);u,inv,c=np.unique(x,return_inverse=True,return_counts=True);e=np.cumsum(c);return (e-(c-1)/2)[inv]
def sp(x,y):
    r=np.corrcoef(rank(x),rank(y))[0,1];p=np.mean([np.corrcoef(rank(x),rng.permutation(rank(y)))[0,1]>=r for _ in range(20000)]);return r,p
print('\nP1  mean cooperation where g>delta(1+g):',a('coop')[a('slack')<0].mean().round(3),'n',(a('slack')<0).sum(),' elsewhere',a('coop')[a('slack')>=0].mean().round(3),'n',(a('slack')>=0).sum(),' max/min',a('coop')[a('slack')<0].max().round(3),a('coop')[a('slack')>=0].min().round(3))
df=a('coop')[a('slack')>=0].mean()-a('coop')[a('slack')<0].mean();z=a('coop');k=(a('slack')<0).sum()
print('    permutation p',np.mean([ (lambda q:q[k:].mean()-q[:k].mean())(rng.permutation(z))>=df for _ in range(50000)]))
print('P2  given up / bound'); 
for o in out: print('  %3d give %.3f [%.3f,%.3f] bound %.3f ratio %.2f %s'%(o['t'],o['give'],o['giveL'],o['giveH'],o['bound'],o['give']/o['bound'],'VIOLATED' if o['giveL']>o['bound'] else ''))
print('    largest ratio',(a('give')/a('bound')).max())
print('P3  D and first-round cooperation')
for o in out: print('  %3d D %.3f [%.3f,%.3f] first %.2f  others respond %.2f [%.2f,%.2f]'%(o['t'],o['D'],o['DL'],o['DH'],o['first'],o['resp'],o['respL'],o['respH']))
print('    rank corr first~D',sp(a('D'),a('first')),' sign agreement',int(((a('D')>0)==(a('first')>.5)).sum()),'of',len(out))
sure=(a('DL')>0)|(a('DH')<0);print('    only treatments with D clearly nonzero:',int((((a('D')>0)==(a('first')>.5))&sure).sum()),'of',int(sure.sum()))
print('P4  first-round defections: social cost per match, and own cost if D>0')
own=(1-a('first'))*np.maximum(a('D'),0)/(1-a('d'));own2=a('first')*np.maximum(-a('D'),0)/(1-a('d'))
w=a('n');print('    social cost of first-round defection, mean over treatments',a('s1').mean().round(3),' share where defector also lost',(a('s1')[a('D')>0].sum()/a('s1').sum()).round(3))
print('    treatments where starting with defection earned more:',int((a('D')<0).sum()),'of',len(out),' mean loss of surplus per pair and round',a('loss').mean().round(3),'of 2')
print('Rival: rank corr of cooperation with slack',sp(a('slack'),a('coop')),' with risk dominance index',sp(a('rd'),a('coop')))

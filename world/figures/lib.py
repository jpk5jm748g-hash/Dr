import sys,os,json,csv,math,random,itertools as I
import numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from fractions import Fraction as Q
Z='/home/claude/z/x/';E=Z+'FOUR_GEOMETRY_ECON_R39_20261214_SLIM_CUMULATIVE/';P_=E+'PRIOR_R1_R25/';S15=P_+'SOURCE_R1_R15/'
V=Z+'FOUR_GEOMETRY_QUANT_V5_20261214_CUMULATIVE/FOUR_GEOMETRY_QUANT_V5/legacy_v4/legacy_v3/';V2=V+'legacy_v2/';V1=V2+'previous/FOUR_GEOMETRY_QUANT_V1/results/'
NZ=Z+'NZSE_R10_SLIM/NZSE_R10/';PS=Z+'PSC_R4_SLIM_CUMULATIVE_20261213/results/';SF=Z+'SFUE_R02_20261213_CUMULATIVE/SFUE_R02/R01/data/'
rd=lambda f:list(csv.DictReader(open(f,encoding='utf-8-sig')))
T,O,B,G,K='#008c80','#c8741a','#3f66b8','#8a8f98','#23303c'
LT='#cfe8e5'
plt.rcParams.update({'pgf.texsystem':'pdflatex','pgf.rcfonts':False,'pgf.preamble':r'\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}\usepackage{lmodern,amsmath,amssymb}','font.family':'serif','font.size':8,'axes.titlesize':8.6,'axes.labelsize':8,'xtick.labelsize':7.4,'ytick.labelsize':7.4,'legend.fontsize':7.4,'legend.frameon':False,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'axes.edgecolor':'#5b6068','xtick.color':'#3a4048','ytick.color':'#3a4048','axes.labelcolor':K,'text.color':K,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.6,'ytick.major.size':2.6,'axes.grid':True,'axes.grid.axis':'y','grid.color':'#e4e6e9','grid.linewidth':.5,'axes.axisbelow':True,'lines.linewidth':1.6,'lines.solid_capstyle':'round','legend.handlelength':1.5,'legend.borderaxespad':.2,'axes.titlelocation':'left','axes.titlepad':6})
R=[];OUT='/home/claude/fg/out/';os.makedirs(OUT,exist_ok=True)
from matplotlib.colors import LinearSegmentedColormap
SEQ=LinearSegmentedColormap.from_list('s',['#eef7f6','#8fcbc5','#008c80','#003f3a']);DIV=LinearSegmentedColormap.from_list('d',['#c8741a','#f0d9c2','#f2f2f2','#b9dcd8','#008c80'])
ONLY=set(sys.argv[1:])
def fig(ch,anchor,cap,n=2,h=2.85,w=None):
    "decorator: draws into n panels and records the caption"
    def d(fn):
        k='f%s_%d'%(ch,sum(r['ch']==ch for r in R)+1);R.append(dict(ch=ch,key=k,anchor=anchor,cap=' '.join(cap.split())))
        if ONLY and str(ch) not in ONLY:return
        f,a=plt.subplots(1,n,figsize=(5.93,h),gridspec_kw=dict(width_ratios=w) if w else None)
        fn(f,a);f.tight_layout(w_pad=2.0,pad=.3);f.savefig(OUT+k+'.pdf',backend='pgf');plt.close(f);print(k,flush=True)
    return d
def t(a,s,x=None,y=None):
    a.set_title(s)
    if x:a.set_xlabel(x)
    if y:a.set_ylabel(y)
def lab(a,x,y,s,**k):
    k.setdefault("color",K);k.setdefault("fontsize",7.4);a.annotate(s,(x,y),**k)
cuts=lambda n:[S for r in range(1,n+1) for S in I.combinations(range(n),r)]
def floor(g,cap):
    "largest common gain by enumerating every cut; cap[j][i] is the limit from j to i"
    n=len(g);return min((sum(g[i] for i in S)+sum(cap[j][i] for j in range(n) if j not in S for i in S))/len(S) for S in cuts(n))

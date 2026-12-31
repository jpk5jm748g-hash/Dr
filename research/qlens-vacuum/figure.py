# Figure "Vacuum film of gravity from a response record"; input: log of vacuum.py
import json,sys,re,math,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['TeX Gyre Termes','Liberation Serif','Times New Roman','DejaVu Serif'],'mathtext.fontset':'stix','font.size':8.5,'axes.linewidth':.6,'pdf.fonttype':42})
L=open(sys.argv[1]).read().split('\n'); A=json.loads([l for l in L if l.startswith('VAC DATA')][0][9:]); B=json.loads([l for l in L if l.startswith('VAC DATB')][0][9:])
G=[[float(x) for x in re.findall(r'[-+]?\d*\.?\d+(?:e-?\d+)?',l)] for l in L if l.startswith('VAC GATES')]
f,ax=plt.subplots(1,4,figsize=(7.1,2.2),gridspec_kw=dict(wspace=.46,left=.06,right=.985,bottom=.2,top=.87))
def im(a,Z,e,x,y,t,cone=False):
    m=a.imshow(np.array(Z)/999,origin='lower',extent=e,cmap='RdBu_r',vmin=-.25,vmax=.25,aspect='equal',interpolation='bicubic'); a.set_xlabel(x,labelpad=1); a.set_ylabel(y,labelpad=0); a.set_title(t,fontsize=8.5,loc='left')
    if cone:
        for s in (1,-1): a.plot([-e[1],e[1]],[-s*e[1],s*e[1]],'k--',lw=.6)
        a.set_xlim(e[0],e[1]); a.set_ylim(e[2],e[3])
im(ax[0],A['ex'],(-12,12,-12,12),r'$\omega_0\tau$',r'$\omega_0z/c$','(a)',True); im(ax[1],A['one'],(-12,12,-12,12),r'$\omega_0\tau$',r'$\omega_0z/c$','(b)',True); im(ax[2],B['XZ'],(-9,9,-9,9),r'$\omega_0x/c$',r'$\omega_0z/c$','(c)')
a=ax[3]; r=np.array([g[0] for g in G]); x=np.geomspace(.018,.55,60)
a.loglog(r,[g[2] for g in G],'o',c='#b2182b',ms=3.5,label='variance'); a.loglog(x,4/x**2*math.log(5),'-',c='#b2182b',lw=.9)
a.loglog(r,[g[4] for g in G],'s',c='#2166ac',ms=3.5,label='counting'); a.loglog(x,2*math.log(1/(2*math.sqrt(.05)))/np.log(np.sqrt(1+x/2)),'-',c='#2166ac',lw=.9)
a.set_xlabel('$r$',labelpad=1); a.set_ylabel('gates $N$',labelpad=0); a.set_title('(d)',fontsize=8.5,loc='left'); a.legend(frameon=False,fontsize=7,loc='upper right',handletextpad=.1,borderpad=0); a.set_xticks([.03,.1,.3],['0.03','0.1','0.3']); a.minorticks_off(); a.set_ylim(10,2e5); a.set_box_aspect(1)
f.savefig(sys.argv[2])

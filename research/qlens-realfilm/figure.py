"""Figure 104.5 from the arrays in log.txt"""
import re,base64,zlib,numpy as np,sys,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['TeX Gyre Termes','Liberation Serif','Times New Roman','DejaVu Serif'],'mathtext.fontset':'stix','font.size':8.5,'axes.linewidth':.6,'pdf.fonttype':42})
A={}
for l in open(sys.argv[1],encoding='utf8',errors='ignore'):
    g=re.search(r'ARR (\w+) ([\dx]+) (\S+)',l)
    if g: A[g[1]]=np.frombuffer(zlib.decompress(base64.b64decode(g[3])),np.float32).reshape([int(q) for q in g[2].split('x')])
f,ax=plt.subplots(1,4,figsize=(7.1,2.15),gridspec_kw=dict(wspace=.45,left=.055,right=.99,bottom=.2,top=.87)); kw=dict(width=.5,length=2.5,labelsize=7.5)
a=ax[0]; m,R,s=A['m'],A['R'],A['s']; a.fill_between(m,R-s,R+s,color='#9cc3e6',lw=0); a.plot(m,R,'-',c='#1d4f86',lw=.7); a.set_yscale('log'); a.set_xlim(.3,5); a.set_ylim(.05,60); a.set_xlabel(r'$\mu$ (GeV)',labelpad=1); a.set_ylabel(r'$R$',labelpad=0); a.set_title('(a) measured',fontsize=8.5,loc='left')
Z=A['F2re']; a=ax[1]; a.imshow(Z,origin='lower',extent=[0,1.5,0,1.5],cmap='RdBu_r',vmin=-.25,vmax=.25,interpolation='bicubic'); a.plot([0,1.5],[0,1.5],'k--',lw=.7); a.set_xlabel(r'$r$ (fm)',labelpad=1); a.set_ylabel(r'$ct$ (fm)',labelpad=1); a.set_title('(b) film',fontsize=8.5,loc='left')
a=ax[2]; r=np.linspace(0,1.5,61)
for t,c in((0,'#1d4f86'),(16,'#b2442f'),(32,'#3d8b57')): a.fill_between(r,Z[t]-.0191,Z[t]+.0191,color=c,alpha=.25,lw=0); a.plot(r,Z[t],c=c,lw=.9,label=r'$ct=%.1f$'%(r[t]))
a.axhline(0,c='k',lw=.4); a.legend(fontsize=6.8,frameon=False,handlelength=1.1,loc='upper right',borderpad=0); a.set_xlim(0,1.5); a.set_xlabel(r'$r$ (fm)',labelpad=1); a.set_title('(c) three frames',fontsize=8.5,loc='left')
a=ax[3]; q=A['ratio']; a.fill_between(q[:,0],q[:,1]-q[:,2],q[:,1]+q[:,2],color='#9cc3e6',lw=0); a.plot(q[:,0],q[:,1],c='#1d4f86',lw=1); a.axhline(1,c='k',lw=.6,ls='--'); a.set_ylim(.6,1.9); a.set_xlim(.3,1.5); a.set_xlabel(r'$d$ (fm)',labelpad=1); a.set_title('(d) ratio to free quarks',fontsize=8.5,loc='left')
for a in ax: a.tick_params(**kw); a.set_box_aspect(1)
f.savefig('N_f_real.pdf'); f.savefig('real.png',dpi=200)

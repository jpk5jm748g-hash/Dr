"""Figure 104.6: protons against neutrons in lead-208, and the gravitational wave GW170814, from the logs of nuc.py and gw.py"""
import re,base64,zlib,numpy as np,sys,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['TeX Gyre Termes','Liberation Serif','Times New Roman','DejaVu Serif'],'mathtext.fontset':'stix','font.size':8.5,'axes.linewidth':.6,'pdf.fonttype':42})
P=np.array([[float(x) for x in l.split()[1:4]] for l in open(sys.argv[1]) if l.startswith('PT ')]); A={}
for l in open(sys.argv[2],encoding='utf8',errors='ignore'):
    g=re.search(r'ARR GW170814_(\w+) ([\dx]+) (\S+)',l)
    if g: A[g[1]]=np.frombuffer(zlib.decompress(base64.b64decode(g[3])),np.float32).reshape([int(q) for q in g[2].split('x')])
f,ax=plt.subplots(1,4,figsize=(7.1,2.15),gridspec_kw=dict(wspace=.45,left=.06,right=.99,bottom=.2,top=.87)); kw=dict(width=.5,length=2.5,labelsize=7.5); B='#1d4f86'
E,S,e=P.T; a=ax[0]; a.errorbar(E,S,e,fmt='.',ms=1.8,lw=.5,c=B); a.set_xlabel('photon energy (MeV)',labelpad=1); a.set_ylabel('cross-section (mb)',labelpad=1); a.set_title('(a) measured, $^{208}$Pb',fontsize=8.5,loc='left')
w=np.zeros(len(E)); w[1:]+=np.diff(E)/2; w[:-1]+=np.diff(E)/2; c=w*.1/(4*np.pi**2/137.035999*E)/(82*126/208)**2; T=np.linspace(0,400,401); C=np.array([(c*S*np.cos(E*t/197.3269804)).sum() for t in T])*1e3; b=(c*e).sum()*1e3
a=ax[1]; a.fill_between(T,C-b,C+b,color='#9cc3e6',lw=0); a.plot(T,C,c=B,lw=.9); a.axhline(0,c='k',lw=.4); a.set_xlim(0,400); a.set_xlabel('time (fm/$c$)',labelpad=1); a.set_ylabel(r'correlation ($10^{-3}$ fm$^2$)',labelpad=0); a.set_title('(b) protons, neutrons',fontsize=8.5,loc='left')
u,h,sd=A['u'],A['h'],A['sd']; s=1 if h[0][np.argmax(abs(h[0]))]>0 else -1; a=ax[2]; a.fill_between(u*1e3,s*h[0]-sd[0],s*h[0]+sd[0],color='#9cc3e6',lw=0); a.plot(u*1e3,s*h[0],c=B,lw=.9); a.set_xlim(-90,40); a.axhline(0,c='k',lw=.4); a.set_xlabel('time (ms)',labelpad=1); a.set_ylabel(r'strain ($10^{-21}$)',labelpad=0); a.set_title('(c) wave',fontsize=8.5,loc='left')
x=np.linspace(-6.4,6.4,161); t=np.linspace(-45,30,226); Z=np.array([[s*np.interp((q-r*1e6/299792458.*1e3)/1e3,u,h[0]) for r in x] for q in t]); a=ax[3]; a.imshow(Z,origin='lower',aspect='auto',extent=[-6.4,6.4,-45,30],cmap='RdBu_r',vmin=-1.2,vmax=1.2); a.set_xlabel(r'along the path (10$^3$ km)',labelpad=1); a.set_ylabel('time (ms)',labelpad=0); a.set_title('(d) film of the wave',fontsize=8.5,loc='left')
for a in ax: a.tick_params(**kw); a.set_box_aspect(1)
f.savefig('N_f_rec.pdf'); f.savefig('rec.png',dpi=200); print(C[0],b,abs(h[0]).max(),sd)

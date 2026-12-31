"""time to determine a two-photon state for different losses of the chip (Table 104.8); run inside programs_95_104/chip_values"""
import os,sys,numpy as np; R=os.path.abspath(os.path.join(os.path.dirname(__file__),'..'))+'/'; sys.path[:0]=[R+'module_E']; sys.dont_write_bytecode=True
import os; os.chdir(R+'module_E')
import variance as VV
def before(al,eta): e=VV.estimator(al,eta,.784*np.eye(4)); return np.linalg.eigvalsh(VV.W(e))[-1]
ns={}; src=open(R+'checks_appendix_L_M/cost.py').read().split('for eta in(1.')[0].replace("'../module_E' if len(sys.argv)<2 else sys.argv[1]","'.'"); exec(src,ns)
import io,contextlib
def after(al,eta):
    with contextlib.redirect_stdout(io.StringIO()): return ns['run'](al,eta)[0]
print('check 7580:',before(1.,.9),' 4.3e3:',after(1.2,.784**2*.9),flush=True)
AL=(1.,1.2,1.4,2.,2.8)
for q,cm in ((.026,11.06),(.083,11.06),(.42,11.06),(.35,6.4),(1.,6.4)):      # flat guides: 110.6 mm; strongly confined guides: 64 mm
    T=10**(-q*cm/10); eta=.81*T*.9; b=min((before(al,eta),al) for al in AL); c=min((after(al,.784**2*eta),al) for al in AL)
    print('loss %.3f dB/cm chip T %.3f eta total %.3f: before loss %.3g (|a|=%.1f) time for .009: %.1f s; after loss %.0f (|a|=%.1f) time for .01: %.1f s; atoms eta .1731*: %.3f'%(q,T,.6147*eta,*b,b[0]/.009**2/1.667e7,*c,c[0]/1e-4/1.667e7,.1731*eta),flush=True)

"""Out-of-sample test of a three-quarter cycle in GDP growth, written with NumPy only (the archived program needs statsmodels)."""
import csv,sys,json,math
import numpy as np
r=list(csv.DictReader(open(sys.argv[1])));L=np.array([float(x['real_gdp_millions_krw']) for x in r]);yr=np.array([int(x['year']) for x in r])[5:]
g=100*np.diff(np.log(L));n=len(g);y=g[4:];t=np.arange(5,n+1);X0=np.column_stack([np.ones(n-4)]+[g[4-k:n-k] for k in range(1,5)]);X1=np.column_stack([X0,np.sin(2*np.pi*t/3),np.cos(2*np.pi*t/3)]);tr=yr<=2015
def fit(X,y,lag=4):
    A=np.linalg.inv(X.T@X);b=A@X.T@y;u=X*(y-X@b)[:,None];S=u.T@u
    for l in range(1,lag+1):G=u[l:].T@u[:-l];S+=(1-l/(lag+1))*(G+G.T)
    return b,A@S@A
def wald(X,y):b,V=fit(X,y);q=b[-2:];return math.exp(-q@np.linalg.solve(V[-2:,-2:],q)/2),float(np.hypot(*q))  # chi-square(2) tail
b0=fit(X0[tr],y[tr])[0];b1=fit(X1[tr],y[tr])[0];e0=y[~tr]-X0[~tr]@b0;e1=y[~tr]-X1[~tr]@b1;d=e0**2-e1**2;m,V=fit(np.ones((len(d),1)),d)
o=dict(n_train=int(tr.sum()),n_test=int((~tr).sum()),train_hac_wald_p=wald(X1[tr],y[tr])[0],full_hac_wald_p=wald(X1,y)[0],test_hac_wald_p=wald(X1[~tr],y[~tr])[0],train_amp_pctpoint=wald(X1[tr],y[tr])[1],test_amp_pctpoint=wald(X1[~tr],y[~tr])[1],test_rmse_AR4=float(np.sqrt((e0**2).mean())),test_rmse_AR4_plus_sin3=float(np.sqrt((e1**2).mean())),test_MAE_AR4=float(abs(e0).mean()),test_MAE_AR4_plus_sin3=float(abs(e1).mean()),mean_squared_loss_advantage_ar4_minus_harmonic=float(m[0]),loss_advantage_hac_p_two_sided=math.erfc(abs(m[0])/math.sqrt(V[0,0])/2**.5))
print(json.dumps(o,indent=1))
if len(sys.argv)>2:
    a=json.load(open(sys.argv[2]));w=max(abs(o[k]-a[k]) for k in o);print('largest difference from the archived results',w);sys.exit(w>1e-9)

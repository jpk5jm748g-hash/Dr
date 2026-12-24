"""The equations of Section 44.4 in their original variables, against the ratio form used by the interval programs."""
import csv,math
GW=(10000,6065,1353,111,3);worst=0
for r in csv.reader(open('model_points.csv')):
    r=list(map(float,r));k=[201/40,267/40];R=3753/80;J=1.;m=1.2;B=[0.,0.];Y0=21.;hist=[]
    for t in range(5):
        a,s,z=r[3*t:3*t+3];hist.insert(0,a);T=.2+a/2;L=(.75,.5);c=(8+a/2-T/4+1.01*B[0],12-a/2-.75*T+1.01*B[1]);M=1.01*sum(B);K=sum(k)
        rent=(sum(l*x for l,x in zip(L,c))+T-M)/(2*K-sum(l*x for l,x in zip(L,k)));I=[x+rent*y for x,y in zip(c,k)]
        H=sum(x/(i+1) for i,x in enumerate(hist))/sum(1/(i+1) for i in range(t+1));Z=sum(w*x for w,x in zip(GW,hist))/sum(GW[:t+1])
        m*=1+.3*z*J/(1+J)*s*a*(1+(H+Z)/8);p=math.sqrt(rent)/m;Qn=2*rent*K;Y=Qn/p;nb=(.03*I[0],.04*I[1]);G=T+sum(nb)-M
        need=9*Qn/4+T+M+sum(nb)+a/2+.2;cap=R*(1.4+a/10);worst=max(worst,abs(Y/Y0-1-r[15+t]));Y0=Y
        k=[.75*k[0]+I[0]/8/p,.75*k[1]+I[1]/10/p];R=.9*R+(I[0]/16+I[1]/20+G/4)/p;J=.8*J+G/2/p;B=list(nb)
    worst=max(worst,abs(cap-need-r[20]))
print('500 random paths, largest difference between the two forms',worst);assert worst<1e-11

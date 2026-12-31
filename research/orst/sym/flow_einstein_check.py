"""Symbolic cross-check of Supplement S107 (flowing-space form of Einstein's equations)."""
import sympy as sp
t,r,th,ph,c,G,M=sp.symbols('t r theta phi c G M',positive=True)
u=sp.Function('u')(r,t)
X=[t,r,th,ph]
g=sp.zeros(4);g[0,0]=-c**2+u**2;g[0,1]=g[1,0]=-u;g[1,1]=1;g[2,2]=r**2;g[3,3]=r**2*sp.sin(th)**2
gi=g.inv()
def Gam(a,b,cc):return sp.Rational(1,2)*sum(gi[a,d]*(sp.diff(g[d,b],X[cc])+sp.diff(g[d,cc],X[b])-sp.diff(g[b,cc],X[d])) for d in range(4))
Ga=[[[sp.simplify(Gam(a,b,cc)) for cc in range(4)] for b in range(4)] for a in range(4)]
def Ric(b,cc):return sp.simplify(sum(sp.diff(Ga[a][b][cc],X[a])-sp.diff(Ga[a][b][a],X[cc])+sum(Ga[a][a][d]*Ga[d][b][cc]-Ga[a][cc][d]*Ga[d][b][a] for d in range(4)) for a in range(4)))
R=sp.Matrix(4,4,lambda i,j:Ric(i,j));Rs=sp.simplify(sum(gi[i,j]*R[i,j] for i in range(4) for j in range(4)))
Gt=sp.simplify(R-Rs*g/2)
n=sp.Matrix([1/c,u/c,0,0])          # unit normal n^mu=(1,u)/c
Gnn=sp.simplify((n.T*Gt*n)[0])
claim=sp.diff(r*u**2,r)/(c**2*r**2)
print('G_nn - d_r(r u^2)/(c^2 r^2) =',sp.simplify(Gnn-claim))
# Schwarzschild flow
us=-sp.sqrt(2*G*M/r)
print('Schwarzschild flow: all G_{mu nu} zero:',all(sp.simplify(e.subs(u,us).doit())==0 for e in Gt))
print('OK')

"""Layout R with flexible floors: 27 free nodes, 48 bars, per floor 16 axial beam segments and 8 beam lines.
Rational data only.  Units m, kN, t."""
from fractions import Fraction as Q
from itertools import combinations
P=[(-4,-4),(0,-4),(4,-4),(4,0),(4,4),(0,4),(-4,4),(-4,0),(0,0)]      # 8 = centre
def node(j,k): return None if j==0 else 9*(j-1)+k                       # level 0 is the fixed base
def geometry():
    bars=[]                                                             # (upper, lower, d, L)
    for j in (1,2,3):
        for k in range(8): bars.append((node(j,k),node(j-1,k),(0,0,3),3))
        for c in (0,2,4,6):
            for m in ((c+1)%8,(c-1)%8):
                bars.append((node(j,m),node(j-1,c),(P[m][0]-P[c][0],P[m][1]-P[c][1],3),5))
    segs=[];lines=[]                                                    # segs (a,b,d,L2); lines (a,centre,b,chord,Lc2)
    for j in (1,2,3):
        L=[(0,1,2),(2,3,4),(4,5,6),(6,7,0),(1,8,5),(3,8,7),(0,8,4),(2,8,6)]
        for a,m,b in L:
            for x,y in ((a,m),(m,b)):
                d=(P[y][0]-P[x][0],P[y][1]-P[x][1],0);segs.append((node(j,y),node(j,x),d,d[0]**2+d[1]**2))
            d=(P[b][0]-P[a][0],P[b][1]-P[a][1],0);lines.append((node(j,a),node(j,m),node(j,b),d,d[0]**2+d[1]**2))
    return bars,segs,lines
def masses(b,other):
    """t per node: bar mass at the upper node, 'other' t per floor by tributary area (corner 1/16, mid 1/8, centre 1/4)"""
    m=[Q(0)]*27;bars,_,_=geometry()
    for u,_,_,L in bars: m[u]+=Q(785,100)*b*b*L
    for j in range(3):
        for k in range(9): m[9*j+k]+=other*(Q(1,4) if k==8 else Q(1,16) if k%2==0 else Q(1,8))
    return m
STATES=[()]+[(i,) for i in range(48)]+list(combinations(range(48),2))
S4U=Q(5656855,10**6)  # > 4 sqrt 2

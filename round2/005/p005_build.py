# builds exact integer-scaled K', C' for relaxed Q500 +5% (uniform loss)  -- imports the user's rebuild net.py
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from net import build,bdist
def matrices(sc=F(21,20)):
    parts=build(); N=2692
    K=[dict() for _ in range(N)]; C=[dict() for _ in range(N)]
    def st(M,i,j,w):
        if j<0: M[i][i]=M[i].get(i,0)+w; return
        for (p,q,s) in ((i,i,1),(j,j,1),(i,j,-1),(j,i,-1)): M[p][q]=M[p].get(q,0)+s*w
    for k,i,j,a in parts:
        relaxed=bdist(i,j)>9
        if k=='C': st(C,i,j,a*(sc if relaxed else 1))
        else: st(K,i,j,a/(sc if relaxed else 1))
    return K,C,N

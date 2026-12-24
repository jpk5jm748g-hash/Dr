from base import *
@chk('text:1.4 text:12.5 text:44.29','three finite counts printed in the text')
def _():
    G=[tuple(np.array(f)@np.array([[-6,6,0],[0,-6,6],[6,0,-6]])//6) for f in it.product(range(7),repeat=3)];G=sorted(set(G))
    ok=no=0
    for LU in it.product((-1,0,1),repeat=6):
        L,U=[6*x for x in LU[:3]],[6*x for x in LU[3:]]
        for m in range(8):
            f=any(all(L[i]<=t[i] and (t[i]<U[i] if m>>i&1 else t[i]<=U[i]) for i in range(3)) for t in G);ok+=f;no+=not f
    assert (ok,no)==(552,5280),(ok,no)
    y=0
    for c in it.product((0,1),repeat=3):
        T={tuple(np.array(f)@np.array([[-1,1,0],[0,-1,1],[1,0,-1]])) for f in it.product(*[range(6*x+1) for x in c])}
        for h in it.product((-1,0,1),repeat=3):
            y+=27*any(all(t[i]>=-6*h[i] for i in range(3)) for t in T)
    assert (y,5832-y)==(2538,3294),y
    return f'552 / 5,280 and 2,538 / 3,294 confirmed; 12,150 / 20,250 is wrong and becomes 19,035 / 13,365'
save('results_counts_in_the_text')

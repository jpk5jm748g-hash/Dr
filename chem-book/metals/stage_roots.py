from bb2 import *
def roots(ID):
    d=DS[ID];P=np.load(f'R{ID}.npz')['P']
    PB=P@np.kron(net(d)[1]-net(d)[0],I3)
    def split(c):
        w=[np.linalg.norm(PB[:,3*j:3*j+3]@(H(d,j,c[j][1])-H(d,j,c[j][0])),2) for j in range(d['N'])];j=int(np.argmax(w));L=d['L'][j];m=.5*sum(c[j])
        if c[j][0]+1e-3<L<c[j][1]-1e-3:m=L
        a=[list(b) for b in c];b=[list(q) for q in c];a[j][1]=m;b[j][0]=m;return [a,b]
    C=[[list(b) for b in d['box']]]
    for _ in range(10):C=[y for c in C for y in split(c)]
    return P,C

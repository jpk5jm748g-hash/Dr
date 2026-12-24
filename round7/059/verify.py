# Sum the 4 shard logs of the k=6 run; require every shard complete with zero negative polynomials.
import glob, re, sys
tot=0; neg=0; done=set()
for f in glob.glob('results/**/out6_*.txt',recursive=True)+glob.glob('out6_*.txt'):
    for line in open(f):
        m=re.match(r'K=6 shard=(\d+)/(\d+) homs=(\d+) negative=(\d+) identically_zero=(\d+) complete=(\d)',line)
        if m:
            s,ns,h,n,z,c=map(int,m.groups()); assert ns==4
            if c==1: done.add(s); tot+=h; neg+=n
print('shards complete:',sorted(done),'homomorphisms checked:',tot,'negative:',neg)
sys.exit(0 if done==set(range(4)) and neg==0 else 1)

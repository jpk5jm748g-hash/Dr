"""032: write the integer input file for enum032 from types032x.json and the archived frontier csv.
Format (all integers): ntypes; per type: D C err memCPU memGPU memNPU nops (machine dur)*nops nedges (a b)*nedges;
then narch; per archived vector: E T cost err.  Types are written sorted by (D, C, err) (order matters only for speed).
Usage: python3 -I export032.py types032x.json r10_archive_frontier.csv out.txt"""
import sys, json, csv
d = json.load(open(sys.argv[1])); T = d['types']
A = [tuple(map(int, r[:4])) for r in list(csv.reader(open(sys.argv[2])))[1:]]
def sig(t): return tuple((n, m) for n, (m, p) in zip(t['names'], t['ops'])), tuple(map(tuple, t['edges']))
def dom(a, b):   # a can replace b in every schedule (same op DAG and machines, durations <=) and is no worse in D,C,err,mem
    return sig(a) == sig(b) and all(pa <= pb for (ma, pa), (mb, pb) in zip(a['ops'], b['ops'])) and a['D'] <= b['D'] \
        and a['C'] <= b['C'] and a['err'] <= b['err'] and all(x <= y for x, y in zip(a['mem'], b['mem']))
keep = [i for i, b in enumerate(T) if not any(j != i and dom(a, b) and (not dom(b, a) or j < i) for j, a in enumerate(T))]
print('retained types (type-dominance reduction):', len(keep))
order = sorted(keep, key=lambda i: (T[i]['D'], T[i]['C'], T[i]['err']))
out = [str(len(order))]
for i in order:
    t = T[i]
    s = [t['D'], t['C'], t['err'], *t['mem'], len(t['ops'])]
    for m, p in t['ops']: s += [m, p]
    s.append(len(t['edges']))
    for a, b in t['edges']: s += [a, b]
    out.append(' '.join(map(str, s)))
out.append(str(len(A)))
for a in A: out.append(' '.join(map(str, a)))
inst = d['instance']
out.append(' '.join(map(str, [inst['copies'], inst['error_budget'], *inst['mem_caps']])))
open(sys.argv[3], 'w').write('\n'.join(out) + '\n')
json.dump(dict(order=[T[i]['cs'] for i in order]), open(sys.argv[3] + '.types.json', 'w'))
json.dump([T[i]['names'] for i in order], open(sys.argv[3] + '.names.json', 'w'))
print('wrote', len(order), 'types,', len(A), 'archived vectors')

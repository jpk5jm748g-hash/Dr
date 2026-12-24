# usage: axioms.py coq SRC  |  axioms.py lean SRC NAME  -> prints a file reporting the axioms of every lemma
import sys,re,os
mode,src=sys.argv[1],sys.argv[2]
names=[l.strip() for l in open(os.path.join(src,'..','files.txt')) if l.strip()]
if mode=='coq':
    vs=[n for n in names if os.path.exists(os.path.join(src,n+'.v'))]
    print('Require '+' '.join('AMS.'+n for n in vs)+'.')
    for n in vs:
        for l in re.findall(r"^\s*(?:Lemma|Theorem)\s+([A-Za-z0-9_']+)",open(os.path.join(src,n+'.v')).read(),re.M):
            print(f'Print Assumptions AMS.{n}.{l}.')
else:
    n=sys.argv[3]; stack=[]
    for line in open(os.path.join(src,n+'.lean')):
        m=re.match(r'\s*namespace\s+(\S+)',line)
        if m: stack.append(m.group(1)); continue
        m=re.match(r'\s*end\s+(\S+)',line)
        if m and stack and stack[-1]==m.group(1): stack.pop(); continue
        m=re.match(r"\s*(?:theorem|lemma)\s+([A-Za-z0-9_'.]+)",line)
        if m: print('#print axioms '+'.'.join(stack+[m.group(1)]))

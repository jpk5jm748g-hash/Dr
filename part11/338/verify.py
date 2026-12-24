"""Check a downloaded artifact of fgnra-r11-part11.yml (unzipped into a directory given as argv[1]).
Pass criteria: every file checksum in SHA256SUMS matches; RTL log contains the pass banner;
generic and mapped Yosys runs completed `check -assert`; both audits report success; STA log has slack lines and no Error."""
import sys,hashlib,re,pathlib
d=pathlib.Path(sys.argv[1]); ok=True
def need(cond,msg):
    global ok
    print(('PASS ' if cond else 'FAIL ')+msg); ok&=bool(cond)
sums=(d/'SHA256SUMS').read_text().split('\n')
for line in filter(None,sums):
    h,name=line.split(None,1); name=name.strip().lstrip('*')
    p=d/pathlib.Path(name).name if not (d/name).exists() else d/name
    need(p.exists() and hashlib.sha256(p.read_bytes()).hexdigest()==h,'checksum '+name)
rtl=(d/'rtl.log').read_text(); need('R11 SERIAL CORE PASS' in rtl,'whole-core RTL regression banner')
for f in ('generic.log','mapped.log'):
    t=(d/f).read_text(); need('End of script' in t and 'ERROR' not in t,'yosys '+f)
for f in ('generic-audit.log','mapped-audit.log'):
    t=(d/f).read_text(); need(bool(t.strip()) and not re.search(r'(?i)fail|error|assert',t),'audit '+f)
s=(d/'sta.log').read_text(); need('slack' in s.lower() and not re.search(r'(?m)^Error:',s),'nominal STA')
print('OVERALL', 'PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)

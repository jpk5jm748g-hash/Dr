import json,sys
r=json.load(open(sys.argv[1])); s=open(sys.argv[2]).read()
ok=True
assert 'epochs 38306' in s, 'epoch count differs'
for tag,v in r.items():
    print(tag,v['inside'],v['positive'],v['negative'],v['eps_gt_0p2'],v['Hstar_range'])
    ok&= v['inside']==51 and v['positive']==48 and v['eps_gt_0p2']==28
print('VERIFY','PASS' if ok else 'DIFFERS (report counts above)')

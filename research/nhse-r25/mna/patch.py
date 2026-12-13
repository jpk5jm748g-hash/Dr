from pathlib import Path
import re,sys
root=Path(sys.argv[1])
candidates=[]
pattern=r'\bCKTacLoad\s*\([^;{}]*\)\s*\{'
for p in root.rglob("*.c"):
    s=p.read_text(errors="replace")
    for m in re.finditer(pattern,s):
        # Exclude calls in conditionals; require a function definition with type int.
        if re.search(r'\bint\s*$',s[max(0,m.start()-80):m.start()]):
            candidates.append((p,s,m))
assert len(candidates)==1,[(str(p),m.group(0)) for p,s,m in candidates]
p,s,m=candidates[0]
Path("evidence/cktacload_before.c").write_text(s)
start=m.end();level=1;end=start
while level and end<len(s):
    level+=int(s[end]=="{")-int(s[end]=="}");end+=1
assert level==0
body=s[start:end-1]
matches=list(re.finditer(r"return\s*\(?\s*(?:OK|0)\s*\)?\s*;",body));assert matches,body[-4000:]
hook=r'''
    /* R25 diagnostic only: export after AC loading and before LU factorization. */
    if (getenv("NHSE_MNA_DUMP")) {
        static unsigned long dump_id = 0;
        char matrix_name[128], rhs_name[128], map_name[128];
        FILE *map;
        CKTnode *node;
        ++dump_id;
        snprintf(matrix_name, sizeof(matrix_name), "mna_%04lu.txt", dump_id);
        snprintf(rhs_name, sizeof(rhs_name), "rhs_%04lu.txt", dump_id);
        snprintf(map_name, sizeof(map_name), "map_%04lu.txt", dump_id);
        SMPprint(ckt->CKTmatrix, matrix_name);
        { FILE *rf = fopen(rhs_name,"w"); int k; if (rf) { for (k=1;k<=SMPmatSize(ckt->CKTmatrix);++k) fprintf(rf,"%d %.17g %.17g\n",k,ckt->CKTrhs[k],ckt->CKTirhs[k]); fclose(rf); } }
        map = fopen(map_name, "w");
        if (map) {
            fprintf(map, "omega %.17g\n", ckt->CKTomega);
            for (node = ckt->CKTnodes; node; node = node->next)
                fprintf(map, "%d %s\n", node->number, node->name ? node->name : "unnamed");
            fclose(map);
        }
    }
'''

m=matches[-1];i=start+m.start();s=s[:i]+hook+"\n    "+s[i:]
Path("evidence/cktacload_after.c").write_text(s)
p.write_text(s)
print("patched",p)

from pathlib import Path
import re,sys
root=Path(sys.argv[1]); out=Path("evidence")
files=list(root.rglob("niaciter.c"))
assert len(files)==1,files
p=files[0];s=p.read_text()
(out/"niaciter_before.c").write_text(s)
# Both RFSPICE and ordinary AC paths may load the matrix.
pattern=r'\b([A-Za-z_]\w*)\s*=\s*CKTacLoad\s*\(\s*ckt\s*\)\s*;'
matches=list(re.finditer(pattern,s));print("AC load call count",len(matches))
assert matches,s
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

for m in reversed(matches):
    h=hook.replace('if (getenv("NHSE_MNA_DUMP"))','if (!'+m.group(1)+' && getenv("NHSE_MNA_DUMP"))')
    s=s[:m.end()]+h+s[m.end():]
(out/"niaciter_after.c").write_text(s);p.write_text(s)
print("patched",p)

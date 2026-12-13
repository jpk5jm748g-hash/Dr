from pathlib import Path
import re,sys
files=list(Path(sys.argv[1]).rglob("cktacld.c"))
assert len(files)==1,files
p=files[0];s=p.read_text()
Path("evidence/cktacld_before.c").write_text(s)
pattern=r"return\s*\(?\s*(?:OK|0)\s*\)?\s*;"
matches=list(re.finditer(pattern,s));assert matches,s[-3000:]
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
        SMPprintRHS(ckt->CKTmatrix, rhs_name, ckt->CKTrhs, ckt->CKTirhs);
        map = fopen(map_name, "w");
        if (map) {
            fprintf(map, "omega %.17g\n", ckt->CKTomega);
            for (node = ckt->CKTnodes; node; node = node->next)
                fprintf(map, "%d %s\n", node->number, node->name ? node->name : "unnamed");
            fclose(map);
        }
    }
'''
m=matches[-1];s=s[:m.start()]+hook+"\n    "+s[m.start():]
Path("evidence/cktacld_after.c").write_text(s)
p.write_text(s)

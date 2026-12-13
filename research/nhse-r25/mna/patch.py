from pathlib import Path
import re,sys
p=Path(sys.argv[1])/"src/maths/ni/niaciter.c"
s=p.read_text()
pattern=r'(\berror\s*=\s*CKTacLoad\s*\(\s*ckt\s*\)\s*;)'
assert len(re.findall(pattern,s))==1
hook=r'''
    /* R25 diagnostic only: export after AC loading and before LU factorization. */
    if (!error && getenv("NHSE_MNA_DUMP")) {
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
s=re.sub(pattern,lambda m:m.group(1)+hook,s,count=1)
p.write_text(s)

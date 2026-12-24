# Instruments the split VOF compression ledger in pinned Basilisk vof.h (copied from the R10 workflow).
from pathlib import Path
import os
p=Path(os.environ['BASILISK'])/'vof.h'
s=p.read_text()
key='void vof_advection (scalar * interfaces, int i)'
assert s.count(key)==1
s=s.replace(key,'double diag_pred=0., diag_actual=0., diag_max_res=0.;\n'+key)
key='    void (* sweep[dimension]) (scalar, scalar, scalar *);'
assert s.count(key)==1
s=s.replace(key,'''    double dv0=0., dpred=0.;
    foreach(reduction(+:dv0) reduction(+:dpred)) {
      double dd=0.;
      foreach_dimension()
        dd += uf.x[1] - uf.x[];
      dv0 += c[]*dv();
      dpred += dt*cc[]*dd*dv()/(cm[]*Delta);
    }
'''+key)
key='    delete (tcl), free (tcl);'
assert s.count(key)==1
s=s.replace(key,'''    double dv1=0.;
    foreach(reduction(+:dv1))
      dv1 += c[]*dv();
    diag_pred += dpred;
    diag_actual += dv1-dv0;
    diag_max_res = max(diag_max_res, fabs(dv1-dv0-dpred));
'''+key)
p.write_text(s)

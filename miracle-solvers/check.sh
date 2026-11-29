#!/usr/bin/env bash
# Install and smoke-test only the selected solver in an ephemeral Debian 12 runner.
set -euo pipefail
export DEBIAN_FRONTEND=noninteractive
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
solver="${1:?solver required}"
apt-get update -qq
install() { apt-get install -y --no-install-recommends "$@"; dpkg-query -W "$@"; }
venv() { install python3-venv; python3 -m venv /tmp/miracle-venv; /tmp/miracle-venv/bin/pip install "$@"; /tmp/miracle-venv/bin/pip freeze; }
case "$solver" in
lean4)
  install curl ca-certificates git
  curl -fsSL https://elan.lean-lang.org/elan-init.sh -o /tmp/elan-init.sh
  sh /tmp/elan-init.sh -y --default-toolchain leanprover/lean4:v4.19.0
  export PATH="$HOME/.elan/bin:$PATH"
  lean --version
  printf 'theorem identity_nat (n : Nat) : n = n := rfl\n' > Test.lean
  lean Test.lean
  ;;
coq)
  install coq
  coqc --version
  printf 'Theorem identity_nat : forall n : nat, n = n. Proof. reflexivity. Qed.\n' > Test.v
  coqc Test.v
  ;;
sagemath)
  install sagemath
  sage --version
  sage -c 'assert factor(8051)==83*97; assert is_prime(83) and is_prime(97)'
  ;;
pari-gp)
  install pari-gp
  printf 'if(factor(8051)==[83,1;97,1],print("PASS"),print("FAIL"));\nquit\n' > test.gp
  gp -fq test.gp | tee result.txt
  grep -qx PASS result.txt
  ;;
z3|cvc5)
  install "$solver"
  printf '(set-logic QF_LIA)\n(declare-const x Int)\n(assert (= (* 2 x) 1))\n(check-sat)\n' > test.smt2
  "$solver" --version
  "$solver" test.smt2 | tee result.txt
  grep -qx unsat result.txt
  ;;
flint-arb)
  venv python-flint
  /tmp/miracle-venv/bin/python -c 'from flint import fmpz,arb; assert fmpz(83)*fmpz(97)==8051; x=arb(2).sqrt(); assert (x*x).contains(2); print(x)'
  ;;
ngspice)
  install ngspice python3
  cat > divider.cir <<'EOF'
DC divider
V1 in 0 DC 10
R1 in out 1k
R2 out 0 1k
.control
op
print v(out)
quit
.endc
.end
EOF
  ngspice -b divider.cir | tee result.txt
  python3 -c 'import re; s=open("result.txt").read(); m=re.search(r"v\(out\)\s*=\s*([-+0-9.eE]+)",s,re.I); assert m and abs(float(m[1])-5)<1e-8'
  ;;
openems)
  install openems python3-openems
  command -v openEMS || command -v openems
  python3 -c 'from openEMS import openEMS; print(openEMS)'
  ;;
meep)
  install python3-meep
  python3 -c 'import meep as mp; sim=mp.Simulation(cell_size=mp.Vector3(2,2),resolution=10); sim.run(until=0.2); print(sim.meep_time())'
  ;;
openfoam)
  install openfoam
  dpkg-query -L openfoam | grep -E '/(blockMesh|icoFoam)$'
  ;;
fenicsx)
  install python3-dolfinx
  python3 -c 'from mpi4py import MPI; import dolfinx; from dolfinx import mesh; m=mesh.create_unit_square(MPI.COMM_WORLD,2,2); assert m.topology.dim==2; print(dolfinx.__version__)'
  ;;
petsc)
  install python3-petsc4py
  python3 - <<'EOF'
from petsc4py import PETSc
A=PETSc.Mat().createAIJ([2,2]); A.setUp(); A[0,0]=2; A[1,1]=4; A.assemble()
b=A.createVecRight(); b.set(1); x=A.createVecRight(); k=PETSc.KSP().create()
k.setOperators(A); k.setType('cg'); k.setTolerances(rtol=1e-12); k.solve(b,x)
assert k.getConvergedReason()>0
assert abs(x[0]-.5)<1e-10 and abs(x[1]-.25)<1e-10
EOF
  ;;
qutip)
  venv qutip
  /tmp/miracle-venv/bin/python -c 'import qutip as q; s=q.basis(2,0); assert abs(q.expect(q.sigmaz(),s)-1)<1e-12; print(q.__version__)'
  ;;
quantum-espresso)
  install quantum-espresso
  command -v pw.x
  ;;
highs)
  venv scipy highspy
  /tmp/miracle-venv/bin/python -c 'from scipy.optimize import linprog; import highspy; r=linprog([-1],bounds=[(0,2)],method="highs"); assert r.success and abs(r.x[0]-2)<1e-10; print(highspy.Highs().version())'
  ;;
ipopt)
  install coinor-libipopt-dev pkg-config
  pkg-config --modversion ipopt
  ;;
*)
  echo "Unknown solver: $solver" >&2; exit 2
  ;;
esac
printf 'SMOKE_CHECK_COMPLETED: %s\n' "$solver"

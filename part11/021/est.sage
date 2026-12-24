# Concrete lattice-attack estimates for the R7-R9 TFHE instances (heuristic cost models of the
# Lattice Estimator; NOT security proofs). One (instance, attack) pair per invocation.
import sys, json, time
sys.path.insert(0, "lattice-estimator")
from estimator import *
inst, attack = sys.argv[1], sys.argv[2]
sd = RR(8)/sqrt(2*pi)                 # Gaussian width 8  ->  standard deviation 8/sqrt(2 pi)
Xs = ND.Uniform(0, 1)                 # binary secret (as in the manuscript)
Xe = ND.DiscreteGaussian(sd)
P = {
 "lwe_init":   LWE.Parameters(n=4096,  q=2**45, Xs=Xs, Xe=Xe, m=6838,  tag="R7 initial LWE"),
 "lwe_switch": LWE.Parameters(n=4096,  q=2**45, Xs=Xs, Xe=Xe, m=32768, tag="R7 per-level switching"),
 "rlwe_flat":  LWE.Parameters(n=32768, q=2**45, Xs=Xs, Xe=Xe, m=16384*1, tag="R7 ring target, flattened (ring structure ignored)"),
 "lwe_r9_q16": LWE.Parameters(n=4096,  q=2**16, Xs=Xs, Xe=Xe, m=32768, tag="R9 q=65536 scalar keys"),
}[inst]
t = time.time()
if attack == "rough":
    r = LWE.estimate.rough(P)
else:
    f = {"usvp": LWE.primal_usvp, "bdd": LWE.primal_bdd, "hybrid": LWE.primal_hybrid,
         "dual": LWE.dual, "dual_hybrid": LWE.dual_hybrid, "bkw": LWE.coded_bkw, "arora": LWE.arora_gb}[attack]
    r = {attack: f(P, red_cost_model=RC.MATZOV) if attack not in ("bkw","arora") else f(P)}
out = {k: {kk: str(vv) for kk, vv in dict(v).items()} for k, v in r.items()}
for k, v in r.items():
    out[k]["log2_rop"] = str(float(log(v["rop"], 2)))
json.dump({"instance": inst, "tag": P.tag, "attack": attack, "seconds": time.time()-t, "result": out},
          open(f"out_{inst}_{attack}.json", "w"), indent=1)
print(json.dumps(out))

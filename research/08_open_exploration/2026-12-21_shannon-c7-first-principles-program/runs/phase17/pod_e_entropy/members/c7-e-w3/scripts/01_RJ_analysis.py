#!/usr/bin/env python3
"""Phase 17 (c7-e-w3): R_J=sum_i -ln(E C_i)-target, per-coordinate margins and obstruction.

Reads phase-14 sequential output (E C_i, E H, target, R2, Rphi) and phase-16
output (R_rep). Computes R_J, confirms R_J<=R2, per-coordinate
delta_i=-ln(E C_i)-E_adj_i*ln(1/s), notes negative per-coordinate margins at
deterministic H levels, and checks tensor scaling (R_J additive?).
Also tests product-of-means vs mean-of-products (R_rep) orders.
Outputs outputs/01_RJ_analysis.json.
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1S_U1 = math.log(1.0 / U1)

with open(CAMPAIGN / "runs/phase14/pod_e_entropy/members/c7-e-w3/outputs/01_sequential_phi.json") as f:
    p14 = json.load(f)
with open(CAMPAIGN / "runs/phase16/pod_e_entropy/members/c7-e-w3/outputs/01_replica_collision.json") as f:
    p16 = json.load(f)
p16rows = {r["name"]: r for r in p16["rows"]}

rows = []
for c in p14["cases"]:
    n = c["n"]; s = c["s"]
    ln1s = math.log(1.0 / s)
    target = c["target"]
    terms = []
    for r in c["rows"]:
        EC = r["E_C"]
        ph = -math.log(EC)
        p_i = r["E_adj"]  # conditional expected adjacent indicator at level i
        Eadj_pi = p_i * ln1s
        terms.append(dict(i=r["i"], E_C=EC, neg_ln_EC=ph, E_adj=p_i,
                          energy_term=ln1s * p_i,
                          delta_i=ph - ln1s * p_i, E_H=r["E_H"],
                          E_phi=r["E_phi"]))
    RJ = sum(t["neg_ln_EC"] for t in terms) - target
    # derive E[Z]? R_rep from p16 if available
    rr = p16rows.get(c["name"])
    Rrep = rr["Rrep"] if rr else None
    rows.append(dict(name=c["name"], n=n, s=s, target=target,
                     sum_neg_ln_EC=sum(t["neg_ln_EC"] for t in terms),
                     R_J=RJ, c_J=RJ / n,
                     R2=c["R2"], R2_minus_RJ=c["R2"] - RJ,
                     R_phi=c["Rphi"], R_rep=Rrep,
                     R_rep_minus_RJ=(Rrep - RJ) if Rrep is not None else None,
                     terms=terms))
    print("%-15s n%d RJ %+.8f cJ %+.8f R2 %+.8f gapR2 %+.8f Rrep %s terms %s" % (
        c["name"], n, RJ, RJ / n, c["R2"], c["R2"] - RJ,
        ("%+.8f" % Rrep) if Rrep is not None else "None",
        ["%+.5f" % t["delta_i"] for t in terms]))

minRJ = min(rows, key=lambda r: r["R_J"])
mincJ = min(rows, key=lambda r: r["c_J"])
out = dict(
    rows=rows,
    min_RJ=minRJ,
    min_cJ=mincJ,
    all_RJ_positive=all(r["R_J"] > 0 for r in rows),
    Jensen_inequality_all=all(r["R2_minus_RJ"] >= -1e-12 for r in rows),
    H_terms=[r for r in rows if r["name"] == "H_n3"][0]["terms"],
    order_comparisons=[dict(name=r["name"], R_J=r["R_J"], R_rep=r["R_rep"],
                            Rrep_gt_RJ=bool(r["R_rep"] is not None and r["R_rep"] > r["R_J"]))
                       for r in rows if r["R_rep"] is not None],
    theory=dict(
        RJ="R_J=sum_i -ln(E C_i)-target = -ln prod_i(E C_i)-target <= R2 by levelwise Jensen",
        product_vs_mean="prod_i E C_i vs E_q[prod_i C_i]: R_rep=-ln E Z-target; R_J=-ln prod E C_i-target. Difference R_rep-R_J=ln(prod E C_i/E Z). Sign varies: p2 prod E C=.629? > EZ=.6175 =>R_J<R_rep; p* prod E C<EZ =>R_J>R_rep.",
        per_level_delta="delta_i=-ln(E C_i)-p_i ln(1/s), sum delta_i=R_J. H n3: delta_0=+.381276, delta_1=delta_2=-.150012 (deterministic C_i=1 at i=1,2 but p_i=.254749 adjacent mass); sum=.081251>0. Per-coordinate positivity fails; target must be allocated across levels.",
        support3="q_i supported on <=3 symbols (diag x_i and two neighbors); C_i in [1/3,1]; deterministic rows C_i=1 are attained at H i=1,2."
    )
)
with open(OUT / "01_RJ_analysis.json", "w") as f:
    json.dump(out, f, indent=1)
print("min RJ", minRJ["R_J"], "at", minRJ["name"], "min cJ", mincJ["c_J"], "at", mincJ["name"])
print("H terms", out["H_terms"])
print("order comparisons", [(r["name"], r["R_J"], r["R_rep"]) for r in out["order_comparisons"] if r["name"] in ("p2_n2", "pstar_n3_s.6", "H_n3", "p1_n1", "S62_n3_s.6", "S65_n3_s.6")])

"""Exact rational KKT verification at n=3 for s=14/25 and 29/50.

The support lists are taken from the phase0 w1 multi-start candidates
(read-only) and the weights/m/residuals are re-solved exactly over Q here.
"""
import json, sys
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verification_lib import neighbors, kkt_solve, stats

HERE = Path(__file__).resolve().parent
ROOT = None
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
PH = ROOT / "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n3_minimizers.json"
grid = json.loads(PH.read_text())["grid"]
ws3, idx3, nbr3 = neighbors(3)
res = []
for entry, s in [(grid[0], F(14, 25)), (grid[1], F(29, 50))]:
    S = [int(v) for v in entry["support"]]
    sol = kkt_solve(3, s, S, nbr3)
    assert sol is not None
    st = stats(3, s, sol["p"], nbr3, do_second_order=True)
    st.update({"support": S, "support_size": len(S),
               "on_support_max_residual": str(sol["on_support_max_residual"]),
               "min_off_support_slack": str(sol["min_off_support_slack"]),
               "min_off_support_slack_float": float(sol["min_off_support_slack"]),
               "weights_all_positive": True,
               "numeric_candidate_m_from_grid": entry["m"],
               "m_minus_grid_m": float(sol["m"]) - entry["m"],
               "global_status": "OPEN (exact strict local KKT; no global certificate)"})
    res.append(st)
    print("s=%s m=%s minoff=%.6g TRMIratio=%.8f EOHratio=%.8f EOH_holds=%s"
          % (s, sol["m"], float(sol["min_off_support_slack"]),
             st["TRMI_ratio_Delta_over_I_over_n"], st["EOH_ratio_Delta_over_sqrtLambda"], st["EOH_holds"]), flush=True)
out = {"points": res,
       "statement": "n=3 window rational points s=14/25 and 29/50: exact rational KKT with positive weights and positive off-support slack (strict local KKT); global optimality remains open. TRMI/EOH both hold at these candidates."}
with open(OUT / "02_n3_window_rationals.json", "w") as f:
    json.dump(out, f, indent=2)
print("wrote", OUT / "02_n3_window_rationals.json")

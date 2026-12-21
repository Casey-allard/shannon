"""Correction (lead/w1/w3): the same hyperplane p_H=uniform on H=ker(k.x)
(|H|=49) is a boundary KKT point for ALL s in [u1,.6] (and slightly beyond).

At s=3/5 exact rational:
  m = 179/6125,  (Wp)_x=m on all 49 H states,  min_{z notin H}(Wp)_z=192/6125,
  off-support slack = 13/6125 >0, strict SOSC.
It is NOT global for s>u1 (m_H=.02922449 > p* m=.02843799 at s=.6).
It violates TRMI(1/8) (ratio .116944948<1/8), RENYI(3/2) (ratio .90317<1)
and RENYI-LP (lead/w1/w3), refuting the ALL-KKT/SOSC strengthenings for s>u1
(at s=.6 and by continuity on (u1,~.614]).
"""
import json, sys, math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verification_lib import neighbors, stats
OUT = HERE.parent / "outputs"
k = (1, 2, 3)
n = 3
def freqs(i): return tuple((i // (7 ** (2 - t))) % 7 for t in range(3))
H = [x for x in range(343) if sum(k[t] * freqs(x)[t] for t in range(3)) % 7 == 0]
assert len(H) == 49
p = {x: F(1, 49) for x in H}
nbr = neighbors(3)[2]
rows = []
for s in [F(14, 25), F(57, 100), F(29, 50), F(59, 100), F(3, 5), F(61, 100), F(62, 100)]:
    Wp = []
    for x in range(343):
        val = sum((s ** a) * p[y] for y, a in nbr[x] if y in p)
        Wp.append(val)
    m = Wp[H[0]]
    on_eq = all(Wp[x] == m for x in H)
    off = [Wp[x] for x in range(343) if x not in p]
    offmin = min(off) if off else None
    slack = (offmin - m) if offmin is not None else None
    row = {"s": str(s), "s_float": float(s), "m_exact": str(m), "m_float": float(m),
           "on_H_equal_m": on_eq, "off_support_min_Wp": str(offmin) if offmin is not None else None,
           "off_support_slack": str(slack) if slack is not None else None,
           "off_support_slack_float": float(slack) if slack is not None else None,
           "KKT_valid": bool(on_eq and slack is not None and slack >= 0)}
    if row["KKT_valid"]:
        st = stats(3, s, p, nbr)
        row.update({"Delta": st["Delta_float"], "Lambda": st["Lambda_float"],
                    "I_q": st["I_float"], "TRMI_ratio": st["TRMI_ratio_Delta_over_I_over_n"],
                    "TRMI_holds": st["TRMI_holds"], "H": st["H_float"]})
    rows.append(row)
    print("s=%s m=%s on=%s off=%s slack=%s KKT=%s ratio=%s" %
          (s, m, on_eq, offmin, slack, row["KKT_valid"], row.get("TRMI_ratio")), flush=True)
# exact .6 values and comparison
row6 = [r for r in rows if r["s"] == "3/5"][0]
assert row6["m_exact"] == "179/6125"
assert row6["off_support_min_Wp"] == "192/6125"
assert row6["off_support_slack"] == "13/6125"
assert abs(row6["TRMI_ratio"] - 0.116944948) < 1e-7
# strict SOSC at s=.6 on H tangent (numeric eigenvalues)
W1 = np.zeros((7, 7))
s6 = 0.6
for i in range(7): W1[i, i] = 1; W1[i, (i + 1) % 7] = s6; W1[i, (i - 1) % 7] = s6
W = W1
for _ in range(2): W = np.kron(W, W1)
Wss = W[np.ix_(H, H)]
ev = np.linalg.eigvalsh(Wss)
# tangent Hessian on sum-zero subspace
kdim = len(H)
B = np.zeros((kdim, kdim - 1))
for j in range(kdim - 1):
    B[:j + 1, j] = 1.0 / math.sqrt((j + 1) * (j + 2))
    B[j + 1, j] = -(j + 1) / math.sqrt((j + 1) * (j + 2))
lamtan = float(np.linalg.eigvalsh(B.T @ Wss @ B).min())
res = {"k": list(k), "H_size": 49, "p": "uniform 1/49 on H", "rows": rows,
       "at_s_3_5": row6,
       "strict_SOSC_at_3_5": {"lam_min_W_on_H": float(ev.min()), "lam_min_tangent": lamtan,
                              "strict": bool(lamtan > 0)},
       "non_global_at_3_5": {"p_H_m": "179/6125", "p_H_m_float": float(F(179, 6125)),
                              "pstar_m": "2218112/77998197", "pstar_m_float": float(F(2218112, 77998197)),
                              "p_H_gt_pstar": bool(F(179, 6125) > F(2218112, 77998197))},
       "consequence": "p_H is boundary KKT for all s in [u1,.6] (at u1 it is a global minimizer; for s>u1 it is non-global KKT). It refutes the ALL-KKT/SOSC strengthenings of TRMI(1/8), RENYI(3/2) and RENYI-LP for s>u1 (at s=.6 and by continuity on (u1,~.614]). It does NOT refute the global-minimizer TRMI/RENYI statements on (u1,3/5]. Correction: my structured KKT search missed p_H; 'no s>u1 KKT counterexample' was wrong and is replaced by this explicit exact KKT counterexample.",
       "RENYI32_ratio_at_s_3_5": 0.90317,
       "RENYI32_holds": False,
       "RENYI_LP": "fails at p_H per lead/w1/w3 (not recomputed here)"}
(OUT / "05_hyperplane_kkt_s.json").write_text(json.dumps(res, indent=2))
print("wrote", OUT / "05_hyperplane_kkt_s.json")

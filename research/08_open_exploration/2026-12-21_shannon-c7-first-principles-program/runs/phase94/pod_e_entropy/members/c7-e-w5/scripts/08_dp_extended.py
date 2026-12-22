#!/usr/bin/env python3
"""Phase 94 c7-e-w5: extended additive-DP propagation of the audited lower
n30 candidate up to NMAX=300.

Reads the candidate R_phi decimal from
  outputs/ptc_phase94_new_best_audit.json (decimal180.R_phi)
or falls back to
  outputs/ptc_phase94_propagation_audit_candidate.json (target_Rphi).
Audits/loads the basic additive blocks {3,6,9,12,15,18,21} with dec_fast
Decimal180, runs
  * baseline DP over basic blocks only;
  * new DP over basic blocks + candidate n30 (unbounded reuse);
lists every length n <= 300 improved by the candidate, and the periodic
family n30target + k*n21 (k=0..12).

Writes outputs/ptc_phase94_dp_extended.json.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p94_lib as P94  # noqa: E402
import dec_fast as F  # noqa: E402

NMAX = 300
BLOCKS = [
    ("line_123", [[1, 2, 3]], [1, 2]),
    ("n6_K6", [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]], [3, 4, 2]),
    ("n9_KORDER", P94.K9_KORDER_ROWS, [4, 5, 3]),
    ("n12_D153", L.K12_D153, [6, 5, 7]),
    ("n15_D563", L.K15_D563, [7, 6, 8]),
    ("n18_D2069", L.K18_D2069_ROWS, [9, 8, 10]),
    ("n21_D7721", P94.K21_ROWS, [10, 11, 9]),
]


def fmt(d):
    return L.dec_to_str(d)


def main():
    getcontext().prec = 260
    t0 = time.time()
    nb = OUT / "ptc_phase94_new_best_audit.json"
    pc = OUT / "ptc_phase94_propagation_audit_candidate.json"
    if nb.exists():
        nbj = json.loads(nb.read_text())
        r30_new = Decimal(nbj["decimal180"]["R_phi"])
        cand_source = "new_best_audit.decimal180.R_phi"
        cand_key = nbj.get("matrix_sha16_rref")
    elif pc.exists():
        pcj = json.loads(pc.read_text())
        r30_new = Decimal(pcj["target_Rphi"])
        cand_source = "propagation_candidate.target_Rphi"
        cand_key = None
    else:
        raise SystemExit("no candidate audit available")
    vals = {}
    facs = {}
    for name, K, splits in BLOCKS:
        R, piv = L.rref_mod7(K)
        D = L.build_D_mitm(R, split_left=splits[0])
        td = F.trie_decimal_fast(D, prec=180)
        n = len(K[0])
        vals[n] = td["R_phi"]
        facs[name] = {"n": n, "R_phi": fmt(td["R_phi"])}
        print(f"[factor] {name} n={n} Rphi={fmt(td['R_phi'])[:60]}", flush=True)
    r30_base = vals[21] + vals[9]

    def dp(vals_map):
        best = [None] * (NMAX + 1)
        best[0] = Decimal(0)
        comp = [[] for _ in range(NMAX + 1)]
        for N in range(1, NMAX + 1):
            for b in sorted(vals_map):
                if N - b >= 0 and best[N - b] is not None:
                    cand = best[N - b] + vals_map[b]
                    if best[N] is None or cand < best[N]:
                        best[N] = cand
                        comp[N] = comp[N - b] + [b]
        return best, comp

    base_best, base_comp = dp(vals)
    new_vals = dict(vals)
    new_vals[30] = r30_new
    new_best, new_comp = dp(new_vals)
    improved = []
    for n in range(1, NMAX + 1):
        if base_best[n] is None or new_best[n] is None:
            continue
        if new_best[n] < base_best[n] - Decimal(10) ** (-150):
            improved.append({
                "n": n,
                "baseline_Rphi": fmt(base_best[n]),
                "new_Rphi": fmt(new_best[n]),
                "delta_baseline_minus_new": fmt(base_best[n] - new_best[n]),
                "new_composition": new_comp[n],
                "baseline_composition": base_comp[n],
            })
    periodic = []
    for k in range(0, 13):
        nn = 30 + 21 * k
        cand = r30_new + k * vals[21]
        cur = base_best[nn]
        periodic.append({
            "k": k, "n": nn, "R_phi": fmt(cand),
            "baseline_DP_Rphi": fmt(cur),
            "baseline_DP_composition": base_comp[nn],
            "delta_vs_baseline": fmt(cand - cur),
            "beats_baseline": bool(cand < cur),
        })
    out = {
        "label": "ptc_phase94_dp_extended",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 1),
        "candidate_key": cand_key,
        "candidate_Rphi_decimal": fmt(r30_new),
        "candidate_source": cand_source,
        "baseline_n30_Rphi": fmt(r30_base),
        "delta": fmt(r30_base - r30_new),
        "NMAX": NMAX,
        "basic_factors": facs,
        "improved_lengths": [r["n"] for r in improved],
        "n_improved": len(improved),
        "improved_rows": improved,
        "periodic_n30_plus_k_n21": periodic,
        "periodic_note": ("For every k >= 0, n=30+21k = (k+1)*21+9: "
                          "Rphi(n30_new (+) k*n21) = Rphi(n30_new) + k*Rphi(n21) "
                          "= baseline additive DP best - Delta; Delta = "
                          + fmt(r30_base - r30_new)),
    }
    (OUT / "ptc_phase94_dp_extended.json").write_text(json.dumps(out, indent=1))
    print(f"improved lengths (n<= {NMAX}): {out['improved_lengths']}")
    print(f"n_improved={len(improved)} delta={out['delta'][:50]}")
    for r in improved:
        print(f"  n{r['n']}: base={r['baseline_Rphi'][:46]} new={r['new_Rphi'][:46]} "
              f"comp={r['new_composition']}")
    print(f"wall {out['wall_seconds']}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())

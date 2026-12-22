#!/usr/bin/env python3
"""c7-e-w5 Phase 74: independent order-neighborhood audit of the ordered baseline.

Builds D once for the brief-pinned n21 ordered D7317 baseline, then evaluates
R_phi for every distinct coordinate order obtained by one move:
  * adjacent swap
  * arbitrary transposition
  * contiguous reversal (length >= 2)
  * single-element insertion (move one coordinate to another position)
Uses own float64 trie (audit_lib.trie_float).  Any order beating the baseline
by > 1e-10 is fully re-audited from scratch (canonical RREF, hitting, exact D
by MITM/nullspace/DP, Decimal70, recursive evaluator).  No search code from
w1/w2/w3 is used.
Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402
import crosscheck as xcheck  # noqa: E402

N = 21
BASE = list(range(N))


def gen_moves():
    moves = {}
    for i in range(N - 1):
        o = BASE[:]
        o[i], o[i + 1] = o[i + 1], o[i]
        moves.setdefault(tuple(o), ("adjacent_swap", i, i + 1))
    for i in range(N):
        for j in range(i + 1, N):
            o = BASE[:]
            o[i], o[j] = o[j], o[i]
            moves.setdefault(tuple(o), ("transposition", i, j))
    for i in range(N):
        for j in range(i + 1, N):
            o = BASE[:i] + BASE[i:j + 1][::-1] + BASE[j + 1:]
            moves.setdefault(tuple(o), ("reversal", i, j))
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            o = BASE[:]
            v = o.pop(i)
            o.insert(j, v)
            moves.setdefault(tuple(o), ("insertion", i, j))
    return moves


def main():
    t0 = time.time()
    print("== Phase 74 c7-e-w5 order-neighborhood audit ==", flush=True)
    D = al.build_D_mitm(al.K21_ORDERED, split_left=10)
    base_st = al.trie_float(D)
    base_rphi = base_st["R_phi"]
    print("baseline D=%d float R_phi=%r" % (len(D), base_rphi), flush=True)
    moves = gen_moves()
    print("unique neighbor orders:", len(moves), flush=True)

    top = []
    n_eval = 0
    t1 = time.time()
    for idx, (order, mv) in enumerate(moves.items()):
        st = al.trie_float(D, order=list(order))
        rp = st["R_phi"]
        n_eval += 1
        top.append((rp, order, mv))
        if (idx + 1) % 100 == 0:
            print("  evaluated %d/%d elapsed %.1fs" % (idx + 1, len(moves), time.time() - t1), flush=True)
    top.sort(key=lambda x: x[0])
    best_rp, best_order, best_move = top[0]
    delta = base_rphi - best_rp
    n_improve_1e10 = int(sum(1 for rp, _, _ in top if base_rphi - rp > 1e-10))
    n_improve_1e12 = int(sum(1 for rp, _, _ in top if base_rphi - rp > 1e-12))
    top20 = [{"order": list(o), "move": list(mv), "R_phi": rp,
              "improvement_vs_baseline": base_rphi - rp} for rp, o, mv in top[:20]]
    print("evaluated %d in %.2fs; best=%r delta=%.3e move=%s" % (
        n_eval, time.time() - t1, best_rp, delta, best_move), flush=True)
    print("  count better >1e-10: %d ; >1e-12: %d" % (n_improve_1e10, n_improve_1e12), flush=True)

    rec = {
        "auditor": "c7-e-w5 (p74-w5)", "phase": 74,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline_order": BASE,
        "baseline_D": int(len(D)),
        "baseline_float_R_phi": base_rphi,
        "baseline_float_R2": base_st["R2"],
        "n_unique_neighbor_orders": len(moves),
        "n_evaluated": n_eval,
        "eval_wall_seconds": round(time.time() - t1, 3),
        "n_better_than_baseline_gt_1e-10": n_improve_1e10,
        "n_better_than_baseline_gt_1e-12": n_improve_1e12,
        "best_neighbor": {"order": list(best_order), "move": list(best_move),
                          "R_phi_float": best_rp, "improvement_vs_baseline": delta},
        "top20": top20,
        "baseline_is_strict_wide_local_optimum": bool(delta <= 1e-10),
    }

    if delta > 1e-10:
        print("  IMPROVING neighbor order found; running full audit...", flush=True)
        Kraw = [[row[j] for j in best_order] for row in al.K21_ORDERED]
        Rnew, piv = al.rref_mod7(Kraw)
        Dnew = D[:, list(best_order)]
        hit = al.hitting_brute(Rnew)
        Dm = al.build_D_mitm(Rnew, split_left=10)
        splits = {str(sp): al.build_D_mitm(Rnew, split_left=sp) for sp in (9, 10, 11, 12)}
        Dn = al.build_D_nullspace_enum(Rnew)
        dp = al.weight_hist_dp_dense(Rnew)
        stf = al.trie_float(Dm, want_levels=True)
        lv = stf.pop("levels")
        td = al.trie_decimal(Dm, prec=70)
        xl = xcheck.recursive_eval_levels(Dm)
        xd = {
            "R_phi": abs(xl["R_phi"] - stf["R_phi"]),
            "R2": abs(xl["R2"] - stf["R2"]),
            "R_J": abs(xl["R_J"] - stf["R_J"]),
            "R_full": abs(xl["R_full"] - stf["R_full"]),
            "sum_EH_vs_H": abs(xl["sum_EH"] - xl["H"]),
            "max_level_EC_diff_vs_trie": float(np.max(np.abs(np.array(xl["EC"]) - np.array(lv["EC"])))),
            "max_level_EH_diff_vs_trie": float(np.max(np.abs(np.array(xl["EH"]) - np.array(lv["EH"])))),
        }
        rec["best_order_full_audit"] = {
            "K_rref": Rnew, "K_is_RREF": Rnew == Kraw, "rank": len(Rnew), "pivots": piv,
            "hitting": hit,
            "D": int(len(Dm)),
            "D_equals_baseline_column_perm": bool(al.D_sets_equal_lex(Dm, Dnew)),
            "D_splits": {sp: int(len(d)) for sp, d in splits.items()},
            "D_splits_all_equal_lex": all(al.D_sets_equal_lex(Dm, d) for d in splits.values()),
            "D_nullspace_enum_equals_mitm_lex": al.D_sets_equal_lex(Dm, Dn),
            "D_dp_histogram_matches": bool(dp == al.weight_hist(Dm)),
            "D_validity": al.D_valid(Rnew, Dm),
            "D_weight_histogram": {str(k): v for k, v in sorted(al.weight_hist(Dm).items())},
            "stats_float": stf,
            "stats_decimal70": {k: al.dec_to_str(td[k]) for k in
                                ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")},
            "crosscheck_recursive": {"abs_diffs": xd,
                                     "all_agree_1e-11": bool(all(v <= 1e-11 for v in xd.values()))},
            "improvement_vs_baseline_decimal70": al.dec_to_str(
                Decimal(al.PHASE74_BASELINE_INFO["n21_ordered_D7317"]["R_phi_decimal70"]) - td["R_phi"]),
        }
        full = rec["best_order_full_audit"]
        full["verdict_structural"] = "PASS" if (
            full["D_validity"]["all_valid"] and full["D_splits_all_equal_lex"] and
            full["D_nullspace_enum_equals_mitm_lex"] and full["D_equals_baseline_column_perm"] and
            full["D_dp_histogram_matches"] and
            hit["bad_nonzero"] == 0 and full["crosscheck_recursive"]["all_agree_1e-11"]) else "FAIL"
        print("  full audit verdict:", full["verdict_structural"], "D", full["D"],
              "hit bad", hit["bad_nonzero"], flush=True)
        print("  dec70 R_phi:", full["stats_decimal70"]["R_phi"], flush=True)

    rec["wall_seconds"] = round(time.time() - t0, 3)
    outp = OUT / "ptc_phase74_order_neighborhood_audit.json"
    outp.write_text(json.dumps(rec, indent=1))
    print("wrote", outp, "wall", rec["wall_seconds"], "s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

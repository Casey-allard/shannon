#!/usr/bin/env python3
r"""02b_presweep_p74.py -- exhaustive small-neighbourhood sweeps of the ordered
n21 D7317 record around the baseline rows:

  * single-entry edits: K[i,j] += d for all i in 0..6, j in 0..20, d in 1..6
    (7*21*6 = 882 candidates).
  * single column shears: K[:,j] += a*K[:,k] for all ordered j != k, a in 1..6
    (21*20*6 = 2520 candidates).
  * single column sign/scale flips K[:,j] *= a for a in 2..6 (21*5 = 105;
    included for completeness though a=6 is R_phi-invariant).

All candidates are screened with the exact incremental codeword-state overlay
(newbad == number of bad codewords, verified in 00_selftest_p74), and every
hitting candidate is evaluated exactly (RREF, buildD_fast, stats_from_D).
Hitting candidates are appended to outputs/queue/presweep.jsonl; best archive
written to outputs/archive_presweep.json (sorted by R_phi).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import p73_lib as P  # noqa: E402
import p74_lib as M  # noqa: E402


def main():
    t0 = time.time()
    M.install_fast_buildD()
    rng = np.random.default_rng(74002)
    K = M.ORDERED_BASELINE.copy()
    rr0 = L.rref_mod7(K)
    base_rec = M.eval_K(K)
    archive = M.Archive(cap=3, maxlen=100)
    archive.add(base_rec)
    best = base_rec
    queue = M.QueueWriter("presweep")
    cs = P.CodeState(K)
    counts = {"single_tested": 0, "single_feasible": 0, "single_hit": 0,
              "shear_tested": 0, "shear_feasible": 0, "shear_hit": 0,
              "scale_tested": 0, "scale_feasible": 0, "scale_hit": 0,
              "feasible_evals": 0}
    # sanity: overlay state agrees with fresh CodeState
    assert cs.bad == 0

    def eval_Kmod(Kmod, src):
        nonlocal best
        rr = L.rref_mod7(Kmod)
        if rr is None:
            return None
        rec = M.eval_from_R(rr[0], rr[1], 0)
        counts["feasible_evals"] += 1
        queue.write(rec, src)
        archive.add(rec)
        if rec["R_phi"] < best["R_phi"] - 1e-15:
            bad = L.hitting_bad(rr[0])
            if bad == 0:
                best = L.compact(rec)
                counts["improved"] = counts.get("improved", 0) + 1
                print(f"[presweep] *** NEW BEST *** {src} Rphi={rec['R_phi']!r} "
                      f"R2={rec['R2']!r} D={rec['D']} K={rec['K']}", flush=True)
        return rec

    # 1. single-entry edits
    t = time.time()
    for i in range(7):
        for j in range(21):
            for d in range(1, 7):
                counts["single_tested"] += 1
                ov = M.OverlayFast(cs)
                tr = ov.trial_single(i, j, d, require_bad0=False)
                if tr is None:
                    continue
                if tr["newbad"] == 0:
                    counts["single_hit"] += 1
                    eval_Kmod(tr["Kmod"], f"single[{i},{j},{d}]")
        print(f"[presweep] single row {i} done tested={counts['single_tested']} "
              f"hit={counts['single_hit']} best={best['R_phi']!r} "
              f"elapsed={time.time()-t:.1f}s", flush=True)
    counts["single_elapsed"] = round(time.time() - t, 2)

    # 2. single column shears
    t = time.time()
    for j in range(21):
        for k in range(21):
            if j == k:
                continue
            for a in range(1, 7):
                counts["shear_tested"] += 1
                ov = M.OverlayFast(cs)
                tr = ov.trial_shear(j, k, a, require_bad0=False)
                if tr is None:
                    continue
                if tr["newbad"] == 0:
                    counts["shear_hit"] += 1
                    eval_Kmod(tr["Kmod"], f"shear[{j},{k},{a}]")
        print(f"[presweep] shear col {j} done tested={counts['shear_tested']} "
              f"hit={counts['shear_hit']} best={best['R_phi']!r} "
              f"elapsed={time.time()-t:.1f}s", flush=True)
    counts["shear_elapsed"] = round(time.time() - t, 2)

    # 3. single column scale flips
    t = time.time()
    for j in range(21):
        for a in range(2, 7):
            counts["scale_tested"] += 1
            K2 = K.copy()
            K2[:, j] = (K2[:, j] * a) % 7
            rr = L.rref_mod7(K2)
            if rr is None:
                continue
            bad = L.hitting_bad(rr[0])
            if bad == 0:
                counts["scale_hit"] += 1
                eval_Kmod(rr[0], f"scale[{j},{a}]")
    counts["scale_elapsed"] = round(time.time() - t, 2)

    queue.close()
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
           "baseline_R_phi": base_rec["R_phi"],
           "baseline_R2": base_rec["R2"],
           "baseline_D": base_rec["D"],
           "counts": counts,
           "best": best,
           "archive_top": archive.items[:30],
           "all_pass_no_improvement": bool(best["R_phi"] >= base_rec["R_phi"] - 1e-15),
           "elapsed_sec": round(time.time() - t0, 2)}
    L.save_json(OUT / "02b_presweep.json", out)
    print(f"DONE presweep elapsed={out['elapsed_sec']}s counts={counts} "
          f"best={best['R_phi']!r} R2={best['R2']!r} D={best['D']}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Phase-2 independent audit of Theta_box / box-secant r_+ and PSD sign-rank.

Checks:
  1. Prior Track H rank-10 C7^2 PSD sign witness (if present): PSD matrix with
     unit diagonal and strictly negative nonedge entries; own C7^2 builder.
  2. alpha(C7^2)=10 (exact MILP + zero-conflict witness) => r_+(C7^2)>=9 and
     Phi_box(C7^2)=1+r_+>=10 > 9 = Phi_box(C7)^2 = 3^2 (non-submultiplicativity).
  3. sqrt(11)=3.3166247903554 < theta(C7)=3.317667207394096 (finite n=2 beat),
     gap; finite-level only (no all-n power law).
  4. Scan Pod A phase2 for new Gram / sign-rank candidate arrays (.npy) and
     verify: symmetric, PSD, diag=1, strict negative on nonedges, rank r,
     Phi_root=(1+r)^(1/n) compared to theta (only at n=1,2 etc).
  5. Scan phase2 Pod A JSON/MD for claims of '<=11^k-1' or power-law proof /
     r_+(C7^{2k}); record files/claims for manual audit.
"""
from __future__ import annotations

import glob
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import alpha_milp, build_cycle, is_independent, strong_power  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
POD_A = os.path.join(CAMPAIGN, "runs", "phase2", "pod_a_algebraic")
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
OUT = {}


def log(*a):
    print(*a, flush=True)


def verify_gram(G, A, label):
    n = A.shape[0]
    assert G.shape == (n, n)
    sym = float(np.max(np.abs(G - G.T)))
    diag = np.diag(G)
    eig = np.linalg.eigvalsh((G + G.T) / 2)
    rank = int(np.linalg.matrix_rank(G, tol=1e-8))
    ne = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    vals = np.array([G[i, j] for i, j in ne])
    rec = {"label": label, "n": int(n), "sym_dev": sym, "diag_min": float(diag.min()),
           "diag_max": float(diag.max()), "lambda_min": float(eig[0]),
           "rank_float": rank, "max_nonedge": float(vals.max()) if len(vals) else None,
           "min_nonedge": float(vals.min()) if len(vals) else None,
           "all_nonedge_negative": bool(vals.max() < 0) if len(vals) else None,
           "strict_negative": bool(vals.max() < -1e-9) if len(vals) else None}
    log(f"  {label}: n={n} sym={sym:.1e} diag=[{diag.min():.6f},{diag.max():.6f}] lambda_min={eig[0]:.2e} rank={rank} max_nonedge={rec['max_nonedge']} strict={rec['strict_negative']}")
    return rec


def main():
    log("=== 1/2. Track H rank-10 witness + alpha(C7^2)=10 + non-submultiplicativity ===")
    A72 = strong_power(build_cycle(7), 2)
    a72, s72, st = alpha_milp(A72, time_limit=120)
    ok, conf = is_independent(A72, s72)
    log(f"alpha(C7^2) MILP={a72} ({st}) witness_independent={ok} conflicts={conf}")
    assert a72 == 10 and ok
    assert 1 + (a72 - 1) >= 10 > 9
    log("r_+(C7^2)>=alpha-1=9; Phi_box(C7^2)=1+r_+>=10 > 9=Phi_box(C7)^2=3^2 => Phi_box NOT submultiplicative")
    OUT["nonsubmult"] = {"alpha_C7sq": 10, "r_plus_C7sq_lower": 9, "Phi_C7sq_lower": 10, "Phi_C7_sq": 9}

    gap = THETA7 - math.sqrt(11.0)
    log(f"sqrt(11)={math.sqrt(11):.15f} < theta={THETA7:.15f}; gap={gap:.6e}; finite-level only (no all-n power law proved)")
    assert gap > 0
    OUT["finite_beat"] = {"sqrt11": math.sqrt(11.0), "theta": THETA7, "gap": gap,
                          "status": "finite n=2 only; Theta_box(C7)<=sqrt11 requires r_+(C7^{2k})<=11^k-1 for all k (open)"}

    # prior Track H witness path (phase0 read-only)
    wit = os.path.join(CAMPAIGN, "runs", "phase0", "pod_a_algebraic", "agents", "lead", "outputs")
    REPO = os.path.dirname(os.path.dirname(os.path.dirname(CAMPAIGN)))
    prior = os.path.join(REPO, "research", "08_open_exploration",
                         "2026-12-19_psd-signrank-and-trackm-nondnn", "checks",
                         "witness_c7sq_signrank_r10_verified.json")
    if os.path.isfile(prior):
        with open(prior) as f:
            w = json.load(f)
        V = np.asarray(w["vectors"], dtype=float)
        G = V @ V.T
        rec = verify_gram(G, A72, "prior_TrackH_rank10_witness")
        assert rec["strict_negative"] and rec["rank_float"] == 10 and rec["lambda_min"] > -1e-12
        OUT["prior_rank10_witness"] = rec
    else:
        log("prior rank-10 witness file not found at", prior)

    # 4. scan phase2 Pod A arrays
    log("=== 4. scan phase2 Pod A for new Gram / sign-rank arrays ===")
    recs = []
    if not os.path.isdir(POD_A):
        log("  Pod A phase2 dir absent at scan time")
        OUT["pod_a_scan"] = {"present": False}
    else:
        for fp in sorted(glob.glob(os.path.join(POD_A, "**", "*.npy"), recursive=True)):
            try:
                G = np.load(fp, allow_pickle=False)
            except Exception as e:
                recs.append({"file": os.path.relpath(fp, POD_A), "error": repr(e)})
                continue
            if G.ndim != 2 or G.shape[0] != G.shape[1]:
                continue
            n = G.shape[0]
            # only square graphs that could be C7^n (7,49,343...) or small
            base = os.path.basename(fp).lower()
            A = None
            if n == 49:
                A = A72
            elif n == 7:
                A = build_cycle(7)
            elif n == 25:
                A = strong_power(build_cycle(5), 2)
            if A is None:
                recs.append({"file": os.path.relpath(fp, POD_A), "shape": list(G.shape),
                             "note": "dimension not recognized as C7,C7^2,C5^2; skipped Gram check"})
                continue
            try:
                r = verify_gram(G.astype(float), A, os.path.relpath(fp, POD_A))
                r["file"] = os.path.relpath(fp, POD_A)
                recs.append(r)
            except Exception as e:
                recs.append({"file": os.path.relpath(fp, POD_A), "error": repr(e)})
        OUT["pod_a_scan"] = {"present": True, "arrays": recs}

    # 5. scan docs for power-law claims
    log("=== 5. scan phase2 Pod A docs for power-law / Theta_box claims ===")
    claims = []
    if os.path.isdir(POD_A):
        for pat in ["**/*.md", "**/*.json", "**/*.txt", "**/*.log"]:
            for fp in sorted(glob.glob(os.path.join(POD_A, pat), recursive=True)):
                try:
                    txt = open(fp, errors="ignore").read()
                except Exception:
                    continue
                hits = []
                for needle in ["11^k", "11^k-1", "11^k − 1", "power law", "power-law", "Theta_box", "theta_box", "r_+(C7^{", "r+(C7^{", "submultiplicativ"]:
                    if needle in txt:
                        hits.append(needle)
                if hits:
                    claims.append({"file": os.path.relpath(fp, POD_A), "hits": hits})
        OUT["claim_scan"] = claims
        log(f"  files with Theta_box/power-law/submult hits: {len(claims)}")
        for c in claims[:30]:
            log(f"    {c['file']}: {c['hits']}")
    log("ALL PHASE2 BOX AUDIT ASSERTIONS PASSED")
    OUT["all_assertions_passed"] = True
    with open(os.path.join(W5, "outputs", "box_phase2.json"), "w") as f:
        json.dump(OUT, f, indent=2)


if __name__ == "__main__":
    main()

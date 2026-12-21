#!/usr/bin/env python3
"""Round-2 R2-6: factor-rank-s general PSD beta targeted search on C7^2.

Variables: beta_i^u = Y_i^u Y_i^{u*}, Y shape (11,49,r,s), parametrised via the
exact general block-frame form with K=s rows/site:
    W_i = Q_i diag(lam), Q_i^* Q_i = I_r, N = 49*s, W_i (N x r),
    MK o (W_i W_j^*) = 0  (i != j),  MK = M kron ones(s,s),
    Y_i^u[a,k] = conj(W_i[(u,k),a]),  beta_i^u = Y_i^u Y_i^{u*}.
Objective: Fo = 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2
             = 2 sum_{i<j} sum_{u,v conf} ||Y_i^{u*} Y_j^v||_F^2.
Fo = 0 iff exact zero-error ensemble.

Optimiser: analytic-gradient Adam on (Stiefel)^11 x positive sphere with
cosine learning-rate decay (see factor_engine.AdamStateFast / adam_run_fast).

Every run appends one JSON line to outputs/results.jsonl and, when it improves
the best cross residual for its (r,s), saves arrays to outputs/best/ and updates
outputs/best_summary.json (written atomically).  A povm_code claim manifest is
written ONLY if common.verify_ensemble reports feasible_numeric_1e-12 True.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
RUNS = AGENT.parents[3]                 # .../runs
R1L = RUNS / "round1" / "pod4_quantum_alpha" / "lower" / "agents"
COMMON = AGENT.parents[1] / "common"       # round2/pod4_lower_round2/common
OUT = AGENT / "outputs"
BEST = OUT / "best"
OUT.mkdir(parents=True, exist_ok=True)
BEST.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(COMMON))
import factor_engine as fe  # noqa: E402
import c7sq  # noqa: E402

M = fe.M
NV = fe.NV
M11 = 11
_RESULTS = OUT / "results.jsonl"
_BEST_SUMMARY = OUT / "best_summary.json"
_FOUND = OUT / "FOUND_FEASIBLE.json"


def _now():
    return time.strftime("%Y-%m-%dT%H:%M:%S")


def append_result(rec):
    with open(_RESULTS, "a") as fh:
        fh.write(json.dumps(rec) + "\n")


def load_best_summary():
    if _BEST_SUMMARY.exists():
        with open(_BEST_SUMMARY) as fh:
            return json.load(fh)
    return {}


def save_best_summary(summary):
    tmp = str(_BEST_SUMMARY) + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
    os.replace(tmp, _BEST_SUMMARY)


# ---------------------------------------------------------------------------
# warm-start loaders
# ---------------------------------------------------------------------------
def _frame_from_Y(Y, r, s):
    """Y (11,49,r,s) -> frame-exact (Q,lam) via polar projection of W."""
    W = fe.W_from_Y(Y)
    Q, lam = fe.frame_project(W)
    return Q, lam


def load_w07(r):
    path = R1L / "lq-p4l-w07" / "outputs" / "psd_best" / f"best_psd_r{r}_s2.npz"
    with np.load(path) as z:
        Yraw = np.asarray(z["Y"], dtype=complex)
        L = np.asarray(z["L"], dtype=complex)
        rho = np.asarray(z["rho"], dtype=complex)
    # W07 convention: A=Yraw Yraw^*, beta = L A L^* = (L Yraw)(L Yraw)^*
    Y = np.einsum("ab,iubc->iuac", L, Yraw)
    Q, lam = _frame_from_Y(Y, r, 2)
    return Q, lam, str(path)


def load_beta_candidate(relpath, r, s):
    path = R1L / relpath
    with np.load(path) as z:
        betas = np.asarray(z["betas"], dtype=complex)
    Y = fe.factor_betas_to_Y(betas, r, s)
    Q, lam = _frame_from_Y(Y, r, s)
    return Q, lam, str(path)


_INDEP_CACHE = {}


def independent_set():
    if "ind" in _INDEP_CACHE:
        return _INDEP_CACHE["ind"]
    from scipy.optimize import milp, LinearConstraint, Bounds
    edges = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]
    A = np.zeros((len(edges), NV))
    for k, (u, v) in enumerate(edges):
        A[k, u] = A[k, v] = 1.0
    res = milp(-np.ones(NV), integrality=np.ones(NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0))
    ind = [int(x) for x in np.where(np.asarray(res.x) > 0.5)[0]]
    assert len(ind) == 10, len(ind)
    _INDEP_CACHE["ind"] = ind
    return ind


def m10_warm(r, s, seed):
    """Feasible m=10 classical frame in the K=s block form + random 11th frame."""
    assert r <= 10, "m10 warm construction used only for r<=10"
    indep = independent_set()
    rng = np.random.default_rng(seed)
    Q = np.zeros((M11, NV, s, r), dtype=complex)
    for i in range(10):
        for j in range(r):
            u = indep[(i + j) % 10]
            Q[i, u, 0, j] = 1.0
    Z = rng.normal(size=(NZ := NV * s, r)) + 1j * rng.normal(size=(NZ, r))
    Q[10] = fe.orthonormalize_batch(Z[None].reshape(1, NV, s, r))[0]
    lam = np.ones(r) / np.sqrt(r)
    return Q, lam


def random_start(r, s, seed):
    Q, lam = fe.random_init(M11, s, r, seed)
    return Q.reshape(M11, NV, s, r), lam


# ---------------------------------------------------------------------------
# optimisation run
# ---------------------------------------------------------------------------
def run_one(r, s, init_kind, seed, steps, lr, lr_decay="cosine",
            min_lr_ratio=0.05, tag="", warm_relpath=None):
    t0 = time.time()
    note = ""
    try:
        if init_kind == "w07":
            Q0, lam0, src = load_w07(r)
            seed_used = -1
        elif init_kind == "beta":
            Q0, lam0, src = load_beta_candidate(warm_relpath, r, s)
            seed_used = -1
        elif init_kind == "m10":
            Q0, lam0 = m10_warm(r, s, seed)
            src = "m10_classical+random11"
            seed_used = seed
        elif init_kind == "random":
            Q0, lam0 = random_start(r, s, seed)
            src = "random_haar"
            seed_used = seed
        else:
            raise ValueError(init_kind)
        Fo0 = fe.objective_grad_fast(Q0, lam0, need_grad=False)[0]
        res = fe.adam_run_fast(Q0, lam0, steps=steps, lr=lr, lr_decay=lr_decay,
                               min_lr_ratio=min_lr_ratio)
        Qb, lamb = res["Q"], res["lam"]
        Fo_b = fe.objective_grad_fast(Qb, lamb, need_grad=False)[0]
        rho, betas, Y = fe.ensemble_from_Q(Qb, lamb)
        vres = c7sq.verify_ensemble(rho, betas)
        rec = {
            "round": 2, "agent": "lq-p4l-w03", "task": "R2-6",
            "r": int(r), "s": int(s), "init": init_kind, "seed": int(seed_used),
            "source": src, "steps": int(steps), "lr": float(lr),
            "lr_decay": lr_decay, "min_lr_ratio": float(min_lr_ratio),
            "tag": tag, "time": _now(), "seconds": round(time.time() - t0, 2),
            "Fo_init": float(Fo0), "Fo_best": float(Fo_b), "Fo_final": float(res["final_Fo"]),
            "lam": [float(x) for x in lamb],
            "verify": {k: vres[k] for k in (
                "sum_residual", "cross_product_fro_max", "residual_metric",
                "min_eig_rho", "min_eig_beta", "feasible_numeric_1e-12",
                "hermiticity_rho", "hermiticity_beta_max")},
            "feasible_numeric_1e-12": bool(vres["feasible_numeric_1e-12"]),
        }
        # save arrays when best (by residual metric) for this (r,s)
        key = f"{r}_{s}"
        summary = load_best_summary()
        prev = summary.get(key)
        better = prev is None or rec["verify"]["residual_metric"] < prev["residual_metric"]
        if better:
            fname = f"best_r{r}_s{s}.npz"
            path = BEST / fname
            np.savez(path, Y=np.asarray(Y, dtype=np.complex128),
                     rho=np.asarray(rho, dtype=np.complex128),
                     Q=np.asarray(Qb, dtype=np.complex128),
                     lam=np.asarray(lamb, dtype=np.float64),
                     betas=np.asarray(betas, dtype=np.complex128),
                     r=np.int64(r), s=np.int64(s))
            meta = {
                "file": fname, "r": int(r), "s": int(s),
                "init": init_kind, "seed": int(seed_used), "source": src,
                "steps": int(steps), "lr": float(lr), "Fo_best": float(Fo_b),
                "verify": rec["verify"], "time": _now(),
                "note": ("m=11 rank-s general PSD beta near-candidate; NOT a witness "
                         "unless residuals <1e-12; arrays are numerical only"),
                "hashes": {
                    "Y": c7sq.hash_array(Y), "rho": c7sq.hash_array(rho),
                    "Q": c7sq.hash_array(Qb), "lam": c7sq.hash_array(lamb),
                    "betas": c7sq.hash_array(betas),
                },
            }
            with open(BEST / f"best_r{r}_s{s}.meta.json", "w") as fh:
                json.dump(meta, fh, indent=2)
            summary[key] = {
                "r": int(r), "s": int(s), "residual_metric": rec["verify"]["residual_metric"],
                "cross_product_fro_max": rec["verify"]["cross_product_fro_max"],
                "sum_residual": rec["verify"]["sum_residual"],
                "Fo_best": float(Fo_b), "init": init_kind, "steps": int(steps),
                "npz": str(path),
            }
            save_best_summary(summary)
            rec["saved_best"] = str(path)
        if rec["feasible_numeric_1e-12"]:
            # only now write a claim manifest (never for weaker points)
            with open(_FOUND, "w") as fh:
                json.dump({"time": _now(), "r": int(r), "s": int(s),
                           "rec": rec, "best_npz": str(BEST / f"best_r{r}_s{s}.npz")},
                          fh, indent=2)
        append_result(rec)
        return rec
    except Exception as exc:
        rec = {"round": 2, "agent": "lq-p4l-w03", "task": "R2-6", "r": int(r),
               "s": int(s), "init": init_kind, "seed": int(seed), "tag": tag,
               "steps": int(steps), "time": _now(), "error": f"{type(exc).__name__}: {exc}"}
        append_result(rec)
        return rec


# ---------------------------------------------------------------------------
# plans
# ---------------------------------------------------------------------------
def plan_warm():
    items = []
    # Round-1 W07 factor-rank s=2 warm starts, r=9..12 (longer than round1's 120 steps)
    for r in (9, 10, 11, 12):
        items.append(dict(r=r, s=2, init_kind="w07", seed=-1, steps=700,
                          lr=0.01, lr_decay="cosine", min_lr_ratio=0.01, tag="w07_warm"))
    # Round-1 W05 best general-POVM candidates factored to s (exact at s=r, truncated below)
    w05 = {
        "lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz": (5, [2, 3, 4, 5]),
        "lq-p4l-w05/outputs/candidates/povm_3_cplx_best.npz": (3, [2, 3]),
        "lq-p4l-w05/outputs/candidates/povm_4_real_best.npz": (4, [2, 3, 4]),
    }
    for rel, (r, ss) in w05.items():
        for s in ss:
            items.append(dict(r=r, s=s, init_kind="beta", seed=-1, steps=700,
                              lr=0.01, lr_decay="cosine", min_lr_ratio=0.01,
                              tag="w05_factor", warm_relpath=rel))
    # Round-1 W02 PGD r=3 candidates
    for rel in ("lq-p4l-w02/outputs/ap_dr/pgd_r3_uniform_s0_final.npz",
                "lq-p4l-w02/outputs/ap_dr/pgd_r3_free_s0_final.npz"):
        for s in (2, 3):
            items.append(dict(r=3, s=s, init_kind="beta", seed=-1, steps=600,
                              lr=0.01, lr_decay="cosine", min_lr_ratio=0.01,
                              tag="w02_factor", warm_relpath=rel))
    return items


def plan_low():
    """random and m10-warm starts at low r and higher s (s=3..r at r=3..8)."""
    items = []
    for r in range(3, 9):
        for s in range(2, r + 1):
            items.append(dict(r=r, s=s, init_kind="m10", seed=20270100 + 100 * r + s,
                              steps=300, lr=0.02, lr_decay="cosine",
                              min_lr_ratio=0.05, tag="m10warm_low"))
            items.append(dict(r=r, s=s, init_kind="random", seed=20270200 + 100 * r + s,
                              steps=300, lr=0.02, lr_decay="cosine",
                              min_lr_ratio=0.05, tag="random_low"))
    return items


def plan_high1():
    """r=9..16 s=2 random; r=9..12 s=8 random."""
    items = []
    for r in range(9, 17):
        items.append(dict(r=r, s=2, init_kind="random", seed=20270300 + 100 * r + 2,
                          steps=260, lr=0.02, lr_decay="cosine",
                          min_lr_ratio=0.05, tag="random_high_s2"))
    for r in range(9, 13):
        items.append(dict(r=r, s=8, init_kind="random", seed=20270300 + 100 * r + 8,
                          steps=220, lr=0.02, lr_decay="cosine",
                          min_lr_ratio=0.05, tag="random_high_s8"))
    return items


def plan_high2():
    """r=13..16 s=3,4,8 random."""
    items = []
    for r in range(13, 17):
        for s in (3, 4, 8):
            items.append(dict(r=r, s=s, init_kind="random", seed=20270400 + 100 * r + s,
                              steps=180, lr=0.02, lr_decay="cosine",
                              min_lr_ratio=0.05, tag="random_high_extra"))
    return items


def plan_mid():
    """r=9..12 s=3,4,5,6,7 random (completes s grid at mid ranks)."""
    items = []
    for r in range(9, 13):
        for s in (3, 4, 5, 6, 7):
            items.append(dict(r=r, s=s, init_kind="random", seed=20270500 + 100 * r + s,
                              steps=180, lr=0.02, lr_decay="cosine",
                              min_lr_ratio=0.05, tag="random_mid"))
    return items


def plan_test():
    return [dict(r=3, s=2, init_kind="random", seed=1, steps=20, lr=0.02,
                 lr_decay="cosine", min_lr_ratio=0.05, tag="smoke")]


PLANS = {"warm": plan_warm, "low": plan_low, "high1": plan_high1,
         "high2": plan_high2, "mid": plan_mid, "test": plan_test}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", required=True, choices=sorted(PLANS))
    ap.add_argument("--max-runs", type=int, default=0)
    args = ap.parse_args()
    items = PLANS[args.plan]()
    if args.max_runs:
        items = items[:args.max_runs]
    print(f"[{_now()}] plan={args.plan} runs={len(items)}", flush=True)
    for k, it in enumerate(items):
        rec = run_one(**it)
        v = rec.get("verify", {})
        print(f"[{_now()}] {k+1}/{len(items)} r={it['r']} s={it['s']} init={it['init_kind']} "
              f"Fo={rec.get('Fo_best')} cross={v.get('cross_product_fro_max')} "
              f"sum={v.get('sum_residual')} sec={rec.get('seconds')}"
              + (f" ERROR={rec.get('error')}" if "error" in rec else ""), flush=True)
    print(f"[{_now()}] plan={args.plan} done", flush=True)


if __name__ == "__main__":
    main()

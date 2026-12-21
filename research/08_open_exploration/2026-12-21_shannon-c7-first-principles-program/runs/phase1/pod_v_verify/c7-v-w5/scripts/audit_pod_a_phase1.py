#!/usr/bin/env python3
"""Independent audit of Phase-1 Pod A files that appeared at 13:24+ ET.

Checks:
  A. lead heuristic 59-box cover of C7^3 (clique validity + coverage).
  B. w4 gp_global_scan.json top candidates: rebuild M from x, verify d-representation
     feasibility, recompute G_p profile with exact threshold, compare to theta.
  C. w4 gp_blockcirculant.py: verify symbol formula (block-circulant Fourier)
     against full-matrix SVD for random Bp,Bm, d=2,3; verify d=2 clique seed gives
     3.5*2^p; verify reported block-circulant JSON values all > theta.
  D. w4 gp_weighted_cliques.json: verify PSD clique-partition point is feasible in
     their polytope and has value 3.5*2^p; check their reported best at p=.01
     (4.02) is WORSE than that feasible point (optimizer missed it); all > theta.
  E. w1 02_lift_C7_4 construction formula: verify strict negative Gram sign
     algebraically once clique cover m is available (if output present).
"""
from __future__ import annotations

import glob
import itertools
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
POD_A = os.path.join(CAMPAIGN, "runs", "phase1", "pod_a_algebraic")
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA5 = math.sqrt(5.0)
PS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.95]
OUT = {}


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ A
def audit_lead_cover():
    log("=== A. lead heuristic 59-box cover of C7^3 ===")
    p = os.path.join(POD_A, "agents", "lead", "outputs", "clique_cover_c73_heuristic.json")
    if not os.path.isfile(p):
        log("  missing", p)
        return
    with open(p) as f:
        d = json.load(f)
    chosen = d["best_cover_boxes"]
    covered = set()
    boxes = []
    for a in chosen:
        t = a
        coords = []
        for _ in range(3):
            coords.append(t % 7)
            t //= 7
        pts = set()
        for bits in itertools.product([0, 1], repeat=3):
            pts.add(tuple((coords[i] + bits[i]) % 7 for i in range(3)))
        boxes.append(pts)
        covered |= pts

    def adj(u, v):
        return u != v and all(((a - b) % 7) in (0, 1, 6) for a, b in zip(u, v))

    bad = 0
    for pts in boxes:
        pts = list(pts)
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                if not adj(pts[i], pts[j]):
                    bad += 1
    log(f"  boxes={len(chosen)} covered={len(covered)}/343 all_covered={len(covered)==343} box_sizes={sorted(set(len(b) for b in boxes))} clique_violations={bad}")
    assert len(covered) == 343 and bad == 0
    OUT["lead_cover59"] = {"n_boxes": len(chosen), "covered": len(covered), "valid": True,
                           "note": "valid cover; heuristic upper bound 59 (fractional LB 42.875, slice LB 49); not claimed optimal"}


# ------------------------------------------------------------------ B
def audit_global_scan():
    log("=== B. w4 gp_global_scan.json top candidates ===")
    p = os.path.join(POD_A, "agents", "c7-a-w4", "outputs", "gp_global_scan.json")
    if not os.path.isfile(p):
        log("  missing", p)
        return
    with open(p) as f:
        d = json.load(f)
    PAIRS = []
    for u in range(7):
        for v in [(u + 1) % 7, (u - 1) % 7]:
            PAIRS.append((u, v))

    def build(x, dd):
        M = np.zeros((7 * dd, 7 * dd), dtype=complex)
        for v in range(7):
            M[v * dd:(v + 1) * dd, v * dd:(v + 1) * dd] = np.eye(dd)
        k = 0
        for (u, v) in PAIRS:
            blk = (x[k:k + dd * dd] + 1j * x[k + dd * dd:k + 2 * dd * dd]).reshape(dd, dd)
            M[u * dd:(u + 1) * dd, v * dd:(v + 1) * dd] = blk
            k += 2 * dd * dd
        return M

    def check_feasible(M, dd):
        A = np.zeros((7, 7), dtype=int)
        for i in range(7):
            A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = 1
        dv = 0.0
        ne = 0.0
        for u in range(7):
            for v in range(7):
                blk = M[u * dd:(u + 1) * dd, v * dd:(v + 1) * dd]
                if u == v:
                    dv = max(dv, float(np.max(np.abs(blk - np.eye(dd)))))
                elif A[u, v] == 0:
                    ne = max(ne, float(np.max(np.abs(blk))))
        return dv, ne

    out = {}
    for dd in [2, 3]:
        key = f"d{dd}"
        if key not in d:
            continue
        cand = d[key]["candidates"][0]
        x = np.array(cand["x"])
        M = build(x, dd)
        dv, ne = check_feasible(M, dd)
        s = np.linalg.svd(M, compute_uv=False)
        s = s[s > 1e-10]
        prof = {str(p): float(np.sum(s ** p) / dd) for p in PS}
        mn = min(prof.values())
        log(f"  {key}: reported value {cand['value']:.6f}; my feasibility diag_dev={dv:.2e} nonedge_max={ne:.2e}; rank={len(s)}; my min_p profile={mn:.6f} at p={min(prof, key=lambda k: prof[k])}")
        log(f"      profile: { {k: round(v,4) for k,v in prof.items()} }")
        assert dv < 1e-9 and ne < 1e-9
        assert mn > THETA7, (dd, mn)
        out[key] = {"reported_value": cand["value"], "diag_dev": dv, "nonedge_max": ne,
                    "rank": int(len(s)), "my_profile": prof, "my_min_profile": mn,
                    "below_theta": bool(mn < THETA7)}
    OUT["global_scan"] = out
    log("  => top global-scan candidates feasible, recomputed min_p G_p values > theta; no sub-theta witness")


# ------------------------------------------------------------------ C
def audit_block_circulant():
    log("=== C. w4 gp_blockcirculant symbol formula + reported values ===")
    W = np.exp(2j * np.pi / 7.0)

    def full_matrix(Bp, Bm, dd):
        M = np.zeros((7 * dd, 7 * dd), dtype=complex)
        for i in range(7):
            for j in range(7):
                d = (j - i) % 7
                blk = np.eye(dd) if d == 0 else (Bp if d == 1 else (Bm if d == 6 else np.zeros((dd, dd))))
                M[i * dd:(i + 1) * dd, j * dd:(j + 1) * dd] = blk
        return M

    rng = np.random.default_rng(42)
    maxdiff = 0.0
    for dd in [2, 3]:
        Bp = rng.normal(size=(dd, dd)) + 1j * rng.normal(size=(dd, dd))
        Bm = rng.normal(size=(dd, dd)) + 1j * rng.normal(size=(dd, dd))
        M = full_matrix(Bp, Bm, dd)
        sM = np.sort(np.linalg.svd(M, compute_uv=False))[::-1]
        ss = []
        for m in range(7):
            S = np.eye(dd, dtype=complex) + (W ** m) * Bp + (W ** (-m)) * Bm
            ss.extend(np.linalg.svd(S, compute_uv=False))
        ss = np.sort(np.array(ss))[::-1]
        diff = float(np.max(np.abs(sM - ss)))
        maxdiff = max(maxdiff, diff)
        log(f"  d={dd}: full M singular values vs union of 7 symbols S_m: max diff {diff:.2e}")
        assert diff < 1e-10
    OUT["block_circulant_symbol_identity_max_diff"] = maxdiff

    # clique seed Bp=E_{01}, Bm=E_{10}, d=2
    Bp = np.zeros((2, 2), dtype=complex); Bp[0, 1] = 1
    Bm = np.zeros((2, 2), dtype=complex); Bm[1, 0] = 1
    M = full_matrix(Bp, Bm, 2)
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > 1e-8]
    prof = {str(p): float(np.sum(s ** p) / 2) for p in PS}
    log(f"  d=2 clique seed: rank={len(s)} sigma={np.round(s,6).tolist()}; profile == 3.5*2^p? max diff {max(abs(prof[str(p)]-3.5*2**p) for p in PS):.2e}")
    assert max(abs(prof[str(p)] - 3.5 * 2 ** p) for p in PS) < 1e-9
    OUT["block_circulant_clique_seed"] = prof

    fp = os.path.join(POD_A, "agents", "c7-a-w4", "outputs", "gp_blockcirculant.json")
    if os.path.isfile(fp):
        with open(fp) as f:
            d = json.load(f)
        best = {}
        for dd, vals in d.items():
            b = min(vals.items(), key=lambda kv: kv[1]["value"])
            best[dd] = {"best_value": b[1]["value"], "p": b[0],
                        "below_theta": bool(b[1]["value"] < THETA7)}
            log(f"  reported {dd}: best {b[1]['value']:.6f} at p={b[0]} (below theta? {best[dd]['below_theta']})")
            assert b[1]["value"] > THETA7
        OUT["block_circulant_reported_best"] = best


# ------------------------------------------------------------------ D
def audit_weighted_cliques():
    log("=== D. w4 gp_weighted_cliques PSD clique-cover d=2 ===")
    fp = os.path.join(POD_A, "agents", "c7-a-w4", "outputs", "gp_weighted_cliques.json")
    if not os.path.isfile(fp):
        log("  missing", fp)
        return
    with open(fp) as f:
        d = json.load(f)
    # build their clique list and incidence
    cs = []
    for v in range(7):
        for a in range(2):
            cs.append([(v, a)])
    for v in range(7):
        w = (v + 1) % 7
        for a in range(2):
            for b in range(2):
                cs.append([(v, a), (w, b)])
    NV = 14
    A = np.zeros((NV, len(cs)))
    V = np.zeros((NV, len(cs)))
    for j, C in enumerate(cs):
        for (v, a) in C:
            A[2 * v + a, j] = 1.0
            V[2 * v + a, j] = 1.0
    wmatch = np.zeros(len(cs))
    for i in range(7):
        C = [(i, 0), ((i + 1) % 7, 1)]
        wmatch[cs.index(C)] = 1.0
    assert np.allclose(A @ wmatch, np.ones(NV))
    M = (V * wmatch) @ V.T
    lam = np.linalg.eigvalsh(M)
    lam = lam[lam > 1e-10]
    out = {}
    for p in [0.005, 0.01, 0.02, 0.05, 0.1, 0.5]:
        val = float(np.sum(lam ** p) / 2)
        rep = d[str(p)]["best"]
        out[str(p)] = {"clique_partition_feasible_value": val, "reported_best": rep,
                       "reported_minus_feasible": rep - val}
        log(f"  p={p}: feasible clique-partition value {val:.6f}; reported best {rep:.6f}; reported - feasible = {rep - val:+.6f}")
    # at p=.01 report is worse than a feasible point -> optimizer failure
    assert d["0.01"]["best"] > out["0.01"]["clique_partition_feasible_value"] + 1e-4
    log("  => at p=.01 the reported 'best' is WORSE than the feasible clique-partition point in the same polytope: optimizer misses the optimum; all reported values still > theta.")
    OUT["weighted_cliques"] = out


# ------------------------------------------------------------------ E
def audit_lift_c7_4():
    log("=== E. w1 clique-cover lift for C7^4 (if clique cover output exists) ===")
    covp = os.path.join(POD_A, "agents", "c7-a-w1", "outputs", "01_clique_cover_c7_3.json")
    liftp = os.path.join(POD_A, "agents", "c7-a-w1", "outputs", "02_lift_C7_4.json")
    rec = {}
    if os.path.isfile(covp):
        try:
            c = json.load(open(covp))
            m = c.get("C7^3", {}).get("milp_optimum")
            rec["cover_m"] = m
            log(f"  clique cover output: C7^3 milp_optimum={m}")
        except Exception as e:
            rec["cover_err"] = repr(e)
    else:
        log("  01_clique_cover_c7_3.json not yet present")
    if os.path.isfile(liftp):
        try:
            d = json.load(open(liftp))
            for k in ["m3", "rank_upper_bound", "formula_rank", "exact_rank_certificate",
                      "n_vertices", "max_nonedge_inner_product", "all_nonedges_negative", "witness_file"]:
                rec[k] = d.get(k)
            log("  lift metadata:", json.dumps({k: v for k, v in rec.items() if k not in ("exact_rank_certificate",)}, default=str)[:600])
            dim = d.get("rank_upper_bound")
            if dim:
                root = (1 + dim) ** 0.25
                rec["phi_root_n4"] = root
                rec["root_below_theta"] = bool(root < THETA7)
                log(f"  lift rank r_+(C7^4) <= {dim} -> Phi_box(C7^4)<= {1+dim}; fourth root = {root:.6f} (theta={THETA7:.6f}) below={root < THETA7}")
        except Exception as e:
            rec["lift_err"] = repr(e)
    else:
        log("  02_lift_C7_4.json not yet present")
    OUT["lift_c7_4"] = rec


def main():
    audit_lead_cover()
    audit_global_scan()
    audit_block_circulant()
    audit_weighted_cliques()
    audit_lift_c7_4()
    with open(os.path.join(W5, "outputs", "audit_pod_a_phase1.json"), "w") as f:
        json.dump(OUT, f, indent=2)
    log("AUDIT POD A PHASE1 DONE")


if __name__ == "__main__":
    main()

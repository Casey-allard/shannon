#!/usr/bin/env python3
"""w5 Phase-9 independent audit of the u1-face Rényi-2 collision bound.

Checks known Phase-8/9 candidates and runs independent n=2 LP-vertex search,
n=3 hyperplane/coset/product checks, support-rank vertex criterion
A_S p_S=b and rank([A_S;1])=|S|; writes outputs/verify_phase9_audit.json.
"""
from __future__ import annotations

import glob
import itertools
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

P = 7
B = [0, 1, 2, 5, 6]
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
W1 = np.eye(7) + (1 / (2 * math.cos(math.pi / 7))) * np.array(
    [[1 if (i - j) % 7 in (1, 6) else 0 for j in range(7)] for i in range(7)])


def build_constraints(n):
    states = list(itertools.product(range(P), repeat=n))
    N = len(states)
    rows = []
    seen = set()
    for f in itertools.product(B, repeat=n):
        if all(v == 0 for v in f) or f in seen:
            continue
        neg = tuple((-v) % P for v in f)
        seen.add(f); seen.add(neg)
        rc = np.zeros(N); rs = np.zeros(N)
        for i, x in enumerate(states):
            dot = sum(f[j] * x[j] for j in range(n)) % P
            rc[i] = math.cos(2 * math.pi * dot / P)
            rs[i] = math.sin(2 * math.pi * dot / P)
        rows.append(rc); rows.append(rs)
    return np.array(rows), states


def fourier_res(p, n):
    maxr = 0.0
    states = list(itertools.product(range(P), repeat=n))
    for f in itertools.product(B, repeat=n):
        if all(v == 0 for v in f):
            continue
        val = 0j
        for i, x in enumerate(states):
            dot = sum(f[j] * x[j] for j in range(n)) % P
            val += p[i] * np.exp(-2j * math.pi * dot / P)
        maxr = max(maxr, abs(val))
    return maxr


def Wp_res(p, n):
    th_inv_n = THETA ** (-n)
    arr = p.reshape([7] * n)
    for axis in range(n):
        arr = np.moveaxis(np.tensordot(W1, arr, axes=([0], [axis])), 0, axis)
    return float(np.max(np.abs(arr - th_inv_n)))


def entropy(p):
    return -sum(float(x) * math.log(float(x)) for x in p if x > 1e-15)


def vertex_check(p, C, n):
    S = [i for i, x in enumerate(p) if x > 1e-9]
    s = len(S)
    M = np.vstack([C[:, S], np.ones((1, s))])
    rank = int(np.linalg.matrix_rank(M, tol=1e-9))
    b = np.zeros(M.shape[0]); b[-1] = 1.0
    # p_S itself should satisfy A_S p_S =0, sum=1
    resid = float(np.max(np.abs(M @ p[S] - b)))
    # least-squares solution uniqueness/residual
    return {"support": s, "support_indices": S, "rank_M": rank,
            "full_column_rank_vertex": rank == s, "residual_Mp_minus_b": resid}


def candidate_record(p, n, C, name):
    p = np.asarray(p, dtype=float)
    q2 = float(np.sum(p * p))
    target = 7 ** (-2 * n / 3)
    H = entropy(p)
    targetH = (2 / 3) * n * math.log(7)
    rec = {
        "name": name, "n": n, "sum": float(p.sum()), "min": float(p.min()), "max": float(p.max()),
        "collision_norm2": q2, "target_collision": target,
        "collision_below_target": bool(q2 < target - 1e-12),
        "collision_le_target": bool(q2 <= target + 1e-10),
        "H": H, "target_H": targetH, "H_above_target": bool(H > targetH - 1e-10),
        "nln_theta": n * math.log(THETA),
        "max_fourier_res_Bn": fourier_res(p, n),
        "max_abs_Wn_p_minus_theta_inv_n": Wp_res(p, n),
    }
    rec.update(vertex_check(p, C, n))
    rec["in_face_numeric"] = bool(p.min() >= -1e-10 and abs(p.sum() - 1) < 1e-9
                                 and rec["max_fourier_res_Bn"] < 1e-8
                                 and rec["max_abs_Wn_p_minus_theta_inv_n"] < 1e-8)
    return rec


def main():
    out = {"checks": {}, "discrepancies": [], "theta": THETA}
    C2, states2 = build_constraints(2)
    C3, states3 = build_constraints(3)
    # known Phase-8 lead n2 max-collision candidate
    leadp = os.path.join(CAMPAIGN, "runs", "phase8", "pod_s_spectral", "lead", "outputs", "n2_extreme_best.npy")
    if os.path.exists(leadp):
        out["checks"]["lead_n2_extreme"] = candidate_record(np.load(leadp), 2, C2, "lead_n2_extreme_best")
        if out["checks"]["lead_n2_extreme"]["collision_below_target"]:
            pass
        else:
            out["discrepancies"].append("lead n2 candidate collision exceeds target")
    # w2 collision candidate
    w2p = os.path.join(CAMPAIGN, "runs", "phase8", "pod_s_spectral", "w2_entropy_search", "outputs", "03_collision_n2.json")
    if os.path.exists(w2p):
        with open(w2p) as fh:
            w2 = json.load(fh)
        out["checks"]["w2_n2_collision"] = candidate_record(np.array(w2["best_collision_p"]), 2, C2, "w2_best_collision")
        out["checks"]["w2_n2_best_entropy"] = candidate_record(np.array(w2["best_entropy_p"]), 2, C2, "w2_best_entropy")
        if not out["checks"]["w2_n2_collision"]["collision_below_target"]:
            out["discrepancies"].append("w2 n2 collision candidate exceeds target")
    # independent random LP extreme points n=2
    Aeq2 = np.vstack([np.ones((1, 49)), C2])
    beq2 = np.zeros(Aeq2.shape[0]); beq2[0] = 1.0
    rng = np.random.default_rng(20261222)
    n2_samples = []
    for it in range(250):
        c = rng.normal(size=49)
        res = linprog(c, A_eq=Aeq2, b_eq=beq2, bounds=[(0, None)] * 49, method="highs")
        if not res.success:
            continue
        p = res.x
        n2_samples.append({"it": it, "collision": float(np.sum(p * p)), "H": entropy(p),
                           "support": int(np.sum(p > 1e-9)), "max_p": float(p.max()),
                           "face_res": fourier_res(p, 2)})
    if n2_samples:
        best_coll = max(n2_samples, key=lambda r: r["collision"])
        best_H = min(n2_samples, key=lambda r: r["H"])
        # recover best collision vector and vertex check
        allp = []
        rng2 = np.random.default_rng(20261222)
        for it in range(250):
            c = rng2.normal(size=49)
            res = linprog(c, A_eq=Aeq2, b_eq=beq2, bounds=[(0, None)] * 49, method="highs")
            if res.success:
                allp.append(res.x)
        bestv = max(allp, key=lambda p: float(np.sum(p * p)))
        out["checks"]["independent_n2_LP"] = {
            "num_samples": len(n2_samples), "max_collision_sample": best_coll["collision"],
            "max_collision_target": 7 ** (-4 / 3), "max_collision_below_target": best_coll["collision"] < 7 ** (-4 / 3),
            "min_H_sample": best_H["H"], "target_H": (2 / 3) * 2 * math.log(7),
            "min_H_above_target": best_H["H"] > (2 / 3) * 2 * math.log(7),
            "all_support_rank_vertices": all(vertex_check(p, C2, 2)["full_column_rank_vertex"] for p in allp),
            "all_face_residual_lt_1e-8": all(fourier_res(p, 2) < 1e-8 for p in allp),
            "best_collision_vector_check": candidate_record(bestv, 2, C2, "our_best_LP_collision"),
            "note": "250 random linear objectives; sampled extreme points only, not exhaustive vertex enumeration.",
        }
        if not best_coll["collision"] < 7 ** (-4 / 3):
            out["discrepancies"].append("independent n2 LP found collision above target")
    # n=3 hyperplane exact p_H
    H3 = [(x0, x1, x2) for x0, x1, x2 in itertools.product(range(7), repeat=3)
          if (x0 + 2 * x1 + 3 * x2) % 7 == 0]
    pH = np.zeros(343)
    for x in H3:
        pH[x[0] * 49 + x[1] * 7 + x[2]] = 1.0 / 49.0
    out["checks"]["hyperplane_n3"] = candidate_record(pH, 3, C3, "hyperplane_H")
    out["checks"]["hyperplane_n3"]["support_equals_49"] = out["checks"]["hyperplane_n3"]["support"] == 49
    if not (abs(out["checks"]["hyperplane_n3"]["collision_norm2"] - 1 / 49) < 1e-12
            and out["checks"]["hyperplane_n3"]["full_column_rank_vertex"]):
        out["discrepancies"].append("hyperplane n3 collision/vertex check failed")
    # n=3 coset mixtures of H
    coset_idx = {}
    for x in itertools.product(range(7), repeat=3):
        c = (x[0] + 2 * x[1] + 3 * x[2]) % 7
        coset_idx.setdefault(c, []).append(x[0] * 49 + x[1] * 7 + x[2])
    mix_samples = []
    for it in range(100):
        w = rng.dirichlet(np.ones(7))
        p = np.zeros(343)
        for c in range(7):
            for ind in coset_idx[c]:
                p[ind] = w[c] / 49.0
        mix_samples.append({"collision": float(np.sum(p * p)), "H": entropy(p),
                            "formula_collision": float(np.sum(w * w) / 49.0),
                            "face_res": fourier_res(p, 3)})
    out["checks"]["n3_coset_mixtures"] = {
        "num_samples": len(mix_samples),
        "max_collision_sample": max(x["collision"] for x in mix_samples),
        "collision_bound_1_over_49": 1 / 49,
        "max_H_sample": max(x["H"] for x in mix_samples),
        "min_H_sample": min(x["H"] for x in mix_samples),
        "target_H": 2 * math.log(7),
        "all_collision_le_1_over_49": all(x["collision"] <= 1 / 49 + 1e-12 for x in mix_samples),
        "all_H_ge_target": all(x["H"] >= 2 * math.log(7) - 1e-10 for x in mix_samples),
        "max_formula_residual": max(abs(x["collision"] - x["formula_collision"]) for x in mix_samples),
        "max_face_res": max(x["face_res"] for x in mix_samples),
        "note": "p(x)=w_{c(x)}/49 on cosets of H; formula norm2=sum w_c^2/49, H=ln49+H(w); all in P3 since each coset uniform has Fourier support in K whose nonzero words hit {3,4}.",
    }
    # n=3 product of lead n2 and an explicit n1 face point
    if os.path.exists(leadp):
        p2 = np.load(leadp)
        p1 = np.array([(1 + 0.99 * math.cos(2 * math.pi * 3 * x / 7)) / 7 for x in range(7)])
        prodp = np.kron(p2, p1)
        out["checks"]["n3_product_leadn2_x_n1"] = candidate_record(prodp, 3, C3, "product_n2best_x_n1face")
        out["checks"]["n3_product_leadn2_x_n1"]["formula_collision"] = float(np.sum(p2 * p2) * np.sum(p1 * p1))
        out["checks"]["n3_product_leadn2_x_n1"]["formula_H"] = entropy(p2) + entropy(p1)
    # SOS / dual claims audit: Phase-8 w4 linear relaxations fail, no Phase-9 w1/w4 output yet
    w4p = os.path.join(CAMPAIGN, "runs", "phase8", "pod_s_spectral", "w4_poly_uncert", "outputs", "02_collision_relaxations.json")
    if os.path.exists(w4p):
        with open(w4p) as fh:
            w4 = json.load(fh)
        out["checks"]["phase8_w4_relaxation_audit"] = {
            "why_linear_relaxations_fail": w4.get("why_linear_relaxations_fail"),
            "rows_summary": [{"n": r["n"], "max_atom_LP": r["max_atom_LP"],
                              "collision_target": r["collision_target_7_minus_2n_over3"]} for r in w4.get("rows", [])],
            "conclusion": "max-atom/autocorrelation LP bounds equal theta^{-n} and strictly exceed 7^{-2n/3} for n=1,2,3, so no linear relaxation implication; collision bound needs quadratic factorizability/nonlinear structure. No valid SOS/dual proof of collision bound present in Phase-8/9 outputs at audit time.",
        }
    # scan Phase-9 Pod S worker files
    p9 = os.path.normpath(os.path.join(HERE, "..", ".."))
    found = {}
    for rel in sorted(glob.glob(os.path.join(p9, "*"))):
        if not os.path.isdir(rel) or os.path.basename(rel) == "w5_phase9_audit":
            continue
        fs = []
        for root, dirs, files in os.walk(rel):
            for f in files:
                if f.endswith(".json") or f.endswith(".npy"):
                    fs.append(os.path.relpath(os.path.join(root, f), rel))
        if fs:
            found[os.path.basename(rel)] = sorted(fs)
    out["checks"]["phase9_worker_files"] = found
    out["pass"] = len(out["discrepancies"]) == 0
    with open(os.path.join(OUT_ROOT, "verify_phase9_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-9 collision audit")
    print("=" * 78)
    if "independent_n2_LP" in out["checks"]:
        r = out["checks"]["independent_n2_LP"]
        print("n2 LP:", r["num_samples"], "max collision", r["max_collision_sample"], "target", r["max_collision_target"],
              "below", r["max_collision_below_target"], "minH", r["min_H_sample"], "vertices", r["all_support_rank_vertices"])
    h = out["checks"]["hyperplane_n3"]
    print("n3 hyperplane: collision", h["collision_norm2"], "target", h["target_collision"],
          "support", h["support"], "rank", h["rank_M"], "vertex", h["full_column_rank_vertex"],
          "Fres", h["max_fourier_res_Bn"], "Wres", h["max_abs_Wn_p_minus_theta_inv_n"])
    if "n3_coset_mixtures" in out["checks"]:
        c = out["checks"]["n3_coset_mixtures"]
        print("n3 cosets:", c["num_samples"], "maxcoll", c["max_collision_sample"], "minH", c["min_H_sample"],
              "all<=1/49", c["all_collision_le_1_over_49"], "allH>=target", c["all_H_ge_target"])
    print("phase9 workers found:", found)
    print("discrepancies:", out["discrepancies"])
    print("PASS" if out["pass"] else "FAIL")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

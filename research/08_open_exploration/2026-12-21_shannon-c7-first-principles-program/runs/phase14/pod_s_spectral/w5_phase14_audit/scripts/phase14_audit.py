#!/usr/bin/env python3
"""w5 Phase-14 audit for Q_H with H=(1,1,2,3) m=4."""
from __future__ import annotations
import itertools, json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P12 = os.path.join(CAMPAIGN, "runs", "phase12", "pod_s_spectral", "w3_alpha_quotients", "outputs")
P14 = os.path.normpath(os.path.join(HERE, "..", ".."))
P = 7; H = (1, 1, 2, 3)
TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
TARGET = TH ** 4 / 7


def crep(x):
    x = tuple(y % P for y in x)
    return min(tuple((x[j] + c * H[j]) % P for j in range(4)) for c in range(P))


def main():
    D4 = {tuple(x % P for x in d) for d in itertools.product((-1, 0, 1), repeat=4)} - {(0, 0, 0, 0)}
    out = {"target_theta": TARGET, "H": list(H), "checks": {}, "discrepancies": []}
    # cosets, S, reconstructed adjacency
    reps = sorted({crep(x) for x in itertools.product(range(P), repeat=4)})
    idx = {r: i for i, r in enumerate(reps)}
    S = sorted({crep(x) for x in D4}); Sset = set(S)
    N = len(reps)
    A = np.zeros((N, N), dtype=int)
    for i, u in enumerate(reps):
        for j, v in enumerate(reps):
            if i != j and crep(tuple((v[t] - u[t]) % P for t in range(4))) in Sset:
                A[i, j] = 1
    out["reconstruction"] = {"N": N, "S_distinct": len(S), "degree": int(A.sum(1)[0]),
                             "edges": int(A.sum() // 2), "symmetric": bool(np.all(A == A.T)),
                             "no_loops": bool(np.all(np.diag(A) == 0))}
    # load provided adjacency
    Afile = os.path.join(P12, "A_E_1123.npy")
    A0 = np.load(Afile).astype(int)
    out["provided_adjacency"] = {"shape": list(A0.shape), "sum": int(A0.sum()), "degree_set": [int(A0.sum(1).min()), int(A0.sum(1).max())],
                                 "symmetric": bool(np.all(A0 == A0.T)), "diag_zero": bool(np.all(np.diag(A0) == 0)),
                                 "equals_reconstruction": bool(A0.shape == A.shape and np.array_equal(A0, A)),
                                 "same_spectrum_reconstruction": None}
    if A0.shape == A.shape:
        ev0 = np.linalg.eigvalsh(A0.astype(float)); ev1 = np.linalg.eigvalsh(A.astype(float))
        out["provided_adjacency"]["max_eig_diff_reconstruction"] = float(np.max(np.abs(ev0 - ev1)))
        out["provided_adjacency"]["same_spectrum_reconstruction"] = bool(np.max(np.abs(ev0 - ev1)) < 1e-8)
    # character spectrum for H^perp
    chars = [k for k in itertools.product(range(P), repeat=4) if sum(k[j] * H[j] for j in range(4)) % P == 0]
    eigs = np.array(sorted([sum(np.exp(2j * math.pi * (sum(k[j] * s[j] for j in range(4)) % P) / P) for s in S).real for k in chars]))
    evA = np.linalg.eigvalsh(A0.astype(float))
    out["spectrum_character_vs_provided"] = float(np.max(np.abs(eigs - evA)))
    out["inertia"] = {"n_plus": int(np.sum(eigs > 1e-7)), "n_minus": int(np.sum(eigs < -1e-7)),
                      "n_zero": int(np.sum(np.abs(eigs) <= 1e-7)), "min": float(eigs.min()), "max": float(eigs.max())}
    # alpha witness
    witf = os.path.join(P12, "ind_E_1123_ils.npy")
    wit = np.load(witf).astype(int)
    conflicts = [(int(wit[i]), int(wit[j])) for i in range(len(wit)) for j in range(i + 1, len(wit)) if A0[wit[i], wit[j]]]
    out["alpha15_witness"] = {"file": witf, "length": int(len(wit)), "distinct": bool(len(set(wit.tolist())) == len(wit)),
                              "in_range": bool(wit.min() >= 0 and wit.max() < 343),
                              "conflicts": len(conflicts), "zero_conflicts": len(conflicts) == 0,
                              "witness": wit.tolist(),
                              "exact_alpha_note": "Phase12 Pod V reports (1,1,2,3) exact alpha=15 via its own HiGHS MILP kOptimal15 (78.3s, explicit15); w5 verified witness 15 zero conflicts; MILP not rerun."}
    # theta Delsarte LP dual (quick)
    Sreps = []; se = set()
    for s in S:
        neg = tuple((-x) % P for x in s)
        if s in se:
            continue
        se.add(s); se.add(neg); Sreps.append(s)
    rows = []
    for s in Sreps:
        rows.append([math.cos(2 * math.pi * ((sum(k[j] * s[j] for j in range(4)) % P) / P)) for k in chars])
    Aeq = np.vstack([np.ones((1, len(chars))), np.array(rows)])
    beq = np.zeros(Aeq.shape[0]); beq[0] = 1.0
    cobj = np.zeros(len(chars)); cobj[0] = -N
    res = linprog(cobj, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(chars), method="highs")
    out["theta"] = {"delsarte_lp": None if not res.success else float(-res.fun), "status": str(res.message),
                    "target": TARGET, "minus_target": None if not res.success else float(-res.fun) - TARGET}
    # product 15x15 independent set in Q_H^2
    prod = [(int(a), int(b)) for a in wit for b in wit]
    pconf = 0
    for i in range(len(prod)):
        a, b = prod[i]
        for j in range(i + 1, len(prod)):
            c, d = prod[j]
            if (a == c or A0[a, c]) and (b == d or A0[b, d]) and not (a == c and b == d):
                pconf += 1
    out["product_225"] = {"size": len(prod), "conflicts": pconf, "zero_conflicts": pconf == 0,
                          "note": "S x S product in Q_H boxtimes Q_H; independent since S independent."}
    # coset lift structure
    hits = [tuple((c * x) % P for x in H) for c in range(1, P)]
    HcapD = [v for v in hits if v in D4]
    out["lift_11025"] = {"order_H": 7, "H_cap_D4_nonzero": len(HcapD), "preimage_size": 49 * 225,
                         "zero_conflict_proof": "If two preimage words adjacent in C7^8, images in Q_H^2 are adjacent or equal; product SxS independent => equal images; then each block coordinate difference in H∩D4={0} implies same word. Hence all 11025 preimages independent."}
    # inspect Phase14 worker outputs
    out["worker_scan"] = {}
    if os.path.isdir(P14):
        for rel in sorted(os.listdir(P14)):
            if rel == "w5_phase14_audit":
                continue
            for root, dirs, files in os.walk(os.path.join(P14, rel)):
                for f in files:
                    if f.endswith(".json") and "outputs" in root:
                        out["worker_scan"][rel + "/" + f] = os.path.relpath(os.path.join(root, f), P14)
    w4p = os.path.join(P14, "w4_upper_bounds", "outputs", "01_theta_prime.json")
    if os.path.exists(w4p):
        w4 = json.load(open(w4p))
        out["checks"]["w4_theta_prime"] = {"reported": w4, "bug": "reports degree80 but S_size81 and spectrum_max81; theta_prime_LP=6797.59 is erroneous/inconsistent (should S_size=degree=80; Phase12 Pod V already rejected such huge theta' values)."}
        out["discrepancies"].append("w4 01_theta_prime.json inconsistent: degree80 vs S_size81/spectrum_max81, theta_prime=6797.59 erroneous; should not be used.")
    out["checks"]["row_fibre_upper_bounds"] = "No w1/w4 row-fibre LP/MILP output files present at audit time (only w4 buggy theta_prime and w2 search script). Not audited; no upper <225/<=225 claimed. theta(Q_H^2)=theta^2=299.548 gives alpha(Q_H^2)<=299 only."
    # alpha exact citation from Phase12 verification
    out["alpha_exact_citation"] = "Phase12 PHASE12_VERIFICATION.md: (1,1,2,3) exact alpha=15 via w3 HiGHS MILP kOptimal15 78.3s explicit15; w5 witness15 zero conflicts."
    out["pass"] = bool(len(conflicts) == 0 and pconf == 0 and out["provided_adjacency"]["symmetric"] and out["theta"]["delsarte_lp"] is not None and abs(out["theta"]["delsarte_lp"] - TARGET) < 1e-8)
    with open(os.path.join(OUT_ROOT, "verify_phase14_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78); print("w5 Phase-14 audit")
    print("reconstruction", out["reconstruction"], "provided", out["provided_adjacency"])
    print("spec char diff", out["spectrum_character_vs_provided"], "inertia", out["inertia"])
    print("alpha witness", out["alpha15_witness"])
    print("theta", out["theta"], "product", out["product_225"])
    print("lift", out["lift_11025"])
    print("w4 bug", out["checks"].get("w4_theta_prime", {}).get("bug"))
    print("workers", out["worker_scan"])
    print("PASS" if out["pass"] else "FAIL", "discrepancies", out["discrepancies"])
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

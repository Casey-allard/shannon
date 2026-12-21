#!/usr/bin/env python3
"""w5 Phase-24 corrected P2 face/values audit and worker scan."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", "..")); CAMP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P = 7; U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1); M2 = TH ** (-2); C0 = 0.40488174868787347; LN = math.log(1 / U1)
M7 = np.zeros((7, 7))
for i in range(7):
    M7[i, i] = 1.0; M7[i, (i + 1) % 7] = U1; M7[i, (i - 1) % 7] = U1
A1 = np.zeros((7, 7))
for i in range(7):
    A1[i, (i + 1) % 7] = 1.0; A1[i, (i - 1) % 7] = 1.0
W = np.kron(M7, M7); Aind = np.kron(A1, np.ones((7, 7))) + np.kron(np.ones((7, 7)), A1)
W2 = W * W
# old w2: A1_old=M7-I = U1*A1; T had U1*lack factor
A1_old = M7 - np.eye(7)
Aold = np.kron(A1_old, np.ones((7, 7))) + np.kron(np.ones((7, 7)), A1_old)
print('Aold-vs-U1*Aind on W support maxdiff', np.max(np.abs((W > 0) * (Aold - U1 * Aind))))


def evalpoint(p, name):
    p = np.asarray(p, float); m = float(p @ W @ p)
    C = float(np.sum((p ** 2) * (W2 @ p))) / (m * m)
    Ea = float(p @ (W * Aind) @ p) / m
    T = Ea * LN
    Told = float(p @ (W * Aold) @ p) / m * LN
    R = -math.log(C) - T
    Q = 1 - math.log(C0) - C / C0 - T
    Qold = 1 - math.log(C0) - C / C0 - Told
    return {"name": name, "sum_p": float(p.sum()), "min_p": float(p.min()), "support": int((p > 1e-10).sum()),
            "m": m, "Wp_residual": float(np.max(np.abs(W @ p - M2))), "C_full": C, "Ea": Ea,
            "target": T, "target_over_old": T / Told if abs(Told) > 0 else None,
            "R_full": R, "Q_C0": Q, "old_w2_target_U1_formula": Told, "old_w2_Q": Qold}


def main():
    out = {"u1": U1, "theta": TH, "C0": C0, "ln1u": LN, "cases": {}, "old_w2_diagnosis": {}, "discrepancies": []}
    # load points
    n2p = os.path.join(CAMP, "runs", "phase6", "pod_e_entropy", "members", "c7-e-w1", "outputs", "n2_minimizers.json")
    if not os.path.exists(n2p):
        n2p = os.path.join(CAMP, "runs", "phase0", "pod_e_entropy", "members", "c7-e-w1", "outputs", "n2_minimizers.json")
    ds = json.load(open(n2p)); p2 = np.array(ds[0]["p"], float); p2 = np.maximum(p2, 0); p2 /= p2.sum()
    den = 5 - U1 - U1 * U1; a = 1 / den; b = (1 - U1) / den; c = (1 + U1 - U1 * U1) / den
    p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
    p1sq = np.kron(p1, p1)
    uniform = np.ones(49) / 49
    vp = os.path.join(CAMP, "runs", "phase23", "pod_s_spectral", "w5_phase23_audit", "outputs", "w4_min_vertex_p.npy")
    w4v = np.load(vp).astype(float) if os.path.exists(vp) else None
    pts = [("p2", p2), ("p1sq", p1sq), ("uniform", uniform)]
    if w4v is not None:
        pts.append(("w4_vertex", w4v))
    for nm, p in pts:
        out["cases"][nm] = evalpoint(p, nm)
    out["old_w2_diagnosis"] = {
        "A1_old": "M7-I equals U1*A1_indicator on entries (diag0, neighbors U1); not 0/1 adjacency indicator",
        "consequence": "on W-support Aold=U1*Aind, so old target=U1*correct target; missing factor 1/U1 in target; Qold=Qcorrect+(1-U1)*Tcorrect",
        "checked_values": {nm: {"correct_target": r["target"], "old_target": r["old_w2_target_U1_formula"], "ratio": r["target_over_old"], "Q_correct": r["Q_C0"], "Q_old": r["old_w2_Q"]} for nm, r in out["cases"].items()},
    }
    # old w2 artifacts inspect
    oldA = os.path.join(POD, "..", "phase23", "pod_s_spectral", "w2_p2_sos_sdp", "outputs", "A_sos.npz")
    oldL = os.path.join(POD, "..", "phase23", "pod_s_spectral", "w2_p2_sos_sdp", "outputs", "Lcoeff.npy")
    out["old_w2_artifacts"] = {}
    if os.path.exists(oldA):
        z = np.load(oldA, allow_pickle=True); out["old_w2_artifacts"]["A_sos_shape"] = z["shape"].tolist(); out["old_w2_artifacts"]["A_sos_nnz"] = len(z["data"])
    if os.path.exists(oldL):
        L = np.load(oldL); out["old_w2_artifacts"]["Lcoeff_shape"] = list(L.shape); out["old_w2_artifacts"]["Lcoeff_finite"] = bool(np.all(np.isfinite(L)))
    # scan Phase24 files
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase24_audit": continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs:
                p = os.path.join(root, f)
                if p.endswith((".json", ".npy", ".npz", ".csv", ".md")):
                    files.append(os.path.relpath(p, POD))
    out["phase24_files"] = sorted(files)
    out["expected_check"] = {
        "p2_expected": 0.16168445631165038, "p1sq_expected": 0.3843055793623403,
        "uniform_expected": 0.9591810653234493, "w4_expected": 0.15999667835387377,
        "max_abs_diff": max(abs(out["cases"][k]["Q_C0"] - v) for k, v in [("p2", 0.16168445631165038), ("p1sq", 0.3843055793623403), ("uniform", 0.9591810653234493)] + ([("w4_vertex", 0.15999667835387377)] if w4v is not None else [])),
    }
    out["pass"] = out["expected_check"]["max_abs_diff"] < 1e-9
    with open(os.path.join(OUT_ROOT, "phase24_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=1)[:3500]); return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

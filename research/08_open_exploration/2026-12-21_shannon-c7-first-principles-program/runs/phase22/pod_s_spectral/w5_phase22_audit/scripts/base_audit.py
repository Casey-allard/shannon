#!/usr/bin/env python3
"""w5 Phase-22 base-min Q_C0* audit (H, p_outer), and scan for Phase22 worker candidates."""
import json, math, os, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1)
C0 = 0.4048817698891116
P18 = os.path.join(CAMPAIGN, "runs", "phase18", "pod_s_spectral", "w5_phase18_audit", "outputs", "rj_audit.json")
P19 = os.path.join(CAMPAIGN, "runs", "phase19", "pod_s_spectral")


def Q(C, T, c0=C0):
    return 1 - math.log(c0) - C / c0 - T


def main():
    p18 = json.load(open(P18))["cases"]
    H = p18["H_n3"]
    w4 = json.load(open(os.path.join(P19, "w4_tangent_theory", "outputs", "01_C0_tangent.json")))
    po = w4["points"]["p_outer_n6"]
    out = {"u1": U1, "theta": TH, "C0star": C0, "base": {}, "discrepancies": []}
    # H direct support/fourier checks
    Hset = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0]
    out["base"]["H"] = {"support": len(Hset), "p_uniform": 1 / 49,
                        "C_full": H["C_full"], "target": H["target"], "R_full": H["R_full"],
                        "Q_C0star": Q(H["C_full"], H["target"]),
                        "Ea": H["n"] * H["Lambda"], "target_identity_residual": H["target"] - H["n"] * H["Lambda"] * math.log(1 / U1),
                        "expected_Q": 0.002224761133483577}
    # p_outer structural checks: K=(1,2,3,1,2,3), H6=Kperp, all nonzero multiples hit {3,4}
    K = (1, 2, 3, 1, 2, 3)
    hits = []
    for c in range(1, 7):
        cw = tuple((c * x) % 7 for x in K)
        hits.append({"c": c, "codeword": cw, "hits_3_or_4": any(v in (3, 4) for v in cw)})
    H6size = 7 ** 5
    Cpo, Tpo, Rpo = po["C"], po["T"], po["Rfull"]
    out["base"]["p_outer_structural"] = {
        "K": K, "H6_size": H6size, "all_nonzero_multiples_hit_3_or_4": all(h["hits_3_or_4"] for h in hits), "hits": hits,
        "C_full_w4_recorded": Cpo, "target_w4_recorded": Tpo, "R_full_w4_recorded": Rpo,
        "Q_C0star": Q(Cpo, Tpo), "expected_Q": 0.002224761133746256,
        "note": "p_outer uniform on H6 in P6 (support16807); C_full/target values read from w4_tangent_theory; structural K-hit proves W6p=theta^-6 1; not independently recomputed C_full here.",
    }
    # scan Phase22 worker files
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase22_audit":
            continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs:
                p = os.path.join(root, f)
                if any(p.endswith(ext) for ext in (".json", ".npy", ".npz", ".csv")):
                    files.append(os.path.relpath(p, POD))
    out["phase22_worker_files"] = sorted(files)
    out["checks"] = {"base_min_match": abs(Q(H["C_full"], H["target"]) - 0.002224761133483577) < 1e-12,
                     "p_outer_Q_match": abs(Q(Cpo, Tpo) - 0.002224761133746256) < 1e-9,
                     "no_worker_candidates_present": len(files) == 0}
    out["pass"] = out["checks"]["base_min_match"] and out["checks"]["p_outer_Q_match"]
    with open(os.path.join(OUT_ROOT, "base_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("H", out["base"]["H"]); print("p_outer", out["base"]["p_outer_structural"])
    print("worker files", files, "PASS", out["pass"])
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

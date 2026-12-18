"""d4: weighted Lovasz theta of the pentagons that sit inside H6[w] by cohomomorphism.

Merging N into A and D:  C5[359, 19+s, 8, 8, 26+322-s] <= H6[w] for every 0 <= s <= 322
(A'-copies and D'-copies are non-adjacent pentagon vertices; their images N/A/D are pairwise non-adjacent
in H6).  Hence Theta_w(H6) >= Theta_w(C5[359,19+s,8,8,348-s]) for every s, and any proof that
Theta_w(H6) <= 367.549380 must prove Theta_w(P) < vartheta_w(P) for every such pentagon P with
vartheta_w(P) > 367.549380.   Also R-analogue with (327,26,8,8,19)+290 and threshold 335.549380.
Weighted theta:  max sum_ij sqrt(w_i w_j) X_ij,  tr X = 1, X_ij = 0 on edges, X psd.
"""
import json, sys
import numpy as np
import cvxpy as cp

PENT = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]


def theta_w(w, edges, solver):
    n = len(w); s = np.sqrt(np.array(w, float))
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[a, b] == 0 for a, b in edges]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(s, s), X))), cons)
    pr.solve(solver=solver)
    return pr.value, X.value


def main():
    out = {}
    for label, (B, A0, V, H, D0, Nn, thr) in {
        "H6": (359, 19, 8, 8, 26, 322, 367.549380),
        "R": (327, 26, 8, 8, 19, 290, 335.549380),
    }.items():
        full = [B, A0, V, H, D0, Nn]
        tfull = theta_w(full, PENT + [(0, 5)], cp.CLARABEL)[0]
        tcore = theta_w([B - Nn, A0, V, H, D0], PENT, cp.CLARABEL)[0]
        print(f"{label}: theta_w = {tfull:.7f}  (= {Nn} + theta_w(core) = {Nn + tcore:.7f}); threshold {thr}")
        best = (-1, None)
        rows = []
        for s in list(range(0, Nn + 1, 7)) + [Nn]:
            w = [B, A0 + s, V, H, D0 + Nn - s]
            t1 = theta_w(w, PENT, cp.CLARABEL)[0]
            rows.append((s, t1))
            if t1 > best[0]:
                best = (t1, s)
        # refine around best
        s0 = best[1]
        for s in range(max(0, s0 - 7), min(Nn, s0 + 7) + 1):
            w = [B, A0 + s, V, H, D0 + Nn - s]
            t1 = theta_w(w, PENT, cp.CLARABEL)[0]
            if t1 > best[0]:
                best = (t1, s)
        sb = best[1]; wb = [B, A0 + sb, V, H, D0 + Nn - sb]
        t_cl = theta_w(wb, PENT, cp.CLARABEL)[0]; t_scs = theta_w(wb, PENT, cp.SCS)[0]
        ends = {s: t for s, t in rows if s in (0, Nn)}
        print(f"   merge-into-D (s=0)  C5{[B, A0, V, H, D0 + Nn]}: theta = {ends[0]:.7f}")
        print(f"   merge-into-A (s={Nn}) C5{[B, A0 + Nn, V, H, D0]}: theta = {ends[Nn]:.7f}")
        print(f"   best split s={sb}: C5{wb}: theta = {t_cl:.7f} (CLARABEL) / {t_scs:.7f} (SCS); margin over threshold = {t_cl - thr:.7f}")
        neg = [s for s, t in rows if t <= thr]
        print(f"   splits with theta <= threshold (no information): {neg[:5]}{'...' if len(neg) > 5 else ''} ({len(neg)} of {len(rows)})")
        out[label] = {"theta_full": tfull, "theta_core": tcore, "best_split": sb, "best_weights": wb,
                      "theta_best": t_cl, "theta_best_scs": t_scs, "theta_mergeD": ends[0], "theta_mergeA": ends[Nn],
                      "threshold": thr, "curve": rows}
    with open("d4_theta_merges.json", "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()

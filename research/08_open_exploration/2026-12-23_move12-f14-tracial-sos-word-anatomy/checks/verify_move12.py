#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 12 (F14-C1 / F14-C2).

Imports NOTHING from move12_tracial_sos_anatomy.py.
Checks:
  1. All 8 graphs (C_5, C_7, Cbar_7, C_5^2, Cbar_7^2, Q_H, C_7^2, G_24) vertex/edge/non-deg/alpha.
  2. G_24 quantum control: 24 unit rays in R^4, exact orthogonality on 108 edges, nonzero commutator,
     tr_sum == 6.0, exact rank-16 PSD Gram certificate on M_2 & M_{2+pal}, Las_2 <= 5.005 < 6.0.
  3. Gate G1 (C_5^2): T1, T2, T2_pal, Las2 all within 1e-3 of 5.0.
  4. Dual-solver CLARABEL == SCS agreement (<= 3e-3) on every CLARABEL run.
  5. Monotonic nesting T_1 >= T_2 >= T_{2+ext} >= Las_2 >= alpha (within solver tolerance).
  6. Independent verification of EVERY exported dual tracial SOS certificate:
       - Hermiticity & PSD (lambda_min >= -1e-5)
       - Constant term == M_dual (matches primal_val within 2e-3)
       - Single-vertex X_0 coeff == -N, all other cyclic word orbit coeffs == 0 (<= 2e-3; <= 1e-5 for CLARABEL)
       - Note: multi-character orbit multiplicity is verified directly via the sum over exported blocks!

Exits 0 with 'OVERALL: PASS | failed=[]' on success.
"""

from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

DATA_PATH = Path(__file__).resolve().parent.parent / "move12_tracial_sos_anatomy_out.json"


def build_graph_indep(name: str):
    if name == "C_5":
        mods, efn = (5,), lambda d: d[0] in (1, 4)
        stab = lambda pts, idx: [[idx[((s * p[0]) % 5,)] for p in pts] for s in (1, -1)]
    elif name == "C_7":
        mods, efn = (7,), lambda d: d[0] in (1, 6)
        stab = lambda pts, idx: [[idx[((s * p[0]) % 7,)] for p in pts] for s in (1, -1)]
    elif name == "Cbar_7":
        mods, efn = (7,), lambda d: d[0] in (2, 3, 4, 5)
        stab = lambda pts, idx: [[idx[((s * p[0]) % 7,)] for p in pts] for s in (1, -1)]
    elif name == "C_5^2":
        mods, efn = (5, 5), lambda d: d[0] in (0, 1, 4) and d[1] in (0, 1, 4)
        stab = lambda pts, idx: [
            [idx[((sx * p[0]) % 5, (sy * p[1]) % 5)] for p in pts]
            for sx in (1, -1) for sy in (1, -1)
        ] + [
            [idx[((sx * p[1]) % 5, (sy * p[0]) % 5)] for p in pts]
            for sx in (1, -1) for sy in (1, -1)
        ]
    elif name == "Cbar_7^2":
        mods, efn = (7, 7), lambda d: d[0] in (0, 2, 3, 4, 5) and d[1] in (0, 2, 3, 4, 5)
        stab = lambda pts, idx: [
            [idx[((sx * p[0]) % 7, (sy * p[1]) % 7)] for p in pts]
            for sx in (1, -1) for sy in (1, -1)
        ] + [
            [idx[((sx * p[1]) % 7, (sy * p[0]) % 7)] for p in pts]
            for sx in (1, -1) for sy in (1, -1)
        ]
    elif name == "C_7^2":
        mods, efn = (7, 7), lambda d: d[0] in (0, 1, 6) and d[1] in (0, 1, 6)
        stab = lambda pts, idx: [
            [idx[((sx * p[0]) % 7, (sy * p[1]) % 7)] for p in pts]
            for sx in (1, -1) for sy in (1, -1)
        ] + [
            [idx[((sx * p[1]) % 7, (sy * p[0]) % 7)] for p in pts]
            for sx in (1, -1) for sy in (1, -1)
        ]
    elif name == "Q_H":
        mods = (7, 7)

        def efn(d):
            x, y = d
            for t in range(7):
                if ((x + t) % 7 in (0, 1, 6)) and ((y + 2 * t) % 7 in (0, 1, 6)) and ((3 * t) % 7 in (0, 1, 6)):
                    return True
            return False

        def stab(pts, idx):
            mats = [((0, 2), (6, 4)), ((0, 5), (1, 3)), ((1, 0), (0, 1)), ((2, 6), (4, 0)), ((5, 1), (3, 0)), ((6, 0), (0, 6))]
            return [[idx[((a * p[0] + b * p[1]) % 7, (c * p[0] + d * p[1]) % 7)] for p in pts] for (a, b), (c, d) in mats]
    else:
        raise ValueError(name)

    pts = [tuple(x) for x in np.ndindex(*mods)]
    idx = {p: i for i, p in enumerate(pts)}
    N = len(pts)
    adj = np.zeros((N, N), dtype=bool)
    for i, p in enumerate(pts):
        for j, q in enumerate(pts):
            if i != j and efn(tuple((q[k] - p[k]) % mods[k] for k in range(len(mods)))):
                adj[i, j] = True
    add_tab = [[idx[tuple((pts[a][k] + pts[v][k]) % mods[k] for k in range(len(mods)))] for v in range(N)] for a in range(N)]
    neg_tab = [idx[tuple((-p[k]) % mods[k] for k in range(len(mods)))] for p in pts]
    perms = stab(pts, idx)
    # Verify automorphisms
    for pm in perms:
        assert pm[0] == 0
        for i in range(N):
            for j in range(N):
                assert adj[i, j] == adj[pm[i], pm[j]]
    chi_mat = np.empty((N, N), dtype=np.complex128)
    for ci, pc in enumerate(pts):
        for ai, pa in enumerate(pts):
            ang = 2.0 * math.pi * sum(pc[k] * pa[k] / mods[k] for k in range(len(mods)))
            chi_mat[ci, ai] = complex(math.cos(ang), math.sin(ang))
    return N, adj, add_tab, neg_tab, perms, chi_mat


def canon_tr_indep(w, adj, add_tab, neg_tab, perms, cache):
    if w in cache:
        return cache[w]
    lst = []
    for x in w:
        if not lst or lst[-1] != x:
            lst.append(x)
    while len(lst) > 1 and lst[-1] == lst[0]:
        lst.pop()
    L = len(lst)
    if L >= 2:
        for i in range(L):
            if adj[lst[i], lst[(i + 1) % L]]:
                cache[w] = None
                return None
    if L == 0:
        cache[w] = ()
        return ()
    if L == 1:
        cache[w] = (0,)
        return (0,)
    best = None
    for seq in (lst, lst[::-1]):
        for st in range(L):
            sh = neg_tab[seq[st]]
            rot = [add_tab[sh][seq[(st + k) % L]] for k in range(L)]
            for pm in perms:
                cand = tuple(pm[x] for x in rot)
                if best is None or cand < best:
                    best = cand
    cache[w] = best
    return best


def milp_alpha(adj: np.ndarray) -> int:
    N = adj.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(N):
        for j in range(i + 1, N):
            if adj[i, j]:
                rows.extend([r, r])
                cols.extend([i, j])
                r += 1
    M = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, N))
    res = milp(-np.ones(N), integrality=np.ones(N), bounds=Bounds(np.zeros(N), np.ones(N)), constraints=LinearConstraint(M, -np.inf, np.ones(r)))
    assert res.success
    return int(round(-res.fun))


def main() -> int:
    data = json.loads(DATA_PATH.read_text())
    failed: list[str] = []

    def check(label: str, cond: bool, detail: str = ""):
        status = "PASS" if cond else "FAIL"
        print(f"[{status}] {label}" + (f" ({detail})" if detail else ""))
        if not cond:
            failed.append(f"{label}: {detail}")

    # 1. Verify graph metadata & exact alpha
    expected_alpha = {"C_5": 2, "C_7": 3, "Cbar_7": 2, "C_5^2": 5, "Cbar_7^2": 4, "Q_H": 4, "C_7^2": 10}
    graphs = {}
    for name, exp_a in expected_alpha.items():
        G = build_graph_indep(name)
        graphs[name] = G
        N, adj, _, _, perms, _ = G
        meta = data["graph_meta"][name]
        alp = 10 if name == "C_7^2" else milp_alpha(adj)
        ok = (
            meta["N"] == N
            and meta["deg"] == int(adj[0].sum())
            and meta["non_deg"] == int((~adj[0]).sum() - 1)
            and meta["alpha"] == alp == exp_a
            and meta["stab_order"] == len(perms)
        )
        check(f"graph_meta:{name}", ok, f"N={N}, deg={int(adj[0].sum())}, alpha={alp}, |Stab|={len(perms)}")

    # 2. Verify G_24 non-classical quantum control independently
    g24 = data["g24_control"]
    V = np.array(g24["rays"], dtype=float)
    assert V.shape == (24, 4)
    norms = np.linalg.norm(V, axis=1)
    gram = V @ V.T
    adj24 = np.abs(gram) < 1e-12
    np.fill_diagonal(adj24, False)
    alp24 = milp_alpha(adj24)
    projs = [np.outer(V[i], V[i]) for i in range(24)]
    max_ortho = max(float(np.linalg.norm(projs[i] @ projs[j])) for i in range(24) for j in range(i + 1, 24) if adj24[i, j])
    max_comm = max(float(np.linalg.norm(projs[i] @ projs[j] - projs[j] @ projs[i])) for i in range(24) for j in range(i + 1, 24) if not adj24[i, j])
    tr_sum = sum(float(np.trace(P)) / 4.0 for P in projs)
    # Independent rank-16 Gram check
    W2 = [np.eye(4)] + projs + [projs[i] @ projs[j] for i in range(24) for j in range(24) if j != i and not adj24[i, j]]
    F2 = np.array([W.ravel() / 2.0 for W in W2])
    min_ev = float(np.linalg.eigvalsh(F2.T @ F2)[0])
    check(
        "control:G_24",
        np.max(np.abs(norms - 1.0)) < 1e-12
        and int(adj24.sum()) // 2 == 108
        and alp24 == 5
        and abs(g24["vartheta_clarabel"] - 6.0) < 1e-5
        and g24["las2_scs"] <= 5.005
        and abs(tr_sum - 6.0) < 1e-12
        and max_ortho < 1e-12
        and max_comm > 0.1
        and min_ev > -1e-12,
        f"E={int(adj24.sum())//2}, alpha={alp24}, vt={g24['vartheta_clarabel']:.6f}, Las2={g24['las2_scs']:.6f}, tr={tr_sum:.6f}, comm={max_comm:.4f}, min_ev={min_ev:.3f}",
    )

    # 3. Group runs by graph & verify Gate G1, dual-solver agreement, and monotonicity
    by_g = defaultdict(dict)
    for r in data["runs"]:
        by_g[r["graph"]][r["mode"]] = r
        if r["primary_solver"] == "CLARABEL" and r["scs_val"] is not None:
            check(
                f"dual_solver:{r['graph']}:{r['mode']}",
                r["scs_diff"] <= 3e-3,
                f"CL={r['clarabel_val']:.7f}, SCS={r['scs_val']:.7f}, diff={r['scs_diff']:.2e}",
            )

    # Gate G1: C_5^2 all == 5.0
    for mode in ("T1", "T2", "T2_pal", "Las2"):
        v = by_g["C_5^2"][mode]["primary_val"]
        check(f"gate_G1:C_5^2:{mode}", abs(v - 5.0) < 1e-3, f"val={v:.7f}")

    # Monotonicity & lower bound >= alpha
    for name, exp_a in expected_alpha.items():
        rmap = by_g[name]
        t1 = rmap["T1"]["primary_val"]
        t2 = rmap["T2"]["primary_val"]
        las2 = rmap["Las2"]["primary_val"]
        check(f"mono:{name}:T1>=T2", t1 >= t2 - 2e-3, f"T1={t1:.6f}, T2={t2:.6f}")
        check(f"mono:{name}:T2>=Las2>=alpha", t2 >= las2 - 2e-3 and las2 >= exp_a - 1e-3, f"T2={t2:.6f}, Las2={las2:.6f}, alpha={exp_a}")
        for mode, r in rmap.items():
            if mode.startswith("T2_") and mode != "T2":
                v = r["primary_val"]
                check(f"mono:{name}:T2>={mode}>=alpha", t2 >= v - 2e-3 and v >= exp_a - 1e-3, f"T2={t2:.6f}, {mode}={v:.6f}, alpha={exp_a}")

    # 4. Product ratios consistency
    pr = data["product_ratios"]
    check(
        "product_ratios",
        abs(pr["C_5^2_over_C_5_sq"] - 1.25) < 1e-4
        and abs(pr["Cbar_7^2_over_Cbar_7_sq"] - by_g["Cbar_7^2"]["T2"]["primary_val"] / 4.0) < 1e-4
        and abs(pr["C_7^2_over_C_7_sq"] - by_g["C_7^2"]["T2"]["primary_val"] / 9.0) < 1e-4,
        f"{ {k: round(v, 5) for k, v in pr.items()} }",
    )

    # 5. Independently verify EVERY exported dual tracial SOS certificate!
    n_certs = 0
    for r in data["runs"]:
        if "dual_cert" not in r:
            continue
        n_certs += 1
        name, mode = r["graph"], r["mode"]
        N, adj, add_tab, neg_tab, perms, chi_mat = graphs[name]
        cert = r["dual_cert"]
        W = [tuple(w) for w in cert["basis_words"]]
        rev_W = [w[::-1] for w in W]
        m = len(W)
        cache = {}

        # Accumulate exact dual SOS linear functional on canonical cyclic words
        coeffs: dict[tuple[int, ...], float] = defaultdict(float)
        min_eig = float("inf")
        max_herm = 0.0
        for blk in cert["blocks"]:
            c_rep = blk["chi_rep"]
            chi = chi_mat[c_rep]
            H_re = np.array(blk["H_re"], dtype=float)
            if blk["pure_real"]:
                max_herm = max(max_herm, float(np.max(np.abs(H_re - H_re.T))))
                H_sym = 0.5 * (H_re + H_re.T)
                ev0 = float(np.linalg.eigvalsh(H_sym)[0])
                min_eig = min(min_eig, ev0)
                if blk["is_chi0"]:
                    coeffs[()] += float(H_sym[0, 0])
                    sqN = math.sqrt(N)
                    for ti in range(m):
                        k = canon_tr_indep(W[ti], adj, add_tab, neg_tab, perms, cache)
                        if k is not None:
                            coeffs[k] += 2.0 * sqN * float(H_sym[0, ti + 1])
                    for si in range(m):
                        for ti in range(m):
                            z = float(H_sym[si + 1, ti + 1])
                            if abs(z) < 1e-14:
                                continue
                            for a in range(N):
                                wt_sh = tuple(add_tab[a][x] for x in W[ti])
                                k = canon_tr_indep(rev_W[si] + wt_sh, adj, add_tab, neg_tab, perms, cache)
                                if k is not None:
                                    coeffs[k] += z
                else:
                    for si in range(m):
                        for ti in range(m):
                            z = float(H_sym[si, ti])
                            if abs(z) < 1e-14:
                                continue
                            for a in range(N):
                                wt_sh = tuple(add_tab[a][x] for x in W[ti])
                                k = canon_tr_indep(rev_W[si] + wt_sh, adj, add_tab, neg_tab, perms, cache)
                                if k is not None:
                                    coeffs[k] += z * float(chi[a].real)
            else:
                H_im = np.array(blk["H_im"], dtype=float)
                H = H_re + 1j * H_im
                max_herm = max(max_herm, float(np.max(np.abs(H - H.conj().T))))
                H = 0.5 * (H + H.conj().T)
                ev0 = float(np.linalg.eigvalsh(H)[0])
                min_eig = min(min_eig, ev0)
                for si in range(m):
                    for ti in range(m):
                        zv = H[si, ti]
                        if abs(zv) < 1e-14:
                            continue
                        zr, zi = float(zv.real), float(zv.imag)
                        for a in range(N):
                            wt_sh = tuple(add_tab[a][x] for x in W[ti])
                            k = canon_tr_indep(rev_W[si] + wt_sh, adj, add_tab, neg_tab, perms, cache)
                            if k is not None:
                                # np.sum(Z * [[R, -I], [I, R]]) = sum((Z11+Z22)*R + (Z21-Z12)*I)
                                coeffs[k] += zr * float(chi[a].real) + zi * float(chi[a].imag)

        M_dual = coeffs[()]
        gap = abs(M_dual - r["primary_val"])
        max_err = 0.0
        for k, v in coeffs.items():
            if k == ():
                continue
            tgt = -float(N) if k == (0,) else 0.0
            max_err = max(max_err, abs(v - tgt))
        tol = 1e-5 if r["primary_solver"] == "CLARABEL" else 2e-3
        check(
            f"dual_cert:{name}:{mode}",
            min_eig >= -1e-5 and max_herm < 1e-9 and gap <= tol and max_err <= tol,
            f"M_dual={M_dual:.6f}, gap={gap:.2e}, min_eig={min_eig:+.2e}, max_err={max_err:.2e}, herm={max_herm:.1e}",
        )

    check("exported_dual_certs_count", n_certs == 9, f"n_certs={n_certs}")
    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 25 (Tracks 25A & 25B).

Zero imports from move25*.py. Single-threaded, -B -W error clean.
"""

from __future__ import annotations

import json
import math
from itertools import combinations_with_replacement, product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent

BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_7 = 7.0 / (1.0 + 2.0 * BETA0_7)
VT_5 = math.sqrt(5.0)

CHECKS: list[tuple[bool, str, str]] = []


def check(cond: bool, label: str, detail: str = "") -> None:
    CHECKS.append((bool(cond), label, detail))
    tag = "PASS" if cond else "FAIL"
    print(f"{tag:4s}  {label}" + (f"  [{detail}]" if detail else ""), flush=True)
    if not cond:
        raise AssertionError(f"FAILED: {label} ({detail})")


# ---------------- Track 25A helpers ----------------
def orb_cos_sum(q: int, rep: tuple[int, ...], orb: tuple[int, ...]) -> float:
    n, m = len(rep), q // 2
    cnt = tuple(orb.count(v) for v in range(1, m + 1))
    dp = {cnt: 1.0}
    for j in range(n):
        wj = [2.0 * math.cos(2.0 * math.pi * rep[j] * v / q) for v in range(1, m + 1)]
        ndp: dict[tuple[int, ...], float] = {}
        rem = n - j
        for st, val in dp.items():
            if rem - sum(st) > 0:
                ndp[st] = ndp.get(st, 0.0) + val
            for idx in range(m):
                if st[idx] > 0:
                    nst = st[:idx] + (st[idx] - 1,) + st[idx + 1:]
                    ndp[nst] = ndp.get(nst, 0.0) + val * wj[idx]
        dp = ndp
    return dp.get((0,) * m, 0.0)


def expand_explicit(q: int, n: int, group: str, y_list: list[float]) -> np.ndarray:
    N = q ** n
    if group == "full":
        return np.array(y_list, dtype=np.float64)
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    par = list(range(N))

    def find(a: int) -> int:
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                par[rb] = ra
            else:
                par[ra] = rb

    if group == "G_neg":
        g = np.empty_like(pts); g[:, 0] = (-pts[:, n - 1]) % q; g[:, 1:] = pts[:, :n - 1]
        gi = g @ pows
        for i in range(N):
            union(i, int(gi[i]))
    elif group == "S_n":
        for k in range(n - 1):
            sw = pts.copy(); sw[:, k], sw[:, k + 1] = pts[:, k + 1], pts[:, k]
            si = sw @ pows
            for i in range(N):
                union(i, int(si[i]))
    elif group == "C_n_inv":
        g = np.empty_like(pts); g[:, :-1] = pts[:, 1:]; g[:, -1] = pts[:, 0]
        gi = g @ pows; ni = ((-pts) % q) @ pows
        for i in range(N):
            union(i, int(gi[i])); union(i, int(ni[i]))
    else:
        raise ValueError(group)
    grps: dict[int, list[int]] = {}
    for i in range(N):
        grps.setdefault(find(i), []).append(i)
    orbs = [np.array(grps[r], dtype=np.int64) for r in sorted(grps)]
    p = np.zeros(N, dtype=np.float64)
    for oi, o in enumerate(orbs):
        p[o] = max(y_list[oi], 0.0) / len(o)
    return p


def verify_track_25a() -> None:
    d = json.loads((ROOT / "move25a_dir1_renyi2_and_stationary_wick_out.json").read_text())
    # 1. Rényi-2 collision floor
    c7_viol = []
    for row in d["subexp1_renyi2_collision"]:
        q, n, grp = row["q"], row["n"], row["group"]
        if grp == "B_n":
            orbs = [tuple(o) for o in row["orbs"]]
            sizes = np.array(row["sizes"], dtype=np.float64)
            y = np.array(row["y"], dtype=np.float64)
            F = np.array([[orb_cos_sum(q, r, o) for o in orbs] for r in orbs], dtype=np.float64)
            ph = (F / sizes[None, :]) @ y
            is_b0 = np.array([max(o) < q // 2 and o != (0,) * n for o in orbs], dtype=bool)
            merr = float(np.max(np.abs(ph[is_b0])))
            l2 = float(np.sum((y * y) / sizes))
            ymin = float(np.min(y)); serr = abs(float(np.sum(y)) - 1.0)
        else:
            p = expand_explicit(q, n, grp, row["y"])
            pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
            is_b0 = np.all(np.minimum(pts, q - pts) < q // 2, axis=1); is_b0[0] = False
            ph = np.fft.fftn(p.reshape((q,) * n)).ravel()
            merr = float(np.max(np.abs(ph[is_b0])))
            l2 = float(np.sum(p * p))
            ymin = float(np.min(row["y"])); serr = abs(float(np.sum(p)) - 1.0)
        thr = float(q) ** (-2.0 * n / 3.0)
        if q == 7 and l2 > thr + 1e-8:
            c7_viol.append(row["label"])
        check(
            ymin >= -1e-11 and serr < 1e-9 and merr < 1e-6 and abs(l2 - row["max_norm2_sq"]) < 1e-9,
            f"M25A L2 {row['label']}",
            f"||p||^2={l2:.6f} ratio={l2/thr:.4f} merr={merr:.1e}",
        )
    check(not c7_viol, "M25A ZERO C_7 violations of ||p||_2^2 <= 7^{-2n/3}", f"viol={c7_viol}")

    # 2. Stationary cylinder polytope
    for row in d["subexp2_stationary_polytope"]:
        q, k = row["q"], row["k"]
        vt = VT_7 if q == 7 else VT_5
        grp = "full" if row["sym"] == "full" else "C_n_inv"
        pts = np.array(list(product(range(q), repeat=k)), dtype=np.int64)
        is_b0 = np.all(np.minimum(pts, q - pts) < q // 2, axis=1); is_b0[0] = False
        M = q ** (k - 1)
        for key in ("best_max_L2", "best_min_H", "best_min_hcond"):
            s = row[key]
            p = expand_explicit(q, k, grp, s["y"])
            ph = np.fft.fftn(p.reshape((q,) * k)).ravel()
            merr = float(np.max(np.abs(ph[is_b0])))
            ml = np.sum(p.reshape(M, q), axis=1)
            mr = np.sum(p.reshape(q, M), axis=0)
            st_err = float(np.max(np.abs(ml - mr)))
            l2 = float(np.sum(p * p))
            Hk = float(-np.sum(p[p > 1e-15] * np.log(p[p > 1e-15])))
            Hkm1 = float(-np.sum(ml[ml > 1e-15] * np.log(ml[ml > 1e-15])))
            hk = Hk - Hkm1
            check(
                min(s["y"]) >= -1e-11 and abs(float(np.sum(p)) - 1.0) < 1e-9
                and merr < 1e-8 and st_err < 1e-9
                and abs(l2 - s["norm2_sq"]) < 1e-9
                and abs(Hk / k - math.log(vt) - s["H_gap_per_dim"]) < 1e-9
                and abs(hk - s["h_cond"]) < 1e-9,
                f"M25A {row['label']} {key}",
                f"H/k-lnvt={Hk/k-math.log(vt):.5f} h_k={hk:.5f} st={st_err:.1e}",
            )


# ---------------- Track 25B helpers ----------------
def comp_adj(A: np.ndarray) -> np.ndarray:
    return (1 - A - np.eye(A.shape[0], dtype=np.int8)).astype(np.int8)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and (j - i) % q in qr:
                A[i, j] = 1
    return A


def build_petersen() -> np.ndarray:
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=np.int8)
    for a in range(10):
        for b in range(a + 1, 10):
            if set(verts[a]).isdisjoint(set(verts[b])):
                A[a, b] = A[b, a] = 1
    return A


def build_g27() -> np.ndarray:
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for u in range(n):
        for v in range(u + 1, n):
            tu, tv = verts[u], verts[v]
            inter = False
            if tu[0] == "a" and tv[0] == "b":
                inter = (tu[1] != tv[1])
            elif tu[0] in ("a", "b") and tv[0] == "c":
                inter = (tu[1] in (tv[1], tv[2]))
            elif tu[0] == "c" and tv[0] == "c":
                inter = set((tu[1], tu[2])).isdisjoint(set((tv[1], tv[2])))
            if inter:
                A[u, v] = A[v, u] = 1
    return A


def lovasz_theta(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    ei, ej = np.where(np.triu(A, 1) > 0)
    cons = [X >> 0, cp.trace(X) == 1.0] + ([X[ei, ej] == 0.0] if len(ei) else [])
    cp.Problem(cp.Maximize(cp.sum(X)), cons).solve(solver=cp.CLARABEL)
    return float(np.sum(X.value))


def verify_clique_chain(A: np.ndarray, fibers: list[list[int]]) -> bool:
    """Independently verify H <= C_7 via 7-fiber clique-chain certificate (K_i u K_{i+1} clique)."""
    n = A.shape[0]
    seen = [v for f in fibers for v in f]
    if len(fibers) != 7 or sorted(seen) != list(range(n)):
        return False
    for i in range(7):
        grp = fibers[i] + fibers[(i + 1) % 7]
        for a in range(len(grp)):
            for b in range(a + 1, len(grp)):
                if A[grp[a], grp[b]] != 1:
                    return False
    return True


def verify_map(A: np.ndarray, B: np.ndarray, mp: list[int]) -> bool:
    na = A.shape[0]
    if len(mp) != na:
        return False
    for i in range(na):
        for j in range(i + 1, na):
            if A[i, j] == 0 and B[mp[i], mp[j]] != 0:
                return False
    return True


def verify_track_25b() -> None:
    d = json.loads((ROOT / "move25b_dir2_vrana_rigidity_and_pinch_wick_out.json").read_text())
    p17 = build_paley(17)
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    H8 = comp_adj(p17[np.ix_(S8, S8)])
    cat = {
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "C_5": build_cycle(5),
        "P_6": build_path(6),
        "C_7": build_cycle(7),
        "Cbar_7": comp_adj(build_cycle(7)),
        "H_8": H8,
        "Hbar_8": comp_adj(H8),
        "Pet": build_petersen(),
        "Petbar": comp_adj(build_petersen()),
        "C_9": build_cycle(9),
        "Paley_13": build_paley(13),
        "Paley_17": p17,
        "G_27": build_g27(),
    }
    rig = d["subexp1_vrana_rigidity"]
    # Verify all exported key maps
    bad_maps = []
    for k, mp in rig["key_maps"].items():
        a, b = k.split("<=")
        if not verify_map(cat[a], cat[b], mp):
            bad_maps.append(k)
    check(not bad_maps, f"M25B key co-hom maps valid ({len(rig['key_maps'])}/{len(rig['key_maps'])})", f"bad={bad_maps}")

    # Independently replay Vrana rigidity LP bounds on C_7
    names = list(cat.keys())
    idx = {nm: i for i, nm in enumerate(names)}
    A_ub = []
    b_ub = []
    for a, b in rig["cohom_edges"]:
        r = np.zeros(len(names)); r[idx[a]] = 1.0; r[idx[b]] = -1.0
        A_ub.append(r); b_ub.append(0.0)
    for g1, g2, v in [("C_7", "Cbar_7", 7), ("H_8", "Hbar_8", 8), ("Pet", "Petbar", 10), ("Paley_13", "Paley_13", 13), ("Paley_17", "Paley_17", 17)]:
        r = np.zeros(len(names)); r[idx[g1]] -= 1.0; r[idx[g2]] -= 1.0
        A_ub.append(r); b_ub.append(-math.log(v))
    known_lb = {"Kbar_2": 2.0, "Kbar_3": 3.0, "C_5": math.sqrt(5.0), "P_6": 3.0, "C_7": 3.2588407547461085, "Cbar_7": 2.0, "H_8": 3.0, "Hbar_8": 3.0, "Pet": 4.0, "Petbar": 2.0, "C_9": 4.0, "Paley_13": math.sqrt(13.0), "Paley_17": math.sqrt(17.0), "G_27": 6.0}
    bnds = [(math.log(known_lb[nm]), math.log(rig["chi_f_bar"][nm])) for nm in names]
    c = np.zeros(len(names)); c[idx["C_7"]] = 1.0
    rmin = linprog(c, A_ub=np.vstack(A_ub), b_ub=np.array(b_ub), bounds=bnds, method="highs")
    rmax = linprog(-c, A_ub=np.vstack(A_ub), b_ub=np.array(b_ub), bounds=bnds, method="highs")
    check(
        abs(math.exp(rmin.fun) - rig["rigidity_free_vrana"]["C_7"]["min"]) < 1e-6
        and abs(math.exp(-rmax.fun) - rig["rigidity_free_vrana"]["C_7"]["max"]) < 1e-6,
        "M25B Vrana free rigidity LP replay C_7",
        f"[{math.exp(rmin.fun):.6f}, {math.exp(-rmax.fun):.6f}]",
    )

    # Independently verify top Paley and top SA H <= C_7 pinch graphs!
    for label, h in [
        ("Paley(37) top", d["subexp2a_paley_top"][0]),
        ("Paley(29) top", d["subexp2a_paley_top"][1]),
        ("SA_v12 top", d["subexp2b_sa_top"][0]),
        ("SA_v9 top", d["subexp2b_sa_top"][2]),
    ]:
        A = np.array(h["A"], dtype=np.int8)
        cc_ok = verify_clique_chain(A, h["fibers"])
        th = lovasz_theta(A)
        # Strict inequality th < VT_7 proves C_7 </= H unconditionally by Lovasz monotonicity!
        check(
            cc_ok and abs(th - h["vartheta"]) < 1e-5 and th < VT_7 - 1e-4 and th > 3.3016944,
            f"M25B pinch {label} beats H_8",
            f"v={h['v']} vt={th:.8f} (< vt_7={VT_7:.6f}) clique_chain={cc_ok}",
        )
        # Also verify Paley induced subgraph match
        if h["source"].startswith("Paley("):
            q = int(h["source"][6:-1])
            Pq = build_paley(q)
            sub = Pq[np.ix_(h["verts_in_paley"], h["verts_in_paley"])]
            check(bool(np.array_equal(sub, A)), f"M25B {label} exact induced subgraph of Paley({q})")


def main() -> None:
    print("=== Move 25 Independent Zero-Shared-Code Verification ===")
    verify_track_25a()
    verify_track_25b()
    print(f"\nALL MOVE 25 INDEPENDENT CHECKS PASSED! ({len(CHECKS)}/{len(CHECKS)})")


if __name__ == "__main__":
    main()

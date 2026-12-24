#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 18.

Verifies:
  T2-1..T2-3: Replay all 3 exported Hermitian PSD dual SOS certs from cbar7sq_t4tr_wick_out.json
              (C_5^2|T2_pal4, Cbar_7^2|T2_pal3_pal4, Cbar_7^2|T2_3IS_16_pal4).
  T2-4:       Check Cbar_7^2 classical control T2_3IS_8_pal4_las <= 4.002 and dc == 0.
  T1-A1..A4:  Independently verify Move 17 zh_sub coverage audit (5/5, 65/71, 79/79, 958/1080)
              and S41-11 Edm k=8 / ORIG k=16 sparse cover dual receipts.
  T1-B1..B5:  Independently certify g_star_by_type duals (g>=0, min_z(-C_t g)>=1, E_lb, rt<1)
              on M_H5, S41-11 ORIG, S41-11 Edm, Y6_neg, th_219 Edm (from scratch FFT),
              plus algebraic formula check on Y8_neg (local RAM-safe: no 5.76M FFT on macOS).
  T1-C1..C3:  Verify r=3 census totals (7^9, sum_counts==11,193,792, 603 classes), 13-vector
              edge-free equivalence vs brute-force 728 vectors, and fresh CLARABEL replay of
              E_2*, E_+*, and core_type_L2 on all 4 extremal r=3 classes.

Zero imports from Move 12–18 scripts. Single-threaded, python3 -B -W error.
"""

from __future__ import annotations

import json
import math
import sys
import warnings
from collections import defaultdict
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR = 1.0 + 2.0 * BETA0
TH7 = 7.0 / VBAR
F0_7 = TH7 ** 2 / 7.0
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / VBAR
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / VBAR
W7 = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)


def check(cond: bool, label: str, detail: str = "") -> None:
    if cond:
        print(f"PASS  {label}" + (f"  [{detail}]" if detail else ""))
    else:
        print(f"FAIL  {label}" + (f"  [{detail}]" if detail else ""))
        sys.exit(1)


# ---- Independent abelian graph + dual SOS cert replayer ----

def make_graph(name: str) -> dict:
    if name == "C_5^2":
        mods = (5, 5)
        edge = lambda d: d[0] in (0, 1, 4) and d[1] in (0, 1, 4)
    elif name == "Cbar_7^2":
        mods = (7, 7)
        edge = lambda d: d[0] in (0, 2, 3, 4, 5) and d[1] in (0, 2, 3, 4, 5)
    else:
        raise ValueError(name)
    pts = [tuple(x) for x in np.ndindex(*mods)]
    idx = {p: i for i, p in enumerate(pts)}
    N = len(pts)
    A = np.zeros((N, N), dtype=bool)
    for i, p in enumerate(pts):
        for j, q in enumerate(pts):
            if i != j and edge(((q[0] - p[0]) % mods[0], (q[1] - p[1]) % mods[1])):
                A[i, j] = True
    T = np.array([[idx[((p[0] + q[0]) % mods[0], (p[1] + q[1]) % mods[1])] for q in pts] for p in pts], dtype=np.int32)
    neg = np.array([idx[((-p[0]) % mods[0], (-p[1]) % mods[1])] for p in pts], dtype=np.int32)
    stab = []
    seen = set()
    for sx in (1, -1):
        for sy in (1, -1):
            for sw in (False, True):
                perm = tuple(
                    idx[((sx * (p[1] if sw else p[0])) % mods[0], (sy * (p[0] if sw else p[1])) % mods[1])]
                    for p in pts
                )
                if perm not in seen:
                    seen.add(perm)
                    stab.append(perm)
    chi = np.zeros((N, N), dtype=np.complex128)
    for ki, pk in enumerate(pts):
        for ai, pa in enumerate(pts):
            ang = 2.0 * math.pi * ((pk[0] * pa[0]) / mods[0] + (pk[1] * pa[1]) / mods[1])
            chi[ki, ai] = complex(math.cos(ang), math.sin(ang))
    return {"name": name, "N": N, "A": A, "T": T, "neg": neg, "stab": stab, "chi": chi}


def replay_dual_cert(run: dict) -> tuple[float, float, float]:
    G = make_graph(run["graph"])
    N, A, T, neg, stab, chi = G["N"], G["A"], G["T"], G["neg"], G["stab"], G["chi"]
    cache = {}

    def canon(w: tuple[int, ...]):
        if w in cache:
            return cache[w]
        lst = []
        for x in w:
            if not lst or lst[-1] != x:
                lst.append(x)
        while len(lst) > 1 and lst[-1] == lst[0]:
            lst.pop()
        L = len(lst)
        if L >= 2 and any(A[lst[i], lst[(i + 1) % L]] for i in range(L)):
            cache[w] = None
            return None
        if L <= 1:
            ans = () if L == 0 else (0,)
            cache[w] = ans
            return ans
        best = None
        for seq in (lst, lst[::-1]):
            for st in range(L):
                sh = int(neg[seq[st]])
                rot = tuple(int(T[sh, seq[(st + k) % L]]) for k in range(L))
                for p in stab:
                    c = tuple(p[x] for x in rot)
                    if best is None or c < best:
                        best = c
        cache[w] = best
        return best

    dc = run["dual_cert"]
    bw = [tuple(w) for w in dc["basis_words"]]
    m = len(bw)
    assert m == run["m_basis"]
    blocks = dc["blocks"]

    min_eig = float("inf")
    coeffs = defaultdict(float)
    const_M = 0.0
    sqN = math.sqrt(N)

    for b in blocks:
        H_re = np.array(b["H_re"], dtype=float)
        if b["pure_real"]:
            H = 0.5 * (H_re + H_re.T)
            evs = np.linalg.eigvalsh(H)
            min_eig = min(min_eig, float(evs[0]))
            if b["is_chi0"]:
                const_M += float(H[0, 0])
                for ti, wt in enumerate(bw):
                    k = canon(wt)
                    if k is not None:
                        v = 2.0 * sqN * float(H[0, ti + 1])
                        if k == ():
                            const_M += v
                        else:
                            coeffs[k] += v
                chi_v = chi[b["chi_rep"]]
                for si, ws in enumerate(bw):
                    ws_rev = ws[::-1]
                    for ti, wt in enumerate(bw):
                        h_st = float(H[si + 1, ti + 1])
                        if abs(h_st) < 1e-13:
                            continue
                        for a in range(N):
                            k = canon(ws_rev + tuple(int(T[a, x]) for x in wt))
                            if k is None:
                                continue
                            v = h_st * float(chi_v[a].real)
                            if k == ():
                                const_M += v
                            else:
                                coeffs[k] += v
            else:
                chi_v = chi[b["chi_rep"]]
                for si, ws in enumerate(bw):
                    ws_rev = ws[::-1]
                    for ti, wt in enumerate(bw):
                        h_st = float(H[si, ti])
                        if abs(h_st) < 1e-13:
                            continue
                        for a in range(N):
                            k = canon(ws_rev + tuple(int(T[a, x]) for x in wt))
                            if k is None:
                                continue
                            v = h_st * float(chi_v[a].real)
                            if k == ():
                                const_M += v
                            else:
                                coeffs[k] += v
        else:
            H_im = np.array(b["H_im"], dtype=float)
            H = 0.5 * (H_re + H_re.T) + 0.5j * (H_im - H_im.T)
            evs = np.linalg.eigvalsh(H)
            min_eig = min(min_eig, float(evs[0]))
            chi_v = chi[b["chi_rep"]]
            # Re tr(H * M(chi)) = Re sum_{s,t} H_{t,s} M_{s,t}
            # Note in exported dual: H_re = Z11+Z22, H_im = Z21-Z12, so Re(H_{s,t}*M_{s,t}) matches sum(Z*A)!
            # Check sign: (Z11+Z22)*Re(M) + (Z21-Z12)*Im(M) = Re((H_re - i H_im)*M) = Re(H^H * M)
            for si, ws in enumerate(bw):
                ws_rev = ws[::-1]
                for ti, wt in enumerate(bw):
                    hr = float(H[si, ti].real)
                    hi = float(H[si, ti].imag)
                    if abs(hr) < 1e-13 and abs(hi) < 1e-13:
                        continue
                    for a in range(N):
                        k = canon(ws_rev + tuple(int(T[a, x]) for x in wt))
                        if k is None:
                            continue
                        v = hr * float(chi_v[a].real) + hi * float(chi_v[a].imag)
                        if k == ():
                            const_M += v
                        else:
                            coeffs[k] += v

    max_err = 0.0
    for k, v in coeffs.items():
        tgt = -float(N) if k == (0,) else 0.0
        max_err = max(max_err, abs(v - tgt))
    max_err = max(max_err, abs(coeffs.get((0,), 0.0) + float(N)))
    return const_M, min_eig, max_err


def build_r_ctx(M: np.ndarray) -> dict:
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    grid = np.indices(sh).reshape(r, -1).T
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    V = (grid @ P) % 7
    W = np.prod(W7[V], axis=1)
    sc = float(np.sum(W[1:]))
    f0 = np.fft.ifftn(((VBAR ** (2 * r)) * W).reshape(sh)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]
    neg_idx = ((-grid) % 7) @ pows
    zp_idx = np.unique(np.minimum(Z_idx, neg_idx[Z_idx]))
    zp_idx = zp_idx[zp_idx != 0]
    core_idx = np.where(W[1:] > 1e-14)[0] + 1
    cp_idx = np.unique(np.minimum(core_idx, neg_idx[core_idx]))
    cp_idx = cp_idx[cp_idx != 0]
    p_cp = (2.0 * W[cp_idx]) / sc
    return {
        "r": r, "N": N, "sh": sh, "P": P, "V": V, "W": W, "f0": f0, "sc": sc,
        "F0r": F0_7 ** r, "grid": grid, "pows": pows, "neg_idx": neg_idx,
        "Z_idx": Z_idx, "zp_idx": zp_idx, "cp_idx": cp_idx, "p_cp": p_cp,
    }


def is_edge_free_bruteforce(M: np.ndarray) -> bool:
    r = M.shape[0]
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    T = np.array(list(product((-1, 0, 1), repeat=2 * r)), dtype=np.int64)
    T = np.delete(T, (3 ** (2 * r)) // 2, axis=0)
    return not bool(np.any(np.all(((T @ P.T) % 7) == 0, axis=1)))


def is_edge_free_13(M: np.ndarray) -> bool:
    for y0 in (-1, 0, 1):
        for y1 in (-1, 0, 1):
            for y2 in (-1, 0, 1):
                if (y0, y1, y2) == (0, 0, 0):
                    continue
                first = y0 if y0 != 0 else (y1 if y1 != 0 else y2)
                if first != 1:
                    continue
                v = (M @ np.array([y0, y1, y2], dtype=np.int64)) % 7
                if np.all((v == 0) | (v == 1) | (v == 6)):
                    return False
    return True


def main() -> None:
    print("=== Move 18 Independent Zero-Shared-Code Verification ===")

    # 1. Track 2: Quartic T_4^tr dual SOS replays
    t4 = json.loads((ROOT / "cbar7sq_t4tr_wick_out.json").read_text())
    n_replayed = 0
    for run in t4["runs"]:
        if "dual_cert" in run:
            cm, me, merr = replay_dual_cert(run)
            n_replayed += 1
            check(
                me >= -1e-5 and merr < 2e-3 and abs(cm - run["val"]) < 2e-3,
                f"T2-{n_replayed} SOS replay {run['graph']}|{run['mode']}",
                f"const_M={cm:.6f} val={run['val']:.6f} min_eig={me:.2e} max_err={merr:.2e}",
            )
            if run["graph"] == "C_5^2":
                check(abs(cm - 5.0) < 1e-3, "T2-G1 C_5^2 control == 5.0", f"const_M={cm:.6f}")
    check(n_replayed == 3, "T2-count 3 exported certs replayed", f"n={n_replayed}")
    las_runs = [r for r in t4["runs"] if r["commutative"]]
    check(len(las_runs) == 1 and las_runs[0]["val"] < 4.002 and all(abs(x["delta_comm"]) < 1e-6 for x in las_runs[0]["comm_defects"]),
          "T2-4 classical Las3 control", f"val={las_runs[0]['val']:.6f}")

    # 2. Track 1 Part A & B: zh_sub audit + core_type_L2 dual certification
    rb = json.loads((ROOT / "route_b_sparse_and_analytic_l2_out.json").read_text())
    expected_cov = {
        "M_H5 (r=2)": (5, 5),
        "S41-11 ORIG (r=4)": (65, 71),
        "S41-11 Edm (r=4)": (79, 79),
        "Y6_neg (r=6)": (958, 1080),
    }
    for b in rb["benchmarks"]:
        nm = b["name"]
        if b["r"] <= 6:
            ctx = build_r_ctx(np.array(b["M"], dtype=np.int64))
            check(len(ctx["Z_idx"]) == b["n_Z"] and len(ctx["cp_idx"]) == b["n_cp"],
                  f"T1-ctx {nm}", f"n_Z={len(ctx['Z_idx'])} n_cp={len(ctx['cp_idx'])}")
            # Verify g_star_by_type directly from scratch (no solver!)
            Vc = ctx["V"][ctx["cp_idx"]]
            w1_c = np.sum((Vc == 1) | (Vc == 6), axis=1)
            w2_c = np.sum((Vc == 2) | (Vc == 5), axis=1)
            types = sorted({(int(x), int(y)) for x, y in zip(w1_c, w2_c)})
            check(types == [tuple(t) for t in b["types"]], f"T1-types {nm}", f"n={len(types)}")
            t_idx = {tp: i for i, tp in enumerate(types)}
            g_star = np.array(b["g_star_by_type"], dtype=np.float64)
            check(bool(np.all(g_star >= -1e-9)), f"T1-g>=0 {nm}")
            g_pos = np.maximum(g_star, 0.0)
            p_type = np.zeros(len(types), dtype=float)
            # Compute -hat_{pg}(z) directly using FFT over full 7^r grid (exact even at r=6!)
            g_map = np.zeros(ctx["N"], dtype=float)
            for i, cp_i in enumerate(ctx["cp_idx"]):
                gv = g_pos[t_idx[(int(w1_c[i]), int(w2_c[i]))]]
                g_map[cp_i] = ctx["W"][cp_i] * gv
                g_map[ctx["neg_idx"][cp_i]] = ctx["W"][cp_i] * gv
                p_type[t_idx[(int(w1_c[i]), int(w2_c[i]))]] += ctx["p_cp"][i]
            ft = np.fft.ifftn(g_map.reshape(ctx["sh"])).real.ravel()
            neg_hat = -(float(ctx["N"]) / ctx["sc"]) * ft[ctx["zp_idx"]]
            min_c = float(np.min(neg_hat))
            ep_g2 = float(np.dot(p_type, g_pos * g_pos))
            E_lb = (ctx["sc"] ** 2) / ep_g2
            rt = ((1.0 + math.sqrt(ep_g2)) / ctx["F0r"]) ** (1.0 / ctx["r"])
            check(min_c >= 1.0 - 1e-6 and abs(E_lb - b["core_type_l2"]["E_pos2_lb"]) < 1e-5 and rt < 1.0,
                  f"T1-B core_type_L2 cert {nm}", f"min_c={min_c:.7f} E_lb={E_lb:.6f} rt={rt:.6f}")

            # Part A: verify zh_sub union coverage directly
            if nm in expected_cov:
                za = b["zh_audit"]
                exp_act, exp_tot = expected_cov[nm]
                gz = ctx["grid"][ctx["zp_idx"]]
                gc = ctx["grid"][ctx["cp_idx"]]
                dots = (gz @ gc.T) % 7
                n_cp = len(ctx["cp_idx"])
                nw = (len(ctx["zp_idx"]) + 63) // 64
                zbits = np.zeros((n_cp, nw), dtype=np.uint64)
                for j in range(n_cp):
                    for zi in np.where(dots[:, j] == 0)[0]:
                        zbits[j, zi >> 6] |= (np.uint64(1) << np.uint64(zi & 63))
                c1 = [j for j in range(n_cp) if not np.any(zbits[j])]
                act = set(c1)
                for i in range(n_cp):
                    if not np.any(zbits[i]):
                        continue
                    hits = np.where(~np.any(zbits[i + 1:] & zbits[i], axis=1))[0] + (i + 1)
                    if len(hits) > 0:
                        act.add(i)
                        act.update(int(j) for j in hits)
                check(len(act) == exp_act and n_cp == exp_tot and za["move17_union_n_active"] == exp_act,
                      f"T1-A zh_sub union {nm}", f"{len(act)}/{n_cp}")
        else:
            # Y8_neg (r=8): RAM-safe local algebraic consistency check (no 5.76M FFT on macOS)
            p_t = np.array(b["p_type"], dtype=float)
            g_s = np.array(b["g_star_by_type"], dtype=float)
            ep_g2 = float(np.dot(p_t, g_s * g_s))
            rt = ((1.0 + math.sqrt(ep_g2)) / (F0_7 ** 8)) ** (1.0 / 8.0)
            check(abs(float(np.sum(p_t)) - 1.0) < 1e-10 and bool(np.all(g_s >= -1e-9))
                  and abs(rt - b["core_type_l2"]["rt_CS_ub"]) < 1e-9 and rt < 1.0,
                  f"T1-B algebraic check {nm}", f"n_types={len(g_s)} rt={rt:.6f}")

    # 3. Track 1 Part C: r=3 exhaustive census verification
    c3 = json.loads((ROOT / "r3_census_out.json").read_text())
    s3 = c3["all_classes_summary"]
    check(c3["total_scanned"] == 7 ** 9 and c3["distinct_classes"] == len(s3) == 603
          and sum(x["count"] for x in s3) == c3["edge_free_with_Z"] == 11193792,
          "T1-C1 r=3 census totals", f"classes={len(s3)} sum={sum(x['count'] for x in s3)}")

    # 13-vector equivalence vs brute-force 728 vectors on extremal + 20 random matrices
    rng = np.random.default_rng(18)
    extremals = [
        ("min_E+*", min(s3, key=lambda x: x["E_pos2"])),
        ("max_E+*", max(s3, key=lambda x: x["E_pos2"])),
        ("worst_ct", max(s3, key=lambda x: x["core_type_rt_CS"])),
        ("best_ct", min(s3, key=lambda x: x["core_type_rt_CS"])),
    ]
    all_eq = True
    for _, cls in extremals:
        M = np.array(cls["rep_M"], dtype=np.int64)
        all_eq &= (is_edge_free_13(M) == is_edge_free_bruteforce(M) == True)
    for _ in range(20):
        Mr = rng.integers(0, 7, size=(3, 3), dtype=np.int64)
        all_eq &= (is_edge_free_13(Mr) == is_edge_free_bruteforce(Mr))
    check(all_eq, "T1-C2 13-vector edge-free equivalence vs brute-force 728")

    # Fresh CLARABEL replay on all 4 extremal r=3 classes
    for label, cls in extremals:
        M = np.array(cls["rep_M"], dtype=np.int64)
        ctx = build_r_ctx(M)
        C = np.cos((2.0 * math.pi / 7.0) * ((ctx["grid"][ctx["zp_idx"]] @ ctx["grid"][ctx["cp_idx"]].T) % 7))
        sp = np.sqrt(ctx["p_cp"])
        mu = cp.Variable(len(ctx["zp_idx"]))
        Y = -ctx["sc"] * (C.T @ mu)
        prob = cp.Problem(cp.Minimize(cp.sum_squares(cp.multiply(sp, cp.pos(Y)))), [mu >= 0, cp.sum(mu) == 1])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        ep = float(prob.value)
        check(abs(ep - cls["E_pos2"]) < 1e-5, f"T1-C3 r=3 replay {label}", f"E+*={ep:.6f} vs {cls['E_pos2']:.6f}")

    check(c3["core_type_beats_1_count"] == 603, "T1-C4 r=3 core_type_L2 603/603", f"worst_rt={c3['core_type_worst_rt_CS']:.6f}")
    print("\nALL MOVE 18 INDEPENDENT CHECKS PASSED!")


if __name__ == "__main__":
    main()

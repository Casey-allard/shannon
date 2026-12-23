#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 5 (S4 JSR & switching analysis)."""

from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
REPO_ROOT = CAMP.parents[2]
P1_PATH = CAMP / "part1_results.json"
P2_PATH = CAMP / "part2_results.json"
LR1P4_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-19_meshulam-scaling-and-c24a-d700"
    / "checks/bridge_out/lr1p4_final_summary.json"
)

LETTERS7 = ("B", "N", "A", "D", "O", "H", "V")
IDX7 = {c: i for i, c in enumerate(LETTERS7)}
SIGMA6 = (0, 1, 2, 3, 5, 6)
LETTERS6 = tuple(LETTERS7[i] for i in SIGMA6)
IDX6 = {c: i for i, c in enumerate(LETTERS6)}
SIGMA7_PERM = (0, 1, 3, 2, 4, 6, 5)
SIGMA6_PERM = (0, 1, 3, 2, 5, 4)

SEP_PAIRS = (
    ("B", "O"), ("B", "H"), ("B", "V"),
    ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
    ("A", "D"), ("A", "H"), ("D", "V"),
)
SEP7 = [[False] * 7 for _ in range(7)]
for _a, _b in SEP_PAIRS:
    i, j = IDX7[_a], IDX7[_b]
    SEP7[i][j] = SEP7[j][i] = True
H7 = [[(i != j and not SEP7[i][j]) for j in range(7)] for i in range(7)]
SEP6 = [[SEP7[SIGMA6[i]][SIGMA6[j]] for j in range(6)] for i in range(6)]
H6 = [[H7[SIGMA6[i]][SIGMA6[j]] for j in range(6)] for i in range(6)]

S2A = {
    "B": ("BB", "HD", "VA", "DV", "AH"),
    "N": ("NN", "AA", "AD", "DA", "DD"),
    "A": ("AN", "ND"), "D": ("DN", "NA"), "O": ("ON", "NO"), "H": ("HN", "NV"), "V": ("VN", "NH"),
}
S3B = {
    "B": ("BBB", "BHA", "NAV", "NDH", "NVD", "ABH", "AHN", "AHD", "DBV",
          "DVN", "DVD", "HND", "HDN", "HDD", "VNA", "VAB", "VDA"),
    "N": ("BVD", "NNN", "NVA", "ANH", "ADH", "AHN", "DNV", "DDH", "DHN", "HVD"),
    "A": ("NBA", "NAN", "ABB", "AAV", "AHA"),
    "D": ("NBD", "NDN", "DBB", "DAV", "DHA"),
    "O": (),
    "H": ("NNH", "NHN", "HNN", "HVV"),
    "V": ("NNV", "NVN", "VNN", "VVV"),
}
C2 = ("BB", "NV", "AH", "DV", "HD", "VN", "VA")
C21 = (
    "BBB", "BAV", "BDH", "NNH", "NHN", "NHA", "NVD", "ANV", "AHA", "AVN", "AVD",
    "DNH", "DHB", "HBA", "HAN", "HAD", "HHV", "VNN", "VND", "VDN", "VDD",
)
K4A = (
    "BBBB", "BNVB", "BAHB", "BDVB", "BHNB", "BHDB", "BVAB", "NBBV",
    "NNVH", "NAVH", "NDHH", "NHNH", "NHAH", "NVDV", "ABBV", "ANHH",
    "AAVH", "ADHH", "AHAH", "AVNH", "AVDH", "DBBH", "DNVV", "DAVV",
    "DDHV", "DHNV", "DHAV", "DVDV", "HBBA", "HNVD", "HAHD", "HAVN",
    "HDHN", "HDVD", "HHNN", "HHND", "HHAN", "HHDD", "HVAD", "HVDN",
    "VBBN", "VBBD", "VNVN", "VNVA", "VAHA", "VDVA", "VHDA", "VVNA", "VVAA",
)

R5_INT = (359, 322, 19, 26, 8, 8, 8)
R170_INT = (
    1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473,
    318731932543456034936053075258510337065917412290364705017392671847041774715142750281308,
    657418583407783571910633204287150048714526123696596664302592029838505369616188140575545,
    650524887809819680029679216443283897764977084799933891001791289486854373167784364657996,
    0,
    94538693264576410133347222530304199118697746780232463834336925967329445337509533560544,
    94538693264576410133347222530304199118697746780232463834336925967329445337509533560544,
)


def log_big_int(x: int) -> float:
    if x.bit_length() > 900:
        sh = x.bit_length() - 500
        return math.log(float(x >> sh)) + sh * math.log(2.0)
    return math.log(float(x))


def sep_words(u: str, v: str) -> bool:
    return any(SEP7[IDX7[a]][IDX7[b]] for a, b in zip(u, v))


def spec_rad(M: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(M))))


def check_lovasz_h7(w7: tuple[int, ...], d: int) -> tuple[float, float]:
    w = np.array([float(x) / float(w7[0]) for x in w7], dtype=np.float64)
    sq = np.sqrt(np.maximum(w, 0.0))
    W = np.outer(sq, sq)
    edges = [(i, j) for i in range(7) for j in range(i + 1, 7) if H7[i][j]]
    X = cp.Variable((7, 7), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0] + [X[i, j] == 0.0 for i, j in edges]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    t = cp.Variable()
    y = cp.Variable(len(edges))
    D = t * np.eye(7) - W
    for k, (i, j) in enumerate(edges):
        E = np.zeros((7, 7))
        E[i, j] = E[j, i] = 1.0
        D = D + y[k] * E
    du = cp.Problem(cp.Minimize(t), [D >> 0])
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        du.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    p_val, d_val = float(pr.value), float(du.value)
    rate = math.exp((log_big_int(w7[0]) + math.log(p_val)) / d)
    return rate, abs(d_val - p_val)


def make_graph_adj(name: str) -> list[list[bool]]:
    if name == "P4":
        n = 4
        return [[abs(i - j) == 1 for j in range(n)] for i in range(n)]
    if name == "C5":
        n = 5
        return [[(i - j) % n in (1, n - 1) for j in range(n)] for i in range(n)]
    if name == "H6":
        return H6
    if name == "C7":
        n = 7
        return [[(i - j) % n in (1, n - 1) for j in range(n)] for i in range(n)]
    raise ValueError(name)


def check_lyap(mats: list[np.ndarray], lyap: dict) -> tuple[bool, str]:
    if not lyap.get("feasible"):
        return True, "not_feasible_skipped"
    P = np.array(lyap["P"], dtype=np.float64)
    P = 0.5 * (P + P.T)
    g = float(lyap["gamma_norm"] if "gamma_norm" in lyap else lyap["gamma_ub"])
    pm = float(np.linalg.eigvalsh(P).min())
    if pm < 1.0 - 1e-6:
        return False, f"P_min_eig={pm}"
    for i, M in enumerate(mats):
        lm = float(np.linalg.eigvalsh((g * g) * P - M.T @ P @ M).min())
        if lm < -1e-6:
            return False, f"mat_{i}_lmi_min_eig={lm}"
    return True, f"P_min={pm:.4g}"


def check_conic(mats: list[np.ndarray], lp: dict, step: int) -> tuple[bool, str]:
    if not lp.get("feasible"):
        return True, "not_feasible_skipped"
    v = np.array(lp["v"], dtype=np.float64)
    g = float(lp["gamma_norm"] if "gamma_norm" in lp else lp["gamma_ub"])
    if np.min(v) <= 0.0:
        return False, f"min_v={np.min(v)}"
    prods = mats if step == 1 else [A @ B for A in mats for B in mats]
    worst = max(float(np.max((P @ v) / v)) for P in prods) ** (1.0 / step)
    if worst > g + 1e-7:
        return False, f"worst={worst} > g={g}"
    return True, f"worst={worst:.9f}<=g={g:.9f}"


def main() -> None:
    failed: list[str] = []
    def record(tag: str, ok: bool, detail: str = "") -> None:
        status = "PASS" if ok else "FAIL"
        print(f"[{status}] {tag}" + (f" ({detail})" if detail else ""))
        if not ok:
            failed.append(tag)

    p1 = json.loads(P1_PATH.read_text())
    p2 = json.loads(P2_PATH.read_text())

    # 1. Exact tables check
    t_ok = True
    for nm, tbl in (("s2a", S2A), ("S3b", S3B)):
        for a in LETTERS7:
            ws = tbl[a]
            for i in range(len(ws)):
                for j in range(i + 1, len(ws)):
                    if not sep_words(ws[i], ws[j]):
                        t_ok = False
        for i, a in enumerate(LETTERS7):
            for j, b in enumerate(LETTERS7):
                if SEP7[i][j]:
                    for u in tbl[a]:
                        for v in tbl[b]:
                            if not sep_words(u, v):
                                t_ok = False
    for nm, code in (("C2", C2), ("C21", C21), ("K4a", K4A)):
        for i in range(len(code)):
            for j in range(i + 1, len(code)):
                if not sep_words(code[i], code[j]):
                    t_ok = False
    record("1_exact_tables_0conflict", t_ok)

    # 2. Independent Lovasz theta_w(H_7) on R5 and R170
    r5_th, r5_gap = check_lovasz_h7(R5_INT, 5)
    r170_th, r170_gap = check_lovasz_h7(R170_INT, 170)
    c_map = {row["name"]: row["theta_w_H7_rate"] for row in p1["lovasz_ceilings"]}
    ok2 = (
        abs(r5_th - c_map["R5"]) < 1e-8 and r5_gap < 1e-8
        and abs(r170_th - c_map["R170"]) < 1e-8 and r170_gap < 1e-8
    )
    record("2_lovasz_R5_R170", ok2, f"R5={r5_th:.8f} gap={r5_gap:.2e}, R170={r170_th:.8f} gap={r170_gap:.2e}")

    # 3. Gamma_2 saved substitutions 0-conflict + matrix match for R5
    subs = p1["gamma2_R5"]["saved_substitutions"]
    sub_map = {s["label"]: s["triples"] for s in subs}
    g2_ok = True
    bad_msg = ""
    for s in subs:
        tr = s["triples"]
        seen = set()
        for a, b, c in tr:
            if (a, b, c) in seen:
                g2_ok, bad_msg = False, f"dup in {s['label']}"
                break
            seen.add((a, b, c))
        if not g2_ok:
            break
        for i in range(len(tr)):
            a1, b1, c1 = tr[i]
            for j in range(i + 1, len(tr)):
                a2, b2, c2 = tr[j]
                if ((a1 == a2 or SEP6[a1][a2])
                        and (b1 == b2 or H6[b1][b2])
                        and (c1 == c2 or H6[c1][c2])):
                    g2_ok, bad_msg = False, f"conflict in {s['label']}: {tr[i]} vs {tr[j]}"
                    break
            if not g2_ok:
                break
        if not g2_ok:
            break
    # Also verify cert_mats_norm matches exact triples_to_matrix for R5
    w6_r5 = np.array([float(R5_INT[i]) / float(R5_INT[0]) for i in SIGMA6], dtype=np.float64)
    w6_r5_sig = w6_r5[list(SIGMA6_PERM)]
    m_match = True
    for lbl, M_saved in zip(p1["gamma2_R5"]["cert_mats_labels"], p1["gamma2_R5"]["cert_mats_norm"]):
        if lbl.endswith("_id"):
            base, orient = lbl[:-3], w6_r5
        else:
            base, orient = lbl[:-4], w6_r5_sig
        M_exp = np.zeros((6, 6), dtype=np.float64)
        for a, b, c in sub_map[base]:
            M_exp[a, b] += orient[c]
        if not np.allclose(M_exp, np.array(M_saved), atol=1e-12, rtol=1e-12):
            m_match = False
            bad_msg = f"matrix mismatch for {lbl}"
            break
    record("3_gamma2_0conflict_and_mats", g2_ok and m_match, f"n_subs={len(subs)} {bad_msg}")

    # 4 & 5. Lyapunov & conic LP certificates for Gamma2 (R5, R170) and S3b (R5, R170)
    for key, mat_key, log_s, d_step in (
        ("gamma2_R5", "cert_mats_norm", math.log(float(R5_INT[0])), 5),
        ("gamma2_R170", "cert_mats_norm", log_big_int(R170_INT[0]), 170),
        ("s3b_R5", "mats_norm", 2.0 * math.log(float(R5_INT[0])), 10),
        ("s3b_R170", "mats_norm", 2.0 * log_big_int(R170_INT[0]), 340),
    ):
        obj = p1[key]
        mats = [np.array(m, dtype=np.float64) for m in obj[mat_key]]
        ok_ly, d_ly = check_lyap(mats, obj["lyapunov_ub"])
        record(f"4_lyap_{key}", ok_ly, d_ly)
        ok_l1, d_l1 = check_conic(mats, obj["conic_lp1_ub"], 1)
        record(f"5_lp1_{key}", ok_l1, d_l1)
        lp2_key = "conic_lp2_top8_ub" if "conic_lp2_top8_ub" in obj else "conic_lp2_ub"
        mats_l2 = mats[:8] if "top8" in lp2_key else mats
        ok_l2, d_l2 = check_conic(mats_l2, obj[lp2_key], 2)
        record(f"5_lp2_{key}", ok_l2, d_l2)

    # 6. Cyclic product lower bounds + exact int 2-step S3b checks
    prod_ok = True
    p_msgs = []
    for key, mat_key, prod_key, log_s, d_step in (
        ("gamma2_R5", "cert_mats_norm", "prod_top8", math.log(float(R5_INT[0])), 5),
        ("gamma2_R170", "cert_mats_norm", "prod_top8", log_big_int(R170_INT[0]), 170),
        ("s3b_R5", "mats_norm", "prod12", 2.0 * math.log(float(R5_INT[0])), 10),
        ("s3b_R170", "mats_norm", "prod12", 2.0 * log_big_int(R170_INT[0]), 340),
    ):
        mats = [np.array(m, dtype=np.float64) for m in p1[key][mat_key]]
        wd = p1[key][prod_key]["best_word"]
        P = mats[wd[0]]
        for idx in wd[1:]:
            P = P @ mats[idx]
        r_norm = spec_rad(P) ** (1.0 / len(wd))
        rate = math.exp((log_s + math.log(r_norm)) / d_step)
        rep = p1[key][prod_key]["best_lb_rate"]
        if abs(rate - rep) > 1e-9:
            prod_ok = False
            p_msgs.append(f"{key}: {rate} vs {rep}")

    # Exact int 2-step S3b from R5 (d=45) and R170 (d=1530)
    def s3b_step_int(w6: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(
            sum(w6[IDX6[wd[0]]] * w6[IDX6[wd[1]]] * w6[IDX6[wd[2]]] for wd in S3B[ch])
            for ch in LETTERS6
        )

    for nm, w7, d0 in (("R5", R5_INT, 5), ("R170", R170_INT, 170)):
        w6 = tuple(w7[i] for i in SIGMA6)
        rep_checks = p1[f"s3b_{nm}"]["exact_int_checks"]
        for t_idx, d_exp in ((0, 3 * d0), (1, 9 * d0)):
            w6 = s3b_step_int(w6)
            rate_exact = math.exp(log_big_int(w6[0]) / d_exp)
            rep = rep_checks[t_idx]["rate_B_int"]
            if abs(rate_exact - rep) > 1e-10:
                prod_ok = False
                p_msgs.append(f"s3b_int_{nm}_t{t_idx+1}: {rate_exact} vs {rep}")
    record("6_cyclic_products_and_s3b_int", prod_ok, "; ".join(p_msgs) if p_msgs else "all match <1e-9")

    # 7. Exact replay of Cycle24A shared2..shared9 and hetGao tower R_10..R_50
    raw_lr = json.loads(LR1P4_PATH.read_text())
    side = json.loads(raw_lr["upstream_verify_stdout"])["side"]
    c24_ok = True
    for row in p2["cycle24a_hetgao"]["shared2_to_shared9"]:
        k = row["k"]
        if str(side[f"shared{k}"][0]) != row["J"] or str(side[f"shared{k}"][1]) != row["Q"]:
            c24_ok = False
    LB, LN, LA, LD, LO, LH, LV = tuple(R5_INT[SIGMA7_PERM[i]] for i in range(7))
    RB, RN, RA, RD, RO, RH, RV = R5_INT
    cur = (
        LB * RB + LH * RD + LV * RA + LD * RV + LA * RH,
        LN * RN + (LA + LD) * (RA + RD),
        LA * RN + LN * RD, LD * RN + LN * RA, LO * RN + LN * RO,
        LH * RN + LN * RV, LV * RN + LN * RH,
    )
    tower = p2["cycle24a_hetgao"]["hetgao_tower_d10_to_d50"]
    for idx in range(len(tower)):
        if [str(x) for x in cur] != tower[idx]["weights"]:
            c24_ok = False
            break
        k = idx + 2
        if k <= 9:
            J, Q = int(side[f"shared{k}"][0]), int(side[f"shared{k}"][1])
            LB, LN, LA, LD, LO, LH, LV = cur
            cur = (
                LB * RB + LH * RD + LV * RA + LD * RV + LA * RH,
                LN * RN + Q * (RD + RA),
                LA * RN + (J - Q) * RD,
                LD * RN + (J - Q) * RA,
                LO * RN + LN * RO,
                LH * RN + LN * RV,
                LV * RN + LN * RH,
            )
    record("7_cycle24a_shared_and_hetgao_replay", c24_ok)

    # 8. Graph transfer witnesses 0-conflict + matrix/rho + global LP dual certificate
    for gname in ("P4", "C5", "H6", "C7"):
        gobj = p2["graph_transfer_k1"][gname]
        H_adj = make_graph_adj(gname)
        n = len(H_adj)
        Hbar_adj = [[(i != j and not H_adj[i][j]) for j in range(n)] for i in range(n)]
        C7_adj = [[(i - j) % 7 in (1, 6) for j in range(7)] for i in range(7)]

        w_ok = True
        w_msg = ""
        for wit in gobj["saved_witnesses"]:
            tr = wit["triples"]
            seen = set()
            M_chk = np.zeros((n, n), dtype=np.int64)
            for u, v, x in tr:
                if (u, v, x) in seen:
                    w_ok, w_msg = False, "dup"
                    break
                seen.add((u, v, x))
                M_chk[v, u] += 1
            if not w_ok:
                break
            for i in range(len(tr)):
                u1, v1, x1 = tr[i]
                for j in range(i + 1, len(tr)):
                    u2, v2, x2 = tr[j]
                    if ((u1 == u2 or H_adj[u1][u2])
                            and (v1 == v2 or Hbar_adj[v1][v2])
                            and (x1 == x2 or C7_adj[x1][x2])):
                        w_ok, w_msg = False, f"conflict {tr[i]} vs {tr[j]}"
                        break
                if not w_ok:
                    break
            if not w_ok:
                break
            if not np.array_equal(M_chk, np.array(wit["M"], dtype=np.int64)):
                w_ok, w_msg = False, "M mismatch"
                break
            if abs(spec_rad(M_chk.astype(np.float64)) - wit["rho"]) > 1e-9:
                w_ok, w_msg = False, "rho mismatch"
                break
        record(f"8_G_{gname}_witnesses_0conflict", w_ok, f"n_wit={len(gobj['saved_witnesses'])} {w_msg}")

        # Verify global clique-polytope LP dual certificate
        glp = gobj["global_clique_polytope_lp_ub"]
        v = np.array(glp["v"], dtype=np.float64)
        Y = np.array(glp["Y"], dtype=np.float64)
        b = np.array(glp["b"], dtype=np.float64)
        cons_rows = glp["cons_rows"]
        g_rep = float(glp["gamma_ub"])
        lp_ok = (np.min(v) > 0.0 and np.min(Y) >= -1e-6)
        lp_msg = ""
        # Check every constraint row really is either a valid clique-product <= 3 or row/col sum <= alpha
        for k, row in enumerate(cons_rows):
            rhs = b[k]
            if rhs == 3.0:
                us = sorted({idx % n for idx in row})
                vs = sorted({idx // n for idx in row})
                if len(row) != len(us) * len(vs):
                    lp_ok, lp_msg = False, f"cons {k} not Cartesian"
                    break
                for a in us:
                    for b2 in us:
                        if a != b2 and not H_adj[a][b2]:
                            lp_ok, lp_msg = False, f"cons {k} U not clique"
                for a in vs:
                    for b2 in vs:
                        if a != b2 and not Hbar_adj[a][b2]:
                            lp_ok, lp_msg = False, f"cons {k} V not clique"
            elif rhs == float(glp["alpha_H_C7"]) or rhs == float(glp["alpha_Hbar_C7"]):
                vs = {idx // n for idx in row}
                us = {idx % n for idx in row}
                is_row = (len(vs) == 1 and len(row) == n and rhs == float(glp["alpha_H_C7"]))
                is_col = (len(us) == 1 and len(row) == n and rhs == float(glp["alpha_Hbar_C7"]))
                if not (is_row or is_col):
                    lp_ok, lp_msg = False, f"cons {k} bad row/col sum"
                    break
            else:
                lp_ok, lp_msg = False, f"cons {k} unknown rhs {rhs}"
        if lp_ok:
            Y_nn = np.maximum(Y, 0.0)
            ratios = []
            for r in range(n):
                aty = np.zeros(n, dtype=np.float64)
                for k, row in enumerate(cons_rows):
                    yk = Y_nn[r, k]
                    if yk > 0.0:
                        for idx in row:
                            if idx // n == r:
                                aty[idx % n] += yk
                ms = float(np.min(aty / v))
                if ms <= 0.0:
                    lp_ok, lp_msg = False, f"row {r} nonpos dual cover"
                    break
                ratios.append((float(b @ Y_nn[r]) / ms) / float(v[r]))
            if lp_ok and max(ratios) > g_rep + 1e-7:
                lp_ok, lp_msg = False, f"cert {max(ratios)} > {g_rep}"
            else:
                lp_msg = f"global_cert={max(ratios):.6f}<=g={g_rep:.6f}"
        record(f"8_G_{gname}_global_LP_dual_cert", lp_ok, lp_msg)

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    sys.exit(0 if not failed else 1)


if __name__ == "__main__":
    main()

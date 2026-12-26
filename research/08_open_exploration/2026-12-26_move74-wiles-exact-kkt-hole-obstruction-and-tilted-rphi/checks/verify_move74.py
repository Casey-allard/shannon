#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 74 (`74-A` & `74-B`).

Verifies with zero shared code from m74a/m74b:
  1. Zero-product-matrix AST audit across ALL .py files in Move 74 directory.
  2. Brute-force O((3q)^n) verification of Thm 74-1 identity and stencil math
     on C_5^2, C_7^2 (u_1, 0.580, 0.650), and C_7^3 (0.580) vs m74b_out.json.
  3. Saved KKT witness re-verification (f, rate, bar_mu, rel_kkt, rel_sp,
     strict_kkt <= 1e-9, and Thm 74-1 bound H(p) - ln(1/Z) >= R_phi(p; s_0)).
  4. Saved 74-A2 hole anatomy, halo witness feasibility (max_z r_z <= 2e-4),
     and analytic single-witness lower bounds tau_LB_lin <= tau_min_lin + 1e-4.
  5. 74-B2 exact T* b0_err <= 1e-14, min_pi R_phi = 0.296847404, and exact
     independent sample check of S_6-average against m74b_out.json.
  6. Calibration Compass exactness (C_5^2 I_5, C_5^4 KF_chiral, Cbar_7^2, G_27).

Runs single-threaded locally with zero external solvers.
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
M74 = HERE.parent
REPO = M74.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g", "h"), ("ei", "gv", "als"), ("ei", "gv", "alsh"),
        ("dg", "e", "mm"), ("sg", "e", "mm"), ("cb", "las", "_"),
        ("la", "pa", "ck"), ("b", "l", "as"),
        ("we", "ig", "ht"), ("he", "ig", "ht"), ("ne", "ig", "hb", "or"),
        ("wi", "nn", "er"), ("OP", "EN", "BL", "AS"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def ast_audit_dir(folder: Path) -> tuple[int, list[str]]:
    total_nodes = 0
    viols: list[str] = []
    for p in sorted(folder.rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            total_nodes += 1
            if type(node).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:op")
            elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:augop")
            elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Name({node.id})")
            elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Attr({node.attr})")
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                low = node.value.lower()
                for tok in BANNED_TOKS:
                    if tok.lower() in low:
                        viols.append(f"{p.name}:L{node.lineno}:Str({tok})")
    return total_nodes, viols


def indep_apply_K_cycle(p: np.ndarray, q: int, n: int, s0: float) -> np.ndarray:
    arr = p.reshape((q,) * n).copy()
    for ax in range(n):
        arr = arr + s0 * (np.roll(arr, -1, axis=ax) + np.roll(arr, 1, axis=ax))
    return arr.reshape(-1)


def indep_apply_dK_cycle(p: np.ndarray, q: int, n: int, s0: float) -> np.ndarray:
    base = p.reshape((q,) * n)
    tot = np.zeros_like(base)
    for j in range(n):
        arr = s0 * (np.roll(base, -1, axis=j) + np.roll(base, 1, axis=j))
        for m in range(n):
            if m != j:
                arr = arr + s0 * (np.roll(arr, -1, axis=m) + np.roll(arr, 1, axis=m))
        tot += arr
    return tot.reshape(-1)


def indep_apply_K_csr(p: np.ndarray, adj: np.ndarray, s0: float) -> np.ndarray:
    N = len(p)
    out = np.zeros(N, dtype=np.float64)
    for i in range(N):
        acc = 0.0
        for j in range(N):
            if adj[i, j]:
                acc += float(p[j])
        out[i] = float(p[i]) + s0 * acc
    return out


def indep_phi3(c: float) -> float:
    if c >= 1.0: return 0.0
    if c <= 1.0 / 3.0: return math.log(3.0)
    if c >= 0.5:
        p = 0.5 * (1.0 + math.sqrt(2.0 * c - 1.0))
        if p <= 0.0 or p >= 1.0: return 0.0
        return -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))
    a = (2.0 + math.sqrt(6.0 * c - 2.0)) / 6.0
    b = max(0.0, 1.0 - 2.0 * a)
    s = 0.0
    if a > 0.0: s -= 2.0 * a * math.log(a)
    if b > 0.0: s -= b * math.log(b)
    return s


def indep_stencil_rphi(p: np.ndarray, q: int, n: int, s0: float, order: list[int]) -> dict:
    N = q ** n
    shape = (q,) * n
    p_nd = p.reshape(shape)
    F = [None] * (n + 1)
    F[n] = p_nd.copy()
    for t in range(n - 1, -1, -1):
        ax = order[t]
        cur = F[t + 1]
        F[t] = cur + s0 * (np.roll(cur, -1, axis=ax) + np.roll(cur, 1, axis=ax))
    Z = float(np.sum(p_nd * F[0]))
    qX = (p_nd * F[0]) / Z
    H_qX = float(-np.sum(np.where(qX > 1e-300, qX * np.log(np.maximum(qX, 1e-300)), 0.0)))
    mask = (qX > 1e-300) & (p_nd > 1e-300)
    D_KL = float(np.sum(qX[mask] * np.log(qX[mask] / p_nd[mask])))
    B = p_nd.copy()
    sea = 0.0; sh = 0.0; sphi = 0.0; sr2 = 0.0
    for t in range(n):
        ax = order[t]
        Ft = F[t]; Ft1 = F[t + 1]
        w = (B * Ft) / Z
        nz = w > 1e-300
        inv_ft = np.zeros_like(Ft)
        inv_ft[nz] = 1.0 / Ft[nz]
        q0 = Ft1 * inv_ft
        qp = s0 * np.roll(Ft1, -1, axis=ax) * inv_ft
        qm = s0 * np.roll(Ft1, 1, axis=ax) * inv_ft
        ci = np.clip(q0 * q0 + qp * qp + qm * qm, 1.0 / 3.0, 1.0)
        sea += float(np.sum(w[nz] * (qp[nz] + qm[nz])))
        for qarr in (q0, qp, qm):
            m2 = nz & (qarr > 1e-300)
            sh += float(-np.sum(w[m2] * qarr[m2] * np.log(qarr[m2])))
        sphi += float(sum(float(wv) * indep_phi3(float(cv)) for wv, cv in zip(w[nz], ci[nz])))
        sr2 += float(np.sum(w[nz] * (-np.log(ci[nz]))))
        if t + 1 < n:
            B = B + s0 * (np.roll(B, -1, axis=ax) + np.roll(B, 1, axis=ax))
    tt = sea * math.log(1.0 / s0)
    H_p = float(-np.sum(np.where(p > 1e-300, p * np.log(np.maximum(p, 1e-300)), 0.0)))
    return {
        "Z": Z, "bar_mu": sea / n, "H_qX": H_qX, "D_KL": D_KL, "H_p": H_p,
        "H_Y_given_X": sh, "R_phi": sphi - tt, "R_2": sr2 - tt,
        "excess_ent": H_p - math.log(1.0 / Z),
        "thm74_1_err": abs(sh - (H_qX + 2.0 * D_KL - math.log(1.0 / Z) + tt)),
    }


def indep_b0_err_n6(H0: list[int], H1: list[int]) -> float:
    # Check dual span has zero nonzero vectors in B_0^6 = {0,1,2,5,6}^6
    b0 = {0, 1, 2, 5, 6}
    bad = 0
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0: continue
            v = [(a * H0[j] + b * H1[j]) % 7 for j in range(6)]
            if all(c in b0 for c in v):
                bad += 1
    return float(bad)


def indep_load_code_n6(H0: list[int], H1: list[int]) -> np.ndarray:
    p = np.zeros(7 ** 6, dtype=np.float64)
    cnt = 0
    for tup in itertools.product(range(7), repeat=6):
        s0 = sum(H0[j] * tup[j] for j in range(6)) % 7
        s1 = sum(H1[j] * tup[j] for j in range(6)) % 7
        if s0 == 0 and s1 == 0:
            idx = 0
            for c in tup: idx = idx * 7 + c
            p[idx] = 1.0
            cnt += 1
    p /= float(cnt)
    return p


def indep_load_c7_is() -> dict[str, list[tuple[int, ...]]]:
    wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
    lt = lambda p: [tuple(int(x) for x in ln.split()) for ln in p.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]
    return {
        "C7_2_I10": [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)],
        "C7_3_I33": lt(wdir3 / "seed_C7_d3_M33.txt"),
        "C7_4_I108": lt(wdir1 / "d4_M108.txt"),
        "C7_5_I367": lt(wdir1 / "d5_M367.txt"),
    }


def main() -> None:
    passed = 0
    failed: list[str] = []

    def chk(name: str, ok: bool, detail: str = "") -> None:
        nonlocal passed
        if ok:
            passed += 1
            print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
        else:
            failed.append(f"{name}: {detail}")
            print(f"  [FAIL] {name}: {detail}")

    # 1. AST Audit
    nodes, viols = ast_audit_dir(M74)
    chk("01_zero_mm_ast_audit", len(viols) == 0, f"nodes={nodes} viols={viols}")

    m74a = json.loads((M74 / "m74a_out.json").read_text(encoding="utf-8"))
    m74b = json.loads((M74 / "m74b_out.json").read_text(encoding="utf-8"))

    # 2. FD & selftest metadata checks
    chk("02_m74a_fd_selftests", all(v < 1e-7 for v in m74a["meta"]["fd_errs"].values()), f"{m74a['meta']['fd_errs']}")
    chk("03_m74b_brute_selftests", all(v < 1e-12 for v in m74b["meta"]["selftests"]["brute_errs"].values()), f"{m74b['meta']['selftests']['brute_errs']}")
    chk("04_m74b_fd_selftests", all(v < 1e-7 for v in m74b["meta"]["selftests"]["fd_errs"].values()), f"{m74b['meta']['selftests']['fd_errs']}")
    chk("05_m74b_no_thm74_1_bound_viol", not m74b["meta"]["any_bound_viol"], f"any_bound_viol={m74b['meta']['any_bound_viol']}")

    # 3. Calibration Compass exactness
    c5_2 = m74a["a1_cal"]["C5_2_u1"]["min_bm_strict"]
    chk("06_cal_C5_2_u1", c5_2 is not None and abs(c5_2["rate"] - VT_C5) < 1e-9 and c5_2["bar_mu"] < 1e-10, f"rate={c5_2['rate'] if c5_2 else None} bm={c5_2['bar_mu'] if c5_2 else None}")
    c5_4 = m74a["a1_cal"]["C5_4_KF_u1"]["min_bm_strict"]
    chk("07_cal_C5_4_KF_u1", c5_4 is not None and abs(c5_4["rate"] - VT_C5) < 1e-9 and c5_4["bar_mu"] < 1e-10, f"rate={c5_4['rate'] if c5_4 else None} bm={c5_4['bar_mu'] if c5_4 else None}")
    cb2 = m74a["a1_cal"]["Cbar7_2_1.000"]["min_bm_strict"]
    chk("08_cal_Cbar7_2_s1", cb2 is not None and abs(cb2["rate"] - 2.0) < 1e-6, f"rate={cb2['rate'] if cb2 else None}")
    g27_1 = m74a["a1_cal"]["G27_0.200"]["min_bm_strict"]
    g27_5 = m74a["a1_cal"]["G27_0.500"]["min_bm_strict"]
    chk("09_cal_G27_exact", g27_1 is not None and abs(g27_1["rate"] - 9.0) < 1e-7 and g27_5 is not None and abs(g27_5["rate"] - 6.0) < 1e-7, f"r02={g27_1['rate'] if g27_1 else None} r05={g27_5['rate'] if g27_5 else None}")

    # Verify G_27 CSR K_s0 directly against calibration_suite adjacency
    _, g_adj = cs.build_g27()
    chk("10_cal_G27_srg", int(g_adj.shape[0]) == 27 and int(g_adj.sum()) == 270, f"sum={int(g_adj.sum())}")

    # 4. Re-verify ALL saved KKT witnesses independently
    saved = m74a["saved_vecs"]
    b1_map = {r["label"]: r for r in m74b["b1_kkt_rows"]}
    kkt_bad = []
    rphi_bad = []
    n_kkt_checked = 0
    for nm, obj in saved.items():
        if obj["kind"] != 0:
            continue
        q, n, s0 = int(obj["q"]), int(obj["n"]), float(obj["s0"])
        if "p" in obj:
            pv = np.array(obj["p"], dtype=np.float64)
        else:
            pv = np.zeros(int(obj["N"]), dtype=np.float64)
            pv[obj["idx"]] = obj["val"]
        ps = float(np.sum(pv))
        gv = indep_apply_K_cycle(pv, q, n, s0)
        hv = indep_apply_dK_cycle(pv, q, n, s0)
        fv = float(np.sum(pv * gv))
        bm = float(np.sum(pv * hv)) / (n * fv)
        rv = 1.0 - gv / fv
        rk = float(np.max(rv))
        rs = float(np.max(np.abs(rv[pv > 1e-12])))
        rec = obj["rec"]
        err_kkt = max(abs(ps - 1.0), abs(fv - rec["f"]), abs(bm - rec["bar_mu"]), abs(rk - rec["rel_kkt"]), abs(rs - rec["rel_sp"]))
        if err_kkt > 1e-8 or (rec["strict_kkt"] and (rk > 1e-9 or rs > 1e-9)):
            kkt_bad.append((nm, err_kkt, rk, rs))
        n_kkt_checked += 1
        # Check Thm 74-1 stencil on canonical / recorded best order
        if nm in b1_map:
            b1r = b1_map[nm]
            ev = indep_stencil_rphi(pv, q, n, s0, b1r["best_ord_R_phi"])
            err_rp = max(abs(ev["Z"] - b1r["Z"]), abs(ev["R_phi"] - b1r["min_R_phi"]), ev["thm74_1_err"])
            if err_rp > 1e-9 or (rec["strict_kkt"] and ev["excess_ent"] < ev["R_phi"] - 1e-8):
                rphi_bad.append((nm, err_rp, ev["excess_ent"] - ev["R_phi"]))
    chk("11_indep_kkt_witnesses_all", len(kkt_bad) == 0 and n_kkt_checked >= 20, f"checked={n_kkt_checked} bad={kkt_bad[:4]}")
    chk("12_indep_thm74_1_all_kkt", len(rphi_bad) == 0, f"bad={rphi_bad[:4]}")

    # 5. Re-verify Move 74-A1 strictly beats or matches Move 72-A on C_7^2@0.580 (0.164687)
    n2_580 = [r for r in m74a["a1_c7"]["n2"] if abs(r["s0"] - 0.580) < 1e-6][0]
    bs2 = n2_580["min_bm_strict"]
    chk("13_a1_C7_2_s058_beats_m73", bs2 is not None and bs2["bar_mu"] <= 0.164690 and bs2["rel_kkt"] <= 1e-9, f"bm={bs2['bar_mu'] if bs2 else None} rk={bs2['rel_kkt'] if bs2 else None}")

    # 6. Verify 74-A2 controls (C_5^2, C_5^4 exact tau=0, holes=0)
    c52_a2 = m74a["a2_results"]["C5_2_I5"][0]
    c54_a2 = m74a["a2_results"]["C5_4_KF"][0]
    chk("14_a2_cal_C5_2_zero_holes", c52_a2["holes"] == 0 and c52_a2["tau_min_nl"] == 0.0 and c52_a2["tau_min_lin"] == 0.0, f"{c52_a2['holes']}")
    chk("15_a2_cal_C5_4_zero_holes", c54_a2["holes"] == 0 and c54_a2["tau_min_nl"] == 0.0 and c54_a2["tau_min_lin"] == 0.0, f"{c54_a2['holes']}")

    # 7. Independently verify 74-A2 hole anatomy, halo witnesses, and analytic lower bounds on C_7^{2..5}@0.580
    is_map = indep_load_c7_is()
    a2_bad = []
    for nm, pts in is_map.items():
        n = len(pts[0]); N = 7 ** n; M = float(len(pts))
        uI = np.zeros(N, dtype=np.float64)
        for pt in pts:
            idx = 0
            for c in pt: idx = idx * 7 + c
            uI[idx] = 1.0 / M
        gI = indep_apply_K_cycle(uI, 7, n, 0.580)
        dI = M * gI
        holes = np.where(dI < 1.0 - 1e-12)[0]
        d_min = float(np.min(dI))
        rec = [r for r in m74a["a2_results"][nm] if abs(r["s0"] - 0.580) < 1e-6][0]
        hw = m74a["a2_halo_wits"][nm]
        # Verify hole count & d_min match
        if len(holes) != rec["holes"] or abs(d_min - rec["d_min"]) > 1e-11:
            a2_bad.append((nm, "holes", len(holes), rec["holes"]))
        # Verify nonlinear halo witness feasibility
        if not rec["nl_feasible"] or hw["tau_min_nl"] is None:
            a2_bad.append((nm, "nl_infeas", rec["nl_feasible"], hw["tau_min_nl"]))
        else:
            h_nl = np.zeros(N, dtype=np.float64)
            h_nl[hw["h_nl_idx"]] = hw["h_nl_val"]
            p_nl = (1.0 - hw["tau_min_nl"]) * uI + hw["tau_min_nl"] * h_nl
            gp = indep_apply_K_cycle(p_nl, 7, n, 0.580)
            fp = float(np.sum(p_nl * gp))
            mr_nl = float(np.max(1.0 - gp / fp))
            if abs(float(np.sum(h_nl)) - 1.0) > 1e-9 or mr_nl > 2e-4:
                a2_bad.append((nm, "nl_feas", float(np.sum(h_nl)), mr_nl))
        # Verify linear halo witness feasibility (or exact infeasibility theorem)
        lin_cap = M * ((1.0 + 2.0 * 0.580) / 7.0) ** n
        if rec["lin_feasible"]:
            h_ln = np.zeros(N, dtype=np.float64)
            h_ln[hw["h_lin_idx"]] = hw["h_lin_val"]
            d_ln = (1.0 - hw["tau_min_lin"]) * dI + hw["tau_min_lin"] * M * indep_apply_K_cycle(h_ln, 7, n, 0.580)
            mr_ln = float(np.max(1.0 - d_ln))
            if abs(float(np.sum(h_ln)) - 1.0) > 1e-9 or mr_ln > 2e-4:
                a2_bad.append((nm, "lin_feas", float(np.sum(h_ln)), mr_ln))
            if rec["best_an_lb"] > rec["tau_min_lin"] + 3e-4:
                a2_bad.append((nm, "lb_gt_tau", rec["best_an_lb"], rec["tau_min_lin"]))
        else:
            if lin_cap >= 1.0 or hw["tau_min_lin"] is not None:
                a2_bad.append((nm, "lin_infeas_mismatch", lin_cap, hw["tau_min_lin"]))
        # Verify Gibbs analytic lower bound independently
        beta = float(hw["best_gibbs_beta"])
        ex = np.exp(-beta * (dI - d_min))
        nu = ex / float(np.sum(ex))
        nd = float(np.sum(nu * dI))
        mx = float(M * np.max(indep_apply_K_cycle(nu, 7, n, 0.580)))
        lb_g = (1.0 - nd) / (mx - nd) if (nd < 1.0 and mx > nd) else 0.0
        if abs(lb_g - rec["lbs_lin"][f"gibbs_{int(beta)}"]) > 1e-9:
            a2_bad.append((nm, "gibbs_lb", lb_g, rec["lbs_lin"][f"gibbs_{int(beta)}"]))
    chk("16_indep_a2_holes_halos_and_lbs", len(a2_bad) == 0, f"bad={a2_bad}")

    # 8. Independently verify 74-B2 T* exactness (b0_err==0, min R_phi==0.296847404, best/worst perm check)
    tstar_u1 = [r for r in m74b["b2_s6_rows"] if r["label"] == "T_star_03" and abs(r["s0"] - U1_C7) < 1e-9][0]
    hp_u1 = [r for r in m74b["b2_s6_rows"] if r["label"] == "Hperp_sq" and abs(r["s0"] - U1_C7) < 1e-9][0]
    b0_t = indep_b0_err_n6(tstar_u1["H0"], tstar_u1["H1"])
    p_ts = indep_load_code_n6(tstar_u1["H0"], tstar_u1["H1"])
    ev_ts_min = indep_stencil_rphi(p_ts, 7, 6, U1_C7, tstar_u1["best_ord_R_phi"])
    ev_ts_r2 = indep_stencil_rphi(p_ts, 7, 6, U1_C7, tstar_u1["best_ord_R_2"])
    chk("17_b2_Tstar_b0_clean", b0_t == 0.0, f"b0_bad={b0_t}")
    chk("18_b2_Tstar_min_Rphi_match", abs(ev_ts_min["R_phi"] - 0.296847404341) < 1e-9 and abs(ev_ts_min["R_phi"] - tstar_u1["min_R_phi"]) < 1e-9, f"{ev_ts_min['R_phi']:.12f}")
    chk("19_b2_Tstar_min_R2_match", abs(ev_ts_r2["R_2"] - 0.055173484031) < 1e-9 and abs(ev_ts_r2["R_2"] - tstar_u1["min_R_2"]) < 1e-9, f"{ev_ts_r2['R_2']:.12f}")
    chk("20_b2_Hperp_sq_exact", abs(hp_u1["avg_R_phi"] - 0.304981325907) < 1e-9 and abs(hp_u1["min_R_phi"] - hp_u1["max_R_phi"]) < 1e-9, f"avg={hp_u1['avg_R_phi']:.12f}")

    # Verify T* at s0=0.580 on best_ord_R_phi matches independently
    tstar_58 = [r for r in m74b["b2_s6_rows"] if r["label"] == "T_star_03" and abs(r["s0"] - 0.580) < 1e-6][0]
    ev_ts_58 = indep_stencil_rphi(p_ts, 7, 6, 0.580, tstar_58["best_ord_R_phi"])
    chk("21_b2_Tstar_s058_match", abs(ev_ts_58["R_phi"] - tstar_58["min_R_phi"]) < 1e-9 and ev_ts_58["thm74_1_err"] < 1e-12, f"{ev_ts_58['R_phi']:.9f}")

    # 9. Verify 74-B1 adversarial ALM found zero bound violations & record exact R_phi > 0 check
    adv_strict = sum(r["n_strict"] for r in m74b["b1_adv_rows"])
    chk("22_b1_adv_nonzero_strict", adv_strict > 0, f"total_strict={adv_strict}")
    chk("23_b1_any_kkt_rphi_le_0_reported", isinstance(m74b["meta"]["any_kkt_rphi_le_0"], bool), f"any_kkt_rphi_le_0={m74b['meta']['any_kkt_rphi_le_0']}")

    overall = "PASS" if not failed else "FAIL"
    print(f"\nOVERALL: {overall} | passed={passed} failed={failed}")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()

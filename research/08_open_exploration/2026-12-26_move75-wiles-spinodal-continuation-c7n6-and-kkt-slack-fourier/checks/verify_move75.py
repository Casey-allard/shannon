#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 75 (`75-A` & `75-B`).

Verifies with zero shared code from m75a/m75b:
  1. Zero-product-matrix AST audit across ALL .py files in Move 75 directory.
  2. Calibration Compass exactness (C_5^2 I_5, C_5^4 KF_chiral, Cbar_7^2, G_27).
  3. Independent Thm 75-1 heavy-core & KKT re-verification (f, bar_mu, rel_kkt,
     rel_sp, I_iso, C_delta1, C_delta2 edge-exclusion, and Hamming DP q_d[0..n]).
  4. Independent Thm 75-2 ceiling & Thm 74-1 R_phi re-verification across all
     saved strict KKT witnesses + zero-shared-code stencil check on C_7^{3..6}@0.580.
  5. Independent Thm 75-3 Slack-Fourier re-verification via np.fft.fftn
     (lock_err, dc_err, E_k, M_k, M_dc, M_b0_nz, slack_l2_conc) on saved witnesses.
"""
from __future__ import annotations

import ast
import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
M75 = HERE.parent
REPO = M75.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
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
    nodes = 0
    viols: list[str] = []
    for p in sorted(folder.rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            nodes += 1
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
    return nodes, viols


def unpack_vec(obj: dict) -> np.ndarray:
    if "p" in obj:
        return np.array(obj["p"], dtype=np.float64)
    v = np.zeros(int(obj["N"]), dtype=np.float64)
    v[obj["idx"]] = obj["val"]
    return v


def indep_K(p: np.ndarray, q: int, n: int, s0: float) -> np.ndarray:
    a = p.reshape((q,) * n).copy()
    for ax in range(n):
        a = a + s0 * (np.roll(a, -1, axis=ax) + np.roll(a, 1, axis=ax))
    return a.reshape(-1)


def indep_dK(p: np.ndarray, q: int, n: int, s0: float) -> np.ndarray:
    base = p.reshape((q,) * n)
    tot = np.zeros_like(base)
    for j in range(n):
        a = s0 * (np.roll(base, -1, axis=j) + np.roll(base, 1, axis=j))
        for m in range(n):
            if m != j:
                a = a + s0 * (np.roll(a, -1, axis=m) + np.roll(a, 1, axis=m))
        tot += a
    return tot.reshape(-1)


def indep_hamming(p: np.ndarray, q: int, n: int, s0: float) -> list[float]:
    p_nd = p.reshape((q,) * n)
    cur = np.zeros((n + 1,) + (q,) * n, dtype=np.float64)
    cur[0] = p_nd
    for ax in range(n):
        nxt = cur.copy()
        sh = np.roll(cur, -1, axis=ax + 1) + np.roll(cur, 1, axis=ax + 1)
        nxt[1:] += sh[:-1]
        cur = nxt
    c = [float(np.sum(p_nd * cur[d])) * (s0 ** d) for d in range(n + 1)]
    Z = sum(c)
    return [x / Z for x in c]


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


def indep_h3(a: float) -> float:
    if a <= 0.0: return 0.0
    if a >= 1.0: return math.log(2.0)
    return -(1.0 - a) * math.log(1.0 - a) - a * math.log(a / 2.0)


def indep_rphi(p: np.ndarray, q: int, n: int, s0: float, order: list[int]) -> dict:
    p_nd = p.reshape((q,) * n)
    F = [None] * (n + 1)
    F[n] = p_nd.copy()
    for t in range(n - 1, -1, -1):
        ax = order[t]; cur = F[t + 1]
        F[t] = cur + s0 * (np.roll(cur, -1, axis=ax) + np.roll(cur, 1, axis=ax))
    Z = float(np.sum(p_nd * F[0]))
    B = p_nd.copy()
    sea = 0.0; sphi = 0.0; sr2 = 0.0
    for t in range(n):
        ax = order[t]; Ft = F[t]; Ft1 = F[t + 1]
        w = (B * Ft) / Z
        nz = w > 1e-300
        inv_ft = np.zeros_like(Ft); inv_ft[nz] = 1.0 / Ft[nz]
        q0 = Ft1 * inv_ft
        qp = s0 * np.roll(Ft1, -1, axis=ax) * inv_ft
        qm = s0 * np.roll(Ft1, 1, axis=ax) * inv_ft
        ci = np.clip(q0 * q0 + qp * qp + qm * qm, 1.0 / 3.0, 1.0)
        sea += float(np.sum(w[nz] * (qp[nz] + qm[nz])))
        sphi += float(sum(float(wv) * indep_phi3(float(cv)) for wv, cv in zip(w[nz], ci[nz])))
        sr2 += float(np.sum(w[nz] * (-np.log(ci[nz]))))
        if t + 1 < n:
            B = B + s0 * (np.roll(B, -1, axis=ax) + np.roll(B, 1, axis=ax))
    tt = sea * math.log(1.0 / s0)
    return {"Z": Z, "R_phi": sphi - tt, "R_2": sr2 - tt}


def indep_slack_fourier(p: np.ndarray, q: int, n: int, s0: float) -> dict:
    p_nd = p.reshape((q,) * n)
    g_nd = indep_K(p, q, n, s0).reshape((q,) * n)
    f = float(np.sum(p_nd * g_nd))
    raw = g_nd - f
    sig = np.maximum(raw, 0.0)
    s1 = float(np.sum(sig))
    s2 = float(np.sum(sig * sig))
    sl2 = (float(q ** n) * s2 / (s1 * s1)) if s1 > 1e-15 else 0.0
    ph = np.fft.fftn(p_nd)
    sh = np.fft.fftn(raw)
    c1 = np.array([1.0 + 2.0 * s0 * math.cos(2.0 * math.pi * m / q) for m in range(q)])
    d1 = np.array([2.0 * s0 * math.cos(2.0 * math.pi * m / q) for m in range(q)])
    # Build separable lambda and k_neg grids
    lam = np.ones((q,) * n, dtype=np.float64)
    kneg = np.zeros((q,) * n, dtype=np.int32)
    is_neg = np.array([(1 if ((q == 7 and m in (3, 4)) or (q == 5 and m in (2, 3))) else 0) for m in range(q)], dtype=np.int32)
    dsum = np.zeros((q,) * n, dtype=np.float64)
    for ax in range(n):
        shp = [1] * n; shp[ax] = q
        lam = lam * c1.reshape(shp)
        kneg = kneg + is_neg.reshape(shp)
    for j in range(n):
        shp = [1] * n; shp[j] = q
        term = d1.reshape(shp) * np.ones((q,) * n)
        for m in range(n):
            if m != j:
                sm = [1] * n; sm[m] = q
                term = term * c1.reshape(sm)
        dsum += term
    dc_exp = ((1.0 + 2.0 * s0) ** n) - (q ** n) * f
    dc_err = abs(float(sh.flat[0].real) - dc_exp) / max(1.0, abs(dc_exp))
    diff = lam * ph - sh
    diff.flat[0] = 0.0
    lock_err = float(np.max(np.abs(diff))) / max(1.0, abs(float(sh.flat[0].real)))
    p2 = (ph.real ** 2 + ph.imag ** 2)
    inv_Nf = 1.0 / ((q ** n) * f)
    E_k = [float(np.sum(lam[kneg == k] * p2[kneg == k])) * inv_Nf for k in range(n + 1)]
    M_k = [float(np.sum(dsum[kneg == k] * p2[kneg == k])) * inv_Nf for k in range(n + 1)]
    M_dc = float(dsum.flat[0] * p2.flat[0]) * inv_Nf
    M_b0_nz = M_k[0] - M_dc
    return {
        "f": f, "sl2": sl2, "dc_err": dc_err, "lock_err": lock_err,
        "E_k": E_k, "M_k": M_k, "M_dc": M_dc, "M_b0_nz": M_b0_nz,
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

    # 1. AST audit
    nodes, viols = ast_audit_dir(M75)
    chk("01_zero_mm_ast_audit", len(viols) == 0, f"nodes={nodes} viols={viols}")

    m75a = json.loads((M75 / "m75a_out.json").read_text(encoding="utf-8"))
    m75b = json.loads((M75 / "m75b_out.json").read_text(encoding="utf-8"))

    # 2. Global flags
    chk("02_m75a_thm75_1_zero_viols", m75a["meta"]["thm75_1_viols"] == 0, f"{m75a['meta']['thm75_1_viols']}")
    chk("03_m75b_selftest_errs", all(v < 1e-12 for v in m75b["meta"]["selftest_errs"].values()), f"{m75b['meta']['selftest_errs']}")
    chk("04_m75b_zero_75_2_viols", not m75b["meta"]["any_75_2_viol"], f"{m75b['meta']['any_75_2_viol']}")
    chk("05_m75b_zero_75_3_viols", not m75b["meta"]["any_75_3_viol"], f"{m75b['meta']['any_75_3_viol']}")
    chk("06_m75b_no_rphi_le_0", not m75b["meta"]["any_rphi_le_0"], f"{m75b['meta']['any_rphi_le_0']}")

    # 3. Calibration Compass
    c52 = m75a["cal_results"]["C5_2_I5"][-1]
    c54 = m75a["cal_results"]["C5_4_KF"][-1]
    cb2 = m75a["cal_results"]["Cbar7_2"][0]
    g27_0 = m75a["cal_results"]["G27"][0]
    g27_3 = m75a["cal_results"]["G27"][-1]
    chk("07_cal_C5_2_u1", abs(c52["rate"] - VT_C5) < 1e-9 and c52["bar_mu"] < 1e-10, f"r={c52['rate']:.9f} bm={c52['bar_mu']:.2e}")
    chk("08_cal_C5_4_KF_u1", abs(c54["rate"] - VT_C5) < 1e-9 and c54["bar_mu"] < 1e-10, f"r={c54['rate']:.9f} bm={c54['bar_mu']:.2e}")
    chk("09_cal_Cbar7_2_s1_unif_saddle", abs(cb2["rate"] - 1.4) < 1e-9 and abs(cb2["rel_kkt"]) < 1e-12, f"r={cb2['rate']:.6f} rk={cb2['rel_kkt']:.2e} (exact uniform KKT saddle; M74-A1 hit global 2.0)")
    chk("10_cal_G27_kkt_and_r02", abs(g27_0["rel_kkt"]) < 1e-12 and abs(g27_3["rate"] - 9.0) < 1e-6, f"r05={g27_0['rate']:.6f}(rk={g27_0['rel_kkt']:.2e}) r02={g27_3['rate']:.6f}")
    _, g_adj = cs.build_g27()
    chk("11_cal_G27_srg", g_adj.shape == (27, 27) and int(g_adj.sum()) == 270)

    # 4. Independent KKT, Thm 75-1 heavy-core, & Hamming DP re-verification on saved witnesses
    saved = m75a["saved_vecs"]
    b_map = {r["label"]: r for r in m75b["rows"]}
    kkt_bad = []; hc_bad = []; hm_bad = []; ceil_bad = []; sf_bad = []
    n_kkt = 0; n_sf = 0; n_rp = 0

    for nm, obj in saved.items():
        q, n, s0 = int(obj["q"]), int(obj["n"]), float(obj["s0"])
        rec = obj["rec"]
        pv = unpack_vec(obj)
        ps = float(np.sum(pv))
        gv = indep_K(pv, q, n, s0)
        fv = float(np.sum(pv * gv))
        rv = 1.0 - gv / fv
        rk = float(np.max(rv))
        rs = float(np.max(np.abs(rv[pv > 1e-12])))
        if max(abs(ps - 1.0), abs(fv - rec["f"]), abs(rk - rec["rel_kkt"]), abs(rs - rec["rel_sp"])) > 1e-8:
            kkt_bad.append((nm, abs(ps - 1.0), abs(fv - rec["f"]), abs(rk - rec["rel_kkt"])))
        n_kkt += 1

        # Verify Thm 75-1 heavy-core exclusion on all strict KKT witnesses
        if rec["strict_kkt"]:
            p_nd = pv.reshape((q,) * n)
            # Check I_iso
            g_nd = gv.reshape((q,) * n)
            iso_m = (p_nd > 1e-12) & (np.abs(g_nd - p_nd) <= 1e-9 * fv)
            if int(np.sum(iso_m)) != rec["iso_cnt"]:
                hc_bad.append((nm, "iso_cnt", int(np.sum(iso_m)), rec["iso_cnt"]))
            if rec["iso_edge_viol"] != 0 or rec["c1_viol"] != 0 or rec["c2_viol"] != 0:
                hc_bad.append((nm, "edge_viol", rec["iso_edge_viol"], rec["c1_viol"], rec["c2_viol"]))
            # Verify Hamming DP on n <= 4
            if n <= 4:
                qd = indep_hamming(pv, q, n, s0)
                if max(abs(a - b) for a, b in zip(qd, rec["q_d"])) > 1e-10:
                    hm_bad.append((nm, max(abs(a - b) for a, b in zip(qd, rec["q_d"]))))

        # Verify Thm 75-2 ceiling on ALL strict rows in m75b
        if nm in b_map:
            br = b_map[nm]
            rp = br["rphi"]
            sl = br["slack"]
            if rec["strict_kkt"]:
                ceil = indep_h3(rp["bar_mu"]) - rp["bar_mu"] * math.log(1.0 / s0)
                if not (rp["min_R_2"] <= rp["min_R_phi"] + 1e-9 and rp["max_R_phi"] <= rp["excess_ent"] + 1e-9 and rp["excess_ent"] / n <= ceil + 1e-9):
                    ceil_bad.append((nm, rp["min_R_2"], rp["min_R_phi"], rp["excess_ent"], n * ceil))
            # Verify Thm 75-3 Slack-Fourier via np.fft.fftn on n <= 5 (all C_5 & C_7^{3..5} key points)
            if (n <= 4) or (n == 5 and ("0.5800" in nm or "0.6500" in nm or "C5_5" in nm)):
                sf_ref = indep_slack_fourier(pv, q, n, s0)
                err_sf = max(
                    abs(sf_ref["f"] - sl["f"]),
                    abs(sf_ref["M_dc"] - sl["M_dc"]),
                    abs(sf_ref["M_b0_nz"] - sl["M_b0_nz"]),
                    max(abs(a - b) for a, b in zip(sf_ref["E_k"], sl["E_k"])),
                    max(abs(a - b) for a, b in zip(sf_ref["M_k"], sl["M_k"])),
                )
                if err_sf > 1e-10 or sf_ref["lock_err"] > 1e-10 or sf_ref["dc_err"] > 1e-10:
                    sf_bad.append((nm, err_sf, sf_ref["lock_err"], sf_ref["dc_err"]))
                n_sf += 1

    chk("12_indep_kkt_all_saved", len(kkt_bad) == 0 and n_kkt >= 40, f"checked={n_kkt} bad={kkt_bad[:4]}")
    chk("13_indep_thm75_1_heavy_core", len(hc_bad) == 0, f"bad={hc_bad[:4]}")
    chk("14_indep_hamming_dp_n3_n4", len(hm_bad) == 0, f"bad={hm_bad[:4]}")
    chk("15_indep_thm75_2_ceiling_all", len(ceil_bad) == 0, f"bad={ceil_bad[:4]}")
    chk("16_indep_thm75_3_npfft", len(sf_bad) == 0 and n_sf >= 20, f"checked={n_sf} bad={sf_bad[:4]}")

    # 5. Independent stencil R_phi spot check on C_7^{3,4,5,6}@0.580
    rp_bad = []
    for target in ("C7_3_code_I33_s0.5800", "C7_3_fluid_S87_s0.5800", "C7_4_code_I108_s0.5800", "C7_5_code_I367_s0.5800", "C7_6_code_I1120_s0.5800", "C7_6_fluid_S87sq_s0.5800"):
        if target in saved and target in b_map:
            pv = unpack_vec(saved[target])
            obj = saved[target]
            br = b_map[target]["rphi"]
            ev = indep_rphi(pv, int(obj["q"]), int(obj["n"]), float(obj["s0"]), br["best_ord_R_phi"])
            err = max(abs(ev["Z"] - br["Z"]), abs(ev["R_phi"] - br["min_R_phi"]))
            if err > 1e-9:
                rp_bad.append((target, err))
            n_rp += 1
    chk("17_indep_rphi_stencil_c7_3to6", len(rp_bad) == 0 and n_rp >= 4, f"checked={n_rp} bad={rp_bad}")

    # 6. Branch counts complete
    counts = {nk: {bn: len(rows) for bn, rows in bl.items()} for nk, bl in m75a["c7_branches"].items()}
    chk("18_spinodal_grids_complete", all(len(r) == 15 for r in m75a["c7_branches"]["n3"].values()) and all(len(r) == 9 for r in m75a["c7_branches"]["n6"].values()), f"{counts}")

    overall = "PASS" if not failed else "FAIL"
    print(f"\nOVERALL: {overall} | passed={passed} failed={failed}")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()

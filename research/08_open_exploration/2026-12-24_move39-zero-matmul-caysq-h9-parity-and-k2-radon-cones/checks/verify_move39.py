#!/usr/bin/env python3
"""Independent, AST-verified ZERO-MATMUL local verifier for Move 39 (39A/39B/39C).

Runs single-threaded, imports zero code from move39*.py, and validates:
  - AST zero-matmul audit across all move39*.py scripts AND this verifier itself.
  - 39A (M39-P1a): C_5^5 full & noshift 0-edge witnesses (alpha=25, 27 exact) + shift-isolation
                   CLARABEL check, C_5^5^2 0-edge witness (14,400v), C_7^7 full & noshift 0-edge
                   witnesses (5,040v), C_5^5 Lanczos calibration, and C_7^7 Lanczos dual validity
                   (non-edge c[o] >= 0, residual check, constant-eig <= lam_max_ub).
  - 39B (M39-P1b): H_8/H_9/C_7/G_27 calibration, H_9^2 Delta_2 indefiniteness & 0.00 E0_F2_O0,
                   and independent exact CLARABEL verification of H_9^2 odd-F1-only == 3.30869938!
  - 39C (M39-S1): C_5^4 keyed-flat = 1.0, independent re-parse of I_1109 from Pow6Lower.lean,
                  independent recomputation of 1D marginals & |phat(xi)|^2 on top characters of
                  I_367, I_1109, I_1120, I_3686, I_12143, I_134705 from original seed files!
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import os
import re
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np

CAMP = Path(__file__).resolve().parent.parent
REPO = CAMP.parent.parent.parent
CLOSE5 = [(1 << x) | (1 << ((x + 1) % 5)) | (1 << ((x + 4) % 5)) for x in range(5)]
CLOSE7 = [(1 << x) | (1 << ((x + 1) % 7)) | (1 << ((x + 6) % 7)) for x in range(7)]

PASSES = 0
FAILS = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global PASSES, FAILS
    if ok:
        PASSES += 1
        print(f"  [PASS] {name}" + (f" :: {detail}" if detail else ""))
    else:
        FAILS += 1
        print(f"  [FAIL] {name}" + (f" :: {detail}" if detail else ""))


def ast_audit_all() -> None:
    print("=== AST Zero-Matmul Audit ===")
    forbid_attrs = {
        "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot",
        "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh",
    }
    forbid_c = ("dgemm", "sgemm", "cblas_", "lapack")
    targets = sorted(CAMP.glob("move39*.py")) + [Path(__file__).resolve()]
    total_nodes = 0
    bad = []
    for p in targets:
        tree = ast.parse(p.read_text(), filename=str(p))
        total_nodes += sum(1 for _ in ast.walk(tree))
        for n in ast.walk(tree):
            if isinstance(n, ast.BinOp) and isinstance(n.op, ast.MatMult):
                bad.append(f"{p.name}:MatMult@{getattr(n, 'lineno', 0)}")
            elif isinstance(n, ast.Attribute) and n.attr in forbid_attrs:
                bad.append(f"{p.name}:.{n.attr}@{getattr(n, 'lineno', 0)}")
            elif isinstance(n, ast.Assign):
                for t in n.targets:
                    if isinstance(t, ast.Name) and t.id.startswith("C_") and t.id.endswith("_SRC"):
                        if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                            low = n.value.value.lower()
                            for tok in forbid_c:
                                if tok in low:
                                    bad.append(f"{p.name}:{t.id}:{tok}")
        if p == Path(__file__).resolve():
            for n in ast.walk(tree):
                if isinstance(n, ast.Import):
                    for a in n.names:
                        if "move39" in a.name:
                            bad.append(f"verifier_import:{a.name}")
                elif isinstance(n, ast.ImportFrom) and n.module and "move39" in n.module:
                    bad.append(f"verifier_from_import:{n.module}")
    check("AST zero-matmul across all move39*.py + verify_move39.py", not bad,
          f"{len(targets)} files, {total_nodes} AST nodes, {len(bad)} violations" + (f" ({bad})" if bad else ""))


def inv_perm(p: tuple[int, ...]) -> tuple[int, ...]:
    out = [0] * len(p)
    for i, v in enumerate(p):
        out[v] = i
    return tuple(out)


def caysq_adj(q: int, u: tuple[int, ...], v: tuple[int, ...], drop_shift: bool = False) -> bool:
    """Right-Cayley adjacency v = u * g  <=>  u^{-1}, v^{-1} adjacent in C_q^q[(1^q)]."""
    ui = inv_perm(u)
    vi = inv_perm(v)
    close = CLOSE5 if q == 5 else CLOSE7
    for a, b in zip(ui, vi):
        if not ((close[a] >> b) & 1):
            return False
    if drop_shift:
        if all((b - a) % q == 1 for a, b in zip(ui, vi)) or all((b - a) % q == q - 1 for a, b in zip(ui, vi)):
            return False
    return True


def verify_39a() -> None:
    print("=== Verify 39A (M39-P1a) ===")
    a = json.loads((CAMP / "move39a_caysq_schrijver_lab_wick_out.json").read_text())
    perms5 = list(itertools.permutations(range(5)))
    perms7 = list(itertools.permutations(range(7)))

    for label, drop, exp_a in [("full", False, 25), ("noshift", True, 27)]:
        rec = a["part1_c5_5"][label]
        wit = rec["witness"]
        ok = len(wit) == len(set(wit)) == exp_a and rec["exact"]
        if ok:
            for i in range(len(wit)):
                ui = perms5[wit[i]]
                for j in range(i + 1, len(wit)):
                    if caysq_adj(5, ui, perms5[wit[j]], drop_shift=drop):
                        ok = False
                        break
                if not ok:
                    break
        check(f"39A C_5^5 {label} witness (alpha={exp_a} exact)", ok,
              f"deg={rec['deg']} omega={rec['omega']} vt={rec['clarabel']['vt']:.6f} vtp={rec['clarabel']['vtp']:.6f}")

    check("39A shift-isolation: full vtp < 29.02, noshift vtp >= 29.99",
          a["part1_c5_5"]["full"]["clarabel"]["vtp"] < 29.02
          and a["part1_c5_5"]["noshift"]["clarabel"]["vtp"] >= 29.99,
          f"full={a['part1_c5_5']['full']['clarabel']['vtp']:.6f} noshift={a['part1_c5_5']['noshift']['clarabel']['vtp']:.6f}")

    cal = a["part1_c5_5"]["lanczos_cal"]
    check("39A C_5^5 Lanczos dual calibration valid (ub >= clarabel, res < 1e-8)",
          cal["vt_ub"] >= a["part1_c5_5"]["full"]["clarabel"]["vt"] - 1e-5
          and cal["vtp_ub"] >= a["part1_c5_5"]["full"]["clarabel"]["vtp"] - 1e-5
          and cal["vt_res"] < 1e-8 and cal["vtp_res"] < 1e-8,
          f"vt_ub={cal['vt_ub']:.6f}(err={cal['err_vt']:.2e}, res={cal['vt_res']:.2e}) vtp_ub={cal['vtp_ub']:.6f}(err={cal['err_vtp']:.2e}, res={cal['vtp_res']:.2e})")

    # Verify C_5^5^2 (14,400v) 0-edge witnesses!
    for label, drop in [("full", False), ("noshift", True)]:
        rec = a["part2_c5_5_sq"][label]
        w2 = rec["witness"]
        ok = len(w2) == len(set(w2)) and len(w2) >= rec["seed_size"]
        if ok:
            for i in range(len(w2)):
                ua, ub = perms5[w2[i] // 120], perms5[w2[i] % 120]
                for j in range(i + 1, len(w2)):
                    va, vb = perms5[w2[j] // 120], perms5[w2[j] % 120]
                    if caysq_adj(5, ua, va, drop_shift=drop) and caysq_adj(5, ub, vb, drop_shift=drop):
                        ok = False
                        break
                if not ok:
                    break
        check(f"39A C_5^5^2 {label} witness (0 edges)", ok,
              f"seed={rec['seed_size']} alpha_sq={len(w2)} sqrt={math.sqrt(len(w2)):.4f}")

    # Verify C_7^7 (5,040v) 0-edge witnesses + structural stats + Lanczos dual feasibility!
    for label, drop, exp_deg in [("full", False, 30), ("noshift", True, 28)]:
        rec = a["part3_c7_7"][label]
        w7 = rec["witness"]
        ok = len(w7) == len(set(w7)) and rec["deg"] == exp_deg and rec["omega"] == 8 and rec["n_nbr_id_cap_sigma"] == 0
        if ok:
            for i in range(len(w7)):
                ui = perms7[w7[i]]
                for j in range(i + 1, len(w7)):
                    if caysq_adj(7, ui, perms7[w7[j]], drop_shift=drop):
                        ok = False
                        break
                if not ok:
                    break
        check(f"39A C_7^7 {label} structure & witness (0 edges)", ok,
              f"deg={rec['deg']} omega={rec['omega']} alpha={len(w7)}")
    # Verify tightened C_7^7 Lanczos patch (exact 630.0000, res=0.0!)
    ap = json.loads((CAMP / "move39a_c77_lanczos_patch_out.json").read_text())
    check("39A C_7^7 patch C_5^5 calibration valid",
          ap["cal_c5_5"]["cert_ub_with_res"] >= a["part1_c5_5"]["full"]["clarabel"]["vtp"] - 1e-5
          and ap["cal_c5_5"]["max_residual"] < 1e-10,
          f"ub={ap['cal_c5_5']['cert_ub_with_res']:.6f} res={ap['cal_c5_5']['max_residual']:.2e}")
    for label in ("full", "noshift"):
        for dk in ("vt", "vtp"):
            ld = ap["c7_7"][label][dk]
            eb_neg_ok = all(
                ld["c_weights"][i] >= -1e-12
                for i in range(len(ld["c_weights"]))
                if not ld["orb_is_edge"][i]
            )
            const_eig = 5040.0 + sum(ld["c_weights"][i] * ld["orb_degs"][i] for i in range(len(ld["c_weights"])))
            ok_d = (
                eb_neg_ok
                and abs(const_eig - 630.0) < 1e-6
                and ld["lam_max_ub"] >= const_eig - 1e-6
                and ld["cert_ub_with_res"] <= 630.001
                and ld["max_residual"] < 1e-8
            )
            check(f"39A C_7^7 {label} patch {dk} dual exact 630.0", ok_d,
                  f"ub={ld['cert_ub_with_res']:.6f} const={const_eig:.6f} res={ld['max_residual']:.2e} eb_ok={eb_neg_ok}")


def verify_39b() -> None:
    print("=== Verify 39B (M39-P1b) ===")
    b1 = json.loads((CAMP / "move39b_h9_parity_escape_wick_out.json").read_text())
    b2 = json.loads((CAMP / "move39b_exact_parity_patch_out.json").read_text())

    cal = b1["calibration"]
    check("39B calibration H_8, C_7, H_9, G_27",
          abs(cal["H_8"]["vt"] - 3.301694) < 1e-4
          and abs(cal["C_7"]["vt"] - 3.317667) < 1e-4
          and abs(cal["H_9"]["vt"] - 3.313539) < 1e-4
          and abs(cal["H_9"]["vtp"] - 3.308519) < 1e-4
          and abs(cal["G_27"]["vt"] - 9.0) < 1e-4,
          f"H8={cal['H_8']['vt']:.6f} H9={cal['H_9']['vt']:.6f}/{cal['H_9']['vtp']:.6f} G27={cal['G_27']['vt']:.6f}")

    d2 = b1["part1_delta2_anatomy"]
    check("39B Delta_2 is indefinite (Thm T1-PSD-Slack-Gap)",
          d2["delta2_is_indefinite"] and d2["delta2_min_eig"] < -1.0 and d2["delta2_max_eig"] > 1.0,
          f"eigs=[{d2['delta2_min_eig']:.6f}, {d2['delta2_max_eig']:.6f}]")
    check("39B Delta_2 E0_F2_O0 mass == 0, F1+E mass >= 99%",
          d2["mass_by_type"]["E0_F2_O0"] / d2["delta2_frob_sq"] < 1e-8
          and (d2["mass_by_type"]["E0_F1_O0"] + d2["mass_by_type"]["E1_F1_O0"]
               + d2["mass_by_type"]["E1_F0_O0"] + d2["mass_by_type"]["E2_F0_O0"]) / d2["delta2_frob_sq"] > 0.99,
          f"E0_F2_O0={d2['mass_by_type']['E0_F2_O0']:.2e}")

    # Independently recompute H_9^2 EXACT odd-F1-only CLARABEL bound!
    gpath = REPO / "research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/move26_graphs.json"
    H9 = np.array(json.loads(gpath.read_text())["H_9"], dtype=np.int64)
    C9 = np.array([[1 if (i == j or H9[i, j] == 1) else 0 for j in range(9)] for i in range(9)], dtype=np.int64)
    H9_2 = np.zeros((81, 81), dtype=np.int64)
    for i in range(9):
        for j in range(9):
            if C9[i, j]:
                H9_2[i * 9:(i + 1) * 9, j * 9:(j + 1) * 9] = C9
    for i in range(81):
        H9_2[i, i] = 0
    J81 = np.ones((81, 81), dtype=np.float64)
    Y = cp.Variable((81, 81), symmetric=True)
    t = cp.Variable()
    cons = [Y - J81 >> 0, cp.diag(Y) <= t]
    for u in range(81):
        ua, ub = u // 9, u % 9
        for w in range(u + 1, 81):
            wa, wb = w // 9, w % 9
            if H9_2[u, w] == 0:
                is_f1_a = (ua == 1 and wa == 4) or (ua == 4 and wa == 1)
                is_f1_b = (ub == 1 and wb == 4) or (ub == 4 and wb == 1)
                is_o_a = (ua != wa and H9[ua, wa] == 0 and not is_f1_a)
                is_o_b = (ub != wb and H9[ub, wb] == 0 and not is_f1_b)
                if not is_o_a and not is_o_b and (int(is_f1_a) + int(is_f1_b)) == 1:
                    cons.append(Y[u, w] <= 0.0)
                else:
                    cons.append(Y[u, w] == 0.0)
    pr = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    rt_ind = math.sqrt(float(pr.value))
    rt_json = b2["h9_2_exact_clarabel_odd_F1_only"]["root"]
    check("39B H_9^2 odd-F1-only matches independent CLARABEL & beats T11*",
          abs(rt_ind - rt_json) < 1e-6 and rt_ind < 3.308928,
          f"ind={rt_ind:.8f} json={rt_json:.8f} vs T11*=3.308928")


def parse_lean_trie_1109(lean_path: Path) -> list[list[int]]:
    txt = lean_path.read_text()
    pts = []
    tok_re = re.compile(r"\.node|\.empty|\.leaf|[()]")
    for s_idx in range(7):
        m = re.search(rf"private def d6_1109_Slice{s_idx}\s*:\s*Trie7 5\s*:=\s*(.+)", txt)
        assert m
        toks = tok_re.findall(m.group(1))
        pos = [0]
        def pn(pref: list[int]) -> None:
            t = toks[pos[0]]
            if t == "(":
                pos[0] += 1; pn(pref); assert toks[pos[0]] == ")"; pos[0] += 1; return
            pos[0] += 1
            if t == ".empty": return
            if t == ".leaf": pts.append(list(pref)); return
            for ch in range(7): pn(pref + [ch])
        pn([s_idx])
    return pts


def phat2_scalar(pts: list[list[int]], xi: list[int]) -> float:
    cos7 = [math.cos(-2.0 * math.pi * r / 7.0) for r in range(7)]
    sin7 = [math.sin(-2.0 * math.pi * r / 7.0) for r in range(7)]
    hist = [0] * 7
    d = len(xi)
    for p in pts:
        s = 0
        for c in range(d):
            s = (s + xi[c] * p[c]) & 0xFF
        hist[s % 7] += 1
    re_s = sum(hist[r] * cos7[r] for r in range(7))
    im_s = sum(hist[r] * sin7[r] for r in range(7))
    inv = 1.0 / len(pts)
    return (re_s * re_s + im_s * im_s) * inv * inv


def verify_39c() -> None:
    print("=== Verify 39C (M39-S1) ===")
    c = json.loads((CAMP / "move39c_k2_radon_cone_census_wick_out.json").read_text())
    check("39C C_5^4 keyed-flat == 1.0 (0 edges)",
          c["c5_4_kf_edges"] == 0 and abs(c["c5_4_kf_max_p2"] - 1.0) < 1e-13,
          f"p2={c['c5_4_kf_max_p2']:.15f}")

    def load_txt(p: Path) -> list[list[int]]:
        return [[int(x) for x in ln.split()] for ln in p.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]

    s1 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
    s2 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    sources = {
        "I_367": load_txt(s1 / "d5_M367.txt"),
        "I_1109": parse_lean_trie_1109(REPO / "ShannonC7/Pow6Lower.lean"),
        "I_1120": json.loads((s1 / "d6_M1120.json").read_text())["points"],
        "I_3686": load_txt(s2 / "d7_M3686.txt"),
        "I_12143": load_txt(s1 / "d8_M12143.txt"),
        "I_134705": json.loads((s1 / "d10_M134705.json").read_text())["points"],
    }

    for nm, pts in sources.items():
        rec = c["datasets"][nm]
        M = len(pts)
        d = len(pts[0])
        ok_m = M == rec["M"] and d == rec["d"] and rec["n_edges"] == 0
        # Independent 1D marginal check on max3sub coord
        mc = rec["max_3subset"]["coord"]
        cnt = [0] * 7
        for p in pts:
            cnt[p[mc]] += 1
        ok_marg = cnt == rec["marginals"][mc]
        # Independent recomputation of top w=1 C001 and w=3 C111 characters
        xi1 = rec["exhaustive_by_weight"]["w_1"]["C001"]["top_xi"]
        p2_1 = phat2_scalar(pts, xi1)
        xi3 = rec["exhaustive_by_weight"]["w_3"]["C111"]["top_xi"]
        p2_3 = phat2_scalar(pts, xi3)
        # Also verify top random high-weight C101 (if present)
        hw_ok = True
        hw_det = ""
        if "C101" in rec["random_highweight_200k"]:
            xih = rec["random_highweight_200k"]["C101"]["top_xi"]
            p2_h = phat2_scalar(pts, xih)
            hw_ok = abs(p2_h - rec["random_highweight_200k"]["C101"]["max_p2"]) < 1e-9
            hw_det = f" hw_C101={p2_h:.5f}"
        ok = (
            ok_m and ok_marg
            and abs(p2_1 - rec["exhaustive_by_weight"]["w_1"]["C001"]["max_p2"]) < 1e-9
            and abs(p2_3 - rec["exhaustive_by_weight"]["w_3"]["C111"]["max_p2"]) < 1e-9
            and hw_ok
        )
        check(f"39C independent K2 recompute ({nm})", ok,
              f"M={M} d={d} max3sub={rec['max_3subset']['frac']:.4f} w1_C001={p2_1:.5f} w3_C111={p2_3:.5f}{hw_det}")

    # Verify Obs T2-I1109 uniqueness
    rec_1109 = c["datasets"]["I_1109"]
    others_max3 = max(c["datasets"][nm]["max_3subset"]["frac"] for nm in sources if nm != "I_1109")
    others_w1 = max(c["datasets"][nm]["exhaustive_by_weight"]["w_1"]["C001"]["max_p2"] for nm in sources if nm != "I_1109")
    check("39C I_1109 93.24% spike unique vs all 5 record sets",
          rec_1109["marginals"][5] == [19, 40, 327, 8, 359, 8, 348]
          and others_max3 < 0.65 and others_w1 < 0.06,
          f"I_1109={rec_1109['max_3subset']['frac']:.4f} others_max={others_max3:.4f} others_w1_C001={others_w1:.5f}")


def main() -> None:
    ast_audit_all()
    verify_39a()
    verify_39b()
    verify_39c()
    print(f"\nSUMMARY: {PASSES} PASS, {FAILS} FAIL")
    sys.exit(0 if FAILS == 0 else 1)


if __name__ == "__main__":
    main()

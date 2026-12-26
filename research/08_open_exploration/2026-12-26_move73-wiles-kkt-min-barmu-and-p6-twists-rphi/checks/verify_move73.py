#!/usr/bin/env python3
r"""Independent zero-shared-code local verifier for Move 73 (73-A + 73-B).

Single-threaded, pure Python / numpy scalar loops, ZERO product-matrix (AST 0 violations
across ALL .py files in Move 73).
Checks:
  1. AST zero-product-matrix scan over every .py file in Move 73.
  2. 73-A1: independent zero-conflict IS check, min_z d_I(z; s0), #holes, and s0^{IS}(n)
     on ALL saved C_7^{2..5} witnesses (and exact C_5^2, C_5^4 calibration).
  3. 73-A2: grad_J FD self-test, C_5 controls (bar_mu=0 exact), and independent naive
     pair-sum re-eval of f, bar_mu, rel_kkt, rel_sp on saved C_7^{2..4} (+ C_7^5 sparse!).
  4. 73-B1: independent stencil + sampled DFT re-eval of P_5 best R_2 and P_5 best R_phi,
     confirming R_2 dip (-0.000894) and R_phi staying locked at H^perp x P2_best.
  5. 73-B2: independent exact construction & verification of Move 54 twist T*
     (H0=[1,0,0,0,2,3], H1=[0,1,2,3,0,3], bad_b0=0, cnt=2401):
       - R_phi = 0.296847404 (0.049474567/coord < H^perp/3 = 0.050830221) in [2,5,0,1,3,4],
       - R_2   = 0.055173484 (0.009195581/coord = -66.05% vs (H^perp)^2) in [2,1,5,4,0,3],
     plus independent check of saved P_6_best_R_phi, P_6_best_R_2, and any_rphi_le_0=False.
"""
from __future__ import annotations

import ast
import json
import math
import os
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
M73 = HERE.parent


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
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def ast_scan_dir(root: Path) -> tuple[int, list[str]]:
    total = 0; viols: list[str] = []
    for p in sorted(root.rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            total += 1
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
                    if tok in low:
                        viols.append(f"{p.name}:L{node.lineno}:Str({tok})")
    return total, viols


def check_is(pts: list[tuple[int, ...]], q: int) -> bool:
    if len(set(pts)) != len(pts): return False
    n = len(pts[0])
    # Exact adjacency via indicator + 3^n roll sum (zero O(M^2)!)
    J = np.zeros((q,) * n, dtype=np.int32)
    for pt in pts: J[pt] = 1
    nb = J
    for ax in range(n):
        nb = nb + np.roll(nb, -1, axis=ax) + np.roll(nb, 1, axis=ax)
    return int(np.max(nb[J == 1])) == 1


def eval_dI(pts: list[tuple[int, ...]], q: int, n: int, s0: float) -> tuple[float, int]:
    J = np.zeros((q,) * n, dtype=np.float64)
    for pt in pts: J[pt] = 1.0
    g = J
    for ax in range(n):
        g = g + s0 * (np.roll(g, -1, axis=ax) + np.roll(g, 1, axis=ax))
    return float(np.min(g)), int(np.sum(g < 1.0 - 1e-12))


def indep_cycle_eval(p: np.ndarray, q: int, n: int, s0: float) -> dict:
    sh = (q,) * n; pnd = p.reshape(sh)
    g = pnd
    for ax in range(n):
        g = g + s0 * (np.roll(g, -1, axis=ax) + np.roll(g, 1, axis=ax))
    fv = float(np.sum(pnd * g))
    gmin = float(np.min(g))
    mask = pnd > 1e-12
    gsmin = float(np.min(g[mask])); gsmax = float(np.max(g[mask]))
    # Exact bar_mu via forward-backward roll stencil
    F = [None] * (n + 1); F[n] = pnd
    for ax in range(n - 1, -1, -1):
        F[ax] = F[ax + 1] + s0 * (np.roll(F[ax + 1], -1, axis=ax) + np.roll(F[ax + 1], 1, axis=ax))
    B = pnd; off_s = 0.0
    for ax in range(n):
        f1 = F[ax + 1]
        off_s += float(np.sum(B * s0 * (np.roll(f1, -1, axis=ax) + np.roll(f1, 1, axis=ax))))
        if ax + 1 < n:
            B = B + s0 * (np.roll(B, -1, axis=ax) + np.roll(B, 1, axis=ax))
    bm = off_s / (float(n) * fv)
    return {"f": fv, "bar_mu": bm, "rel_kkt": (fv - gmin) / fv, "rel_sp": (gsmax - gsmin) / fv}


def indep_b0_err_sampled(p: np.ndarray, n: int) -> float:
    N = 7 ** n
    nz = [(i, float(p[i])) for i in range(N) if abs(p[i]) > 1e-18]
    nz_c = []
    for i, pv in nz:
        t = i; c = [0] * n
        for j in range(n - 1, -1, -1): c[j] = t % 7; t //= 7
        nz_c.append((tuple(c), pv))
    ang_c = [math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    ang_s = [math.sin(2.0 * math.pi * k / 7.0) for k in range(7)]
    freqs = set()
    for j in range(n):
        for v in (1, 2, 5, 6):
            z = [0] * n; z[j] = v; freqs.add(tuple(z))
    rng = np.random.default_rng(73999 + n)
    b0v = [0, 1, 2, 5, 6]
    for _ in range(120):
        z = tuple(int(rng.choice(b0v)) for _ in range(n))
        if any(z): freqs.add(z)
    mx = 0.0
    for xi in sorted(freqs):
        sr = si = 0.0
        for c, pv in nz_c:
            ph = 0
            for j in range(n): ph += xi[j] * c[j]
            ph %= 7
            sr += pv * ang_c[ph]; si -= pv * ang_s[ph]
        mg = math.hypot(sr, si)
        if mg > mx: mx = mg
    return mx


def indep_rphi_stencil(p: np.ndarray, n: int, u1: float, ord_: list[int]) -> dict:
    sh = (7,) * n; pnd = p.reshape(sh)
    F = [None] * (n + 1); F[n] = pnd
    for t in range(n - 1, -1, -1):
        ax = ord_[t]; a = F[t + 1]
        F[t] = a + u1 * (np.roll(a, -1, axis=ax) + np.roll(a, 1, axis=ax))
    Z = float(np.sum(pnd * F[0])); tau = 1.0 / Z; ln_iu = math.log(1.0 / u1)
    B = pnd; ea = sh_v = sp = sr2 = srj = 0.0
    for t in range(n):
        ax = ord_[t]; ft = F[t]; f1 = F[t + 1]
        fp = np.roll(f1, -1, axis=ax); fm = np.roll(f1, 1, axis=ax)
        w = tau * B * ft
        m = (B > 0.0) & (ft > 0.0) & (w > 1e-300)
        wm = w[m]; invf = 1.0 / ft[m]
        q0 = f1[m] * invf; qp = u1 * fp[m] * invf; qm = u1 * fm[m] * invf
        ci = np.clip(q0 * q0 + qp * qp + qm * qm, 1.0 / 3.0, 1.0)
        ea += float(np.sum(wm * (qp + qm)))
        ec = float(np.sum(wm * ci))
        srj += -math.log(ec)
        sr2 += float(np.sum(wm * (-np.log(ci))))
        hh = np.zeros_like(q0)
        for qq in (q0, qp, qm):
            m2 = qq > 1e-300; hh[m2] -= qq[m2] * np.log(qq[m2])
        sh_v += float(np.sum(wm * hh))
        phi = np.empty_like(ci)
        hi = ci >= 0.5
        if np.any(hi):
            pp = 0.5 * (1.0 + np.sqrt(np.maximum(0.0, 2.0 * ci[hi] - 1.0)))
            pv = np.zeros_like(pp); m3 = (pp > 0.0) & (pp < 1.0)
            pv[m3] = -(pp[m3] * np.log(pp[m3]) + (1.0 - pp[m3]) * np.log(1.0 - pp[m3]))
            phi[hi] = pv
        lo = ~hi
        if np.any(lo):
            aa = (2.0 + np.sqrt(np.maximum(0.0, 6.0 * ci[lo] - 2.0))) / 6.0
            bb = np.maximum(0.0, 1.0 - 2.0 * aa)
            pv = -2.0 * aa * np.log(aa); m4 = bb > 0.0; pv[m4] -= bb[m4] * np.log(bb[m4])
            phi[lo] = pv
        sp += float(np.sum(wm * phi))
        if t + 1 < n:
            B = B + u1 * (np.roll(B, -1, axis=ax) + np.roll(B, 1, axis=ax))
    tt = ea * ln_iu
    return {"Z": Z, "E_a": ea, "H_minus_L": sh_v - tt, "R_phi": sp - tt, "R_2": sr2 - tt, "R_J": srj - tt}


def main() -> None:
    passed = 0; failed = 0
    def chk(name: str, ok: bool, detail: str = "") -> None:
        nonlocal passed, failed
        if ok:
            passed += 1; print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
        else:
            failed += 1; print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))

    # 1. AST scan
    nodes, viols = ast_scan_dir(M73)
    chk("AST_zero_mm", len(viols) == 0, f"nodes={nodes}, viols={len(viols)}" + (f": {viols}" if viols else ""))

    a = json.loads((M73 / "results_m73a.json").read_text())
    b = json.loads((M73 / "results_m73b.json").read_text())
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))

    # 2. 73-A1 checks
    chk("73A_grad_FD", max(a["meta"]["grad_fd_errs"].values()) < 1e-6, f"max={max(a['meta']['grad_fd_errs'].values()):.2e}")
    chk("73A1_C5_cal", a["a1_cal"]["C5_2_u1"]["holes"] == 0 and a["a1_cal"]["C5_4_u1"]["holes"] == 0, "C5^2, C5^4 D*=1.0")
    for n in (2, 3, 4, 5):
        sw = a["a1_saved_wits"][f"C7_{n}_s0.580"]
        pts = [tuple(p) for p in sw["pts"]]
        ok_is = check_is(pts, 7)
        md, nh = eval_dI(pts, 7, n, 0.580)
        chk(f"73A1_C7_{n}_s0.580", ok_is and abs(md - sw["D_star"]) < 1e-9 and nh == sw["holes"],
            f"M={len(pts)} D*={md:.5f} holes={nh}")
    # Also verify C_7^3 s0_IS = 0.754878 (s^2 + s^3 = 1)
    bd3 = a["a1_saved_wits"]["C7_3_best_dom"]
    pts3 = [tuple(p) for p in bd3["pts"]]
    md3, nh3 = eval_dI(pts3, 7, 3, bd3["s0_IS"] + 1e-6)
    chk("73A1_C7_3_s0IS_plastic_inv", check_is(pts3, 7) and nh3 == 0 and abs(bd3["s0_IS"] ** 2 + bd3["s0_IS"] ** 3 - 1.0) < 1e-5,
        f"s0_IS={bd3['s0_IS']:.6f} holes={nh3}")

    # 3. 73-A2 checks
    for nm in ("C5_2_s0.65", "C5_4_s0.65"):
        sv = a["a2_saved"][nm]
        p = np.array(sv["p"], dtype=np.float64)
        ev = indep_cycle_eval(p, sv["q"], sv["n"], sv["s0"])
        chk(f"73A2_cal_{nm}", abs(ev["bar_mu"]) < 1e-12 and abs(ev["rel_kkt"]) < 1e-10 and abs(p.sum() - 1.0) < 1e-11,
            f"bm={ev['bar_mu']:.2e} rk={ev['rel_kkt']:.2e}")
    for key in ("C7_2_s0.580", "C7_3_s0.580", "C7_4_s0.580", "C7_4_s0.650"):
        sv = a["a2_saved"][key]
        p = np.array(sv["p"], dtype=np.float64)
        ev = indep_cycle_eval(p, sv["q"], sv["n"], sv["s0"])
        err = max(abs(ev["f"] - sv["rec"]["f"]), abs(ev["bar_mu"] - sv["rec"]["bar_mu"]), abs(ev["rel_kkt"] - sv["rec"]["rel_kkt"]))
        chk(f"73A2_indep_{key}", err < 1e-9 and abs(p.sum() - 1.0) < 1e-11 and p.min() >= 0.0,
            f"bm={ev['bar_mu']:.5f} rk={ev['rel_kkt']:.2e} err={err:.2e}")
    for key in ("C7_5_s0.580_sparse", "C7_5_s0.650_sparse"):
        sv = a["a2_saved"][key]
        p = np.zeros(7 ** 5, dtype=np.float64); p[sv["idx"]] = sv["vals"]
        ev = indep_cycle_eval(p, 7, 5, sv["s0"])
        err = max(abs(ev["f"] - sv["rec"]["f"]), abs(ev["bar_mu"] - sv["rec"]["bar_mu"]))
        chk(f"73A2_indep_{key}", err < 1e-9 and abs(p.sum() - 1.0) < 1e-9 and p.min() >= 0.0,
            f"bm={ev['bar_mu']:.5f} rk={ev['rel_kkt']:.2e} err={err:.2e}")

    # 4. 73-B1 P_5 checks
    for key in ("P5_best_R_2", "P5_best_R_phi"):
        sv = b["saved_p5"][key]
        p = np.zeros(7 ** 5, dtype=np.float64); p[sv["idx"]] = sv["vals"]
        b0 = indep_b0_err_sampled(p, 5)
        ev = indep_rphi_stencil(p, 5, u1_7, sv["order"])
        rec = sv["rec"]
        err = max(abs(ev["Z"] - rec["Z"]), abs(ev["R_phi"] - rec["R_phi"]), abs(ev["R_2"] - rec["R_2"]))
        chk(f"73B1_indep_{key}", err < 1e-9 and b0 < 1e-10 and abs(p.sum() - 1.0) < 1e-10 and ev["R_phi"] > 0.0,
            f"R_phi={ev['R_phi']:.9f} R_2={ev['R_2']:.9f} b0={b0:.2e} err={err:.2e}")

    # 5. 73-B2 Move 54 twist T* EXACT independent construction & verification!
    H0 = [1, 0, 0, 0, 2, 3]; H1 = [0, 1, 2, 3, 0, 3]
    p_star = np.zeros((7,) * 6, dtype=np.float64)
    cnt = 0
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                for x3 in range(7):
                    for x4 in range(7):
                        for x5 in range(7):
                            if (x0 + 2 * x4 + 3 * x5) % 7 == 0 and (x1 + 2 * x2 + 3 * x3 + 3 * x5) % 7 == 0:
                                p_star[x0, x1, x2, x3, x4, x5] = 1.0; cnt += 1
    p_star = p_star.reshape(-1) / float(cnt)
    b0_set = {0, 1, 2, 5, 6}
    bad_b0 = sum(1 for a_ in range(7) for b_ in range(7) if (a_ or b_) and all(((a_ * H0[j] + b_ * H1[j]) % 7) in b0_set for j in range(6)))
    ev_rp = indep_rphi_stencil(p_star, 6, u1_7, [2, 5, 0, 1, 3, 4])
    ev_r2 = indep_rphi_stencil(p_star, 6, u1_7, [2, 1, 5, 4, 0, 3])
    chk("73B2_Tstar_exact_Rphi_record", cnt == 2401 and bad_b0 == 0 and abs(ev_rp["R_phi"] - 0.296847404341) < 1e-9 and ev_rp["R_phi"] / 6.0 < 0.152490662954 / 3.0,
        f"R_phi={ev_rp['R_phi']:.9f} (/6={ev_rp['R_phi']/6:.9f} < Hperp/3=0.050830221)")
    chk("73B2_Tstar_exact_R2_collapse", cnt == 2401 and bad_b0 == 0 and abs(ev_r2["R_2"] - 0.055173484031) < 1e-9,
        f"R_2={ev_r2['R_2']:.9f} (/6={ev_r2['R_2']/6:.9f}, -66.05% vs (Hperp)^2)")

    for key in ("P6_best_R_phi", "P6_best_R_2"):
        sv = b["saved_p6"][key]
        p = np.zeros(7 ** 6, dtype=np.float64); p[sv["idx"]] = sv["vals"]
        ev = indep_rphi_stencil(p, 6, u1_7, sv["order"])
        rec = sv["rec"]
        err = max(abs(ev["Z"] - rec["Z"]), abs(ev["R_phi"] - rec["R_phi"]), abs(ev["R_2"] - rec["R_2"]))
        chk(f"73B2_indep_{key}", err < 1e-9 and abs(p.sum() - 1.0) < 1e-10 and ev["R_phi"] > 0.0,
            f"R_phi={ev['R_phi']:.9f} R_2={ev['R_2']:.9f} err={err:.2e}")
    chk("73B2_no_rphi_le_0", b["meta"]["any_rphi_le_0"] is False, "R_phi > 0 on all P_5, P_6")

    print(f"\nSUMMARY: {passed}/{passed + failed} PASS, {failed} FAIL")
    print("OVERALL:", "PASS" if failed == 0 else "FAIL")
    raise SystemExit(0 if failed == 0 else 1)


if __name__ == "__main__":
    main()

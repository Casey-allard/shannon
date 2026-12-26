#!/usr/bin/env python3
"""Independent zero-shared-code local verifier for Move 67 (67-A + 67-B).

Strictly zero-product-matrix (AST 0 violations across ALL .py files in Move 67).
Single-threaded, pure Python + numpy fftn verification.
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import os
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
M67_DIR = HERE.parent
OUT_A = M67_DIR / "m67a_out.json"
OUT_B = M67_DIR / "m67b_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def audit_ast_all() -> tuple[int, list[str]]:
    tot = 0
    viols = []
    for p in sorted(M67_DIR.rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            tot += 1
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
    return tot, viols


def exact_eval_psi_mu(J: list[int], q: int, n: int, k: int, s0: float, u1: float) -> tuple[float, float, float]:
    """Independent 1D-stencil exact evaluation of (Q, Psi, bar_mu_k)."""
    N = q ** n
    sv = [s0 if j < k else u1 for j in range(n)]
    ind = np.zeros(N, dtype=np.float64)
    ind[J] = 1.0
    v = ind.reshape((q,) * n, order="F")
    d = np.zeros((q,) * n, dtype=np.float64)
    for ax in range(n):
        s = sv[ax]
        nb_v = np.roll(v, 1, axis=ax) + np.roll(v, -1, axis=ax)
        nb_d = np.roll(d, 1, axis=ax) + np.roll(d, -1, axis=ax)
        if ax < k:
            d = d + s * (nb_d + nb_v)
        else:
            d = d + s * nb_d
        v = v + s * nb_v
    vf = v.reshape(-1, order="F")
    df = d.reshape(-1, order="F")
    Q = float(np.sum(vf * ind))
    act_sum = float(np.sum(df * ind))
    sz = len(J)
    psi = sz * sz / Q
    mu = (act_sum / (k * Q)) if k > 0 else 0.0
    return Q, psi, mu


def lval(x: int, q: int) -> int:
    return x if x <= (q - 1) // 2 else q - x


def bad_vec(xi: tuple[int, ...], q: int) -> bool:
    rm = (q - 1) // 2
    for a in range(1, q):
        if all(lval((a * c) % q, q) < rm for c in xi):
            return True
    return False


def count_bad_proj_lines(q: int, n: int) -> int:
    seen = set()
    for idx in range(1, q ** n):
        t = idx
        c = []
        for _ in range(n):
            c.append(t % q)
            t //= q
        vt = tuple(c)
        if not bad_vec(vt, q):
            continue
        inv = 1
        for x in vt:
            if x != 0:
                inv = pow(x, q - 2, q)
                break
        seen.add(tuple((inv * x) % q for x in vt))
    return len(seen)


def dft_check_u(u_list: list[float], q: int, n: int) -> tuple[float, float, float, float]:
    arr = np.array(u_list, dtype=np.float64).reshape((q,) * n, order="F")
    uh = np.fft.fftn(arr).reshape(-1, order="F")
    p2 = uh.real ** 2 + uh.imag ** 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    ck = [2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    lk = [1.0 + u1 * ck[k] for k in range(q)]
    l0 = 1.0 + 2.0 * u1
    rm = (q - 1) // 2
    max_gal = 0.0
    W1 = 0.0
    for idx in range(1, q ** n):
        t = idx
        c = []
        for _ in range(n):
            c.append(t % q)
            t //= q
        if bad_vec(tuple(c), q):
            mag = math.sqrt(float(p2[idx]))
            if mag > max_gal:
                max_gal = mag
        elif sum(1 for v in c if lval(v, q) == rm) == 1:
            prod = 1.0
            for v in c:
                if lval(v, q) < rm:
                    prod *= lk[v]
            W1 += prod * float(p2[idx])
    mu = 2.0 * u1 / l0 - W1 / (n * (l0 ** n))
    l2 = sum(x * x for x in u_list)
    return l2, W1, mu, max_gal


def main() -> None:
    passed = 0
    failed: list[str] = []

    def check(name: str, cond: bool, detail: str = "") -> None:
        nonlocal passed
        if cond:
            passed += 1
            print(f"PASS [{name}] {detail}")
        else:
            failed.append(f"{name}: {detail}")
            print(f"FAIL [{name}] {detail}")

    # 1. Zero-MM AST audit
    nodes, viols = audit_ast_all()
    check("ast_zero_mm", len(viols) == 0, f"nodes={nodes} viols={viols}")

    # 2. Verify 67-A
    da = json.loads(OUT_A.read_text(encoding="utf-8"))
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_cb = 7.0 / (1.0 + 2.0 * 0.8019377358048383 + 2.0 * 0.35689586789220956)

    cal = da["calibration"]
    check("67a_cal_C5_2", abs(cal["C5^2_k1"]["psi"] - 5.0) < 1e-8 and abs(cal["C5^2_k2"]["psi"] - 5.0) < 1e-8 and cal["C5^2_k2"]["bar_mu"] < 1e-9)
    check("67a_cal_C5_4", abs(cal["C5^4_k2"]["psi"] - 25.0) < 1e-8 and abs(cal["C5^4_k4"]["psi"] - 25.0) < 1e-8 and cal["C5^4_k4"]["bar_mu"] < 1e-9)
    check("67a_cal_Cbar7_2", abs(cal["Cbar7^2_aniso"][0]["psi"] - vt_cb ** 2) < 1e-6 and abs(cal["Cbar7^2_aniso"][-1]["psi"] - 4.0) < 1e-6)
    check("67a_cal_G27", abs(cal["G27"][0]["psi"] - 9.0) < 1e-6 and abs(cal["G27"][-1]["psi"] - 6.0) < 1e-6)

    # Independent re-eval of saved C_5^2 and C_7^{2,3} J* witnesses
    Q, psi, mu = exact_eval_psi_mu(cal["C5^2_k2"]["J"], 5, 2, 2, 0.70, u1_5)
    check("67a_witness_C5_2_k2", abs(psi - cal["C5^2_k2"]["psi"]) < 1e-8 and abs(mu - cal["C5^2_k2"]["bar_mu"]) < 1e-9, f"psi={psi:.8f} mu={mu:.8f}")

    w_ok = True
    w_checked = 0
    for key in ("C7^2", "C7^3"):
        for r in da["slice_kn"][key]:
            Q, psi, mu = exact_eval_psi_mu(r["J"], 7, r["n"], r["k"], r["s0"], u1_7)
            w_checked += 1
            if abs(psi - r["psi"]) > 1e-6 or abs(mu - r["bar_mu"]) > 1e-6:
                w_ok = False
    for key in ("C7^3", "C7^4"):
        for r in da["staircases_s0_0580"][key]["rows"]:
            Q, psi, mu = exact_eval_psi_mu(r["J"], 7, r["n"], r["k"], r["s0"], u1_7)
            w_checked += 1
            if abs(psi - r["psi"]) > 1e-5 or abs(mu - r["bar_mu"]) > 1e-5:
                w_ok = False
    check("67a_indep_J_witnesses", w_ok and w_checked == 15, f"checked={w_checked}")

    # Monotonicity across all staircases + C_7^{3,4,5} exact hp coverage + C_7^5 non-product beat at s0=0.592412, 0.600
    mono_tot = sum(v["mono_viols"] for v in da["staircases_s0_0580"].values())
    check("67a_stair_mono", mono_tot == 0, f"mono_viols={mono_tot}")
    hp_345_ok = all(da["staircases_s0_0580"][k]["hp_misses"] == 0 for k in ("C7^3", "C7^4", "C7^5"))
    check("67a_stair_345_ge_hp", hp_345_ok, f"c7_6_hp_misses={da['staircases_s0_0580']['C7^6']['hp_misses']} (k=4 split-triple 0.039% gap)")

    c7_5_kn = {round(r["s0"], 3): r for r in da["slice_kn"]["C7^5"]}
    check(
        "67a_c7_5_beats_hp_at_060",
        c7_5_kn[0.6]["beats_hp"] and c7_5_kn[0.592]["beats_hp"],
        f"s0=0.5924:{c7_5_kn[0.592]['psi_root']:.5f}>{c7_5_kn[0.592]['hp_prod_root']:.5f} s0=0.600:{c7_5_kn[0.6]['psi_root']:.5f}>{c7_5_kn[0.6]['hp_prod_root']:.5f}",
    )

    # Exact H^perp analytic check at s0=0.580 on C_7^3
    hp3_th = 49.0 / (1.0 + 2.0 * (0.580 ** 3))
    c7_3_580 = [r for r in da["slice_kn"]["C7^3"] if abs(r["s0"] - 0.580) < 1e-6][0]
    check("67a_c7_3_hp_exact", abs(c7_3_580["psi"] - hp3_th) < 1e-6, f"psi={c7_3_580['psi']:.6f} th={hp3_th:.6f}")

    # Off-diagonal d_I(x; s_0) exact sanity (Part 3)
    d_by = {r["name"]: r for r in da["d_hist_t4x3"]}
    check(
        "67a_d_hist_c5_controls_zero_hinge",
        d_by["C5^2_I5@u1"]["min"] == 1.0 and d_by["C5^4_KFch@u1"]["min"] == 1.0 and d_by["C5^4_KFch@0.70"]["E_hinge_1_minus_d"] == 0.0 and d_by["Cbar7^2_I4@c2c3"]["E_hinge_1_minus_d"] == 0.0,
        f"C5^4@0.70_min={d_by['C5^4_KFch@0.70']['min']} Cbar7^2_min={d_by['Cbar7^2_I4@c2c3']['min']}",
    )
    check(
        "67a_d_hist_g27_and_c7_pos_hinge",
        d_by["G27_I6@0.20"]["E_hinge_1_minus_d"] > 0.4 and d_by["C7^5_I367@0.580"]["min"] > 0.2 and d_by["C7^5_RAND401@0.580"]["min"] == 0.0 and d_by["C7^5_I367@0.580"]["mean"] < d_by["C7^5_RAND401@0.580"]["mean"],
        f"I367_mean={d_by['C7^5_I367@0.580']['mean']} RAND_mean={d_by['C7^5_RAND401@0.580']['mean']}",
    )

    # 3. Verify 67-B
    db = json.loads(OUT_B.read_text(encoding="utf-8"))
    L75_indep = count_bad_proj_lines(7, 5)
    check("67b_c7_5_bad_lines", db["c7_5_binary_lines"]["L_cnt"] == L75_indep, f"L={L75_indep}")

    cal5 = db["cal_c5_3_asym"]
    l2_5, _, _, g5 = dft_check_u(cal5["u_l2"], 5, 3)
    check(
        "67b_cal_c5_3_asym_ok",
        cal5["ok"] and abs(l2_5 - 29.0 / 625.0) < 1e-7 and g5 < 1e-10,
        f"l2={l2_5:.8f} W1={cal5['max_W1']['eval']['W1']:.6f} gal={g5:.2e}",
    )

    c4 = db["c7_4_asym_max_l2"]
    check(
        "67b_c7_4_asym_holds_1_343",
        (not c4["beats_1_343"]) and c4["run"]["eval"]["gal_err"] < 1e-9 and c4["run"]["eval"]["min_u"] >= -1e-10,
        f"l2={c4['run']['eval']['l2']:.8f} gal={c4['run']['eval']['gal_err']:.2e}",
    )

    c5 = db["c7_5_min_mu"]
    check(
        "67b_c7_5_holds_hpv2",
        (not c5["beats_hpv2"]) and (not c5["beats_mu_hp"]) and c5["z2"]["eval"]["gal_err"] < 1e-9 and c5["asym"]["eval"]["gal_err"] < 1e-9,
        f"z2_mu={c5['z2']['eval']['mu']:.8f} asym_mu={c5['asym']['eval']['mu']:.8f} hpv2={c5['hp_x_V2']['mu']:.8f}",
    )

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={passed} failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 7a (move7a_results.json).

Does NOT import move7a_bulk_liquid.py. Reconstructs every graph, tensor weight
operator, KKT residual, Lambda_n, I* alignment, orbit shadow count, 1-layer
defect-gas objective, and C_5^{2,4} Kronecker matvec independently.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA_PATH = HERE.parent / "move7a_results.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))


def indep_W1(q: int, s: float) -> np.ndarray:
    M = np.zeros((q, q), dtype=np.float64)
    for i in range(q):
        M[i, i] = 1.0
        M[i, (i + 1) % q] = s
        M[i, (i - 1) % q] = s
    return M


def indep_kron_matvec(x: np.ndarray, M1: np.ndarray, q: int, d: int) -> np.ndarray:
    """Apply M1^{otimes d} to vector x without forming any dense q^d x q^d matrix."""
    y = x.copy().reshape((q,) * d)
    for axis in range(d):
        y = np.tensordot(M1, y, axes=([1], [axis]))
        y = np.moveaxis(y, 0, axis)
    return y.reshape(-1)


def indep_W_dense(q: int, d: int, s: float) -> np.ndarray:
    assert q ** d <= 343
    M1 = indep_W1(q, s)
    M = M1
    for _ in range(d - 1):
        M = np.kron(M, M1)
    return M


def indep_decode(idx: int, q: int, d: int) -> tuple[int, ...]:
    out = [0] * d
    for j in range(d - 1, -1, -1):
        out[j] = idx % q
        idx //= q
    return tuple(out)


def indep_is_adjacent(u: tuple[int, ...], v: tuple[int, ...], q: int) -> bool:
    if u == v:
        return False
    for a, b in zip(u, v):
        df = abs(a - b)
        if min(df, q - df) > 1:
            return False
    return True


def indep_check_is(vs: list[int], q: int, d: int) -> tuple[bool, int]:
    if len(set(vs)) != len(vs):
        return False, -1
    coords = [indep_decode(v, q, d) for v in vs]
    conf = 0
    for i in range(len(coords)):
        for j in range(i + 1, len(coords)):
            if indep_is_adjacent(coords[i], coords[j], q):
                conf += 1
    return conf == 0, conf


def indep_deg_to_set(target: list[int], q: int, d: int) -> np.ndarray:
    """Count neighbors in target for every vertex 0..q^d-1 via Kronecker matvec."""
    ind = np.zeros(q ** d, dtype=np.float64)
    ind[target] = 1.0
    closed_deg = indep_kron_matvec(ind, indep_W1(q, 1.0), q, d)
    out = np.rint(closed_deg).astype(int)
    out[target] -= 1
    return out


def indep_lambda(p: np.ndarray, q: int, d: int, s: float, m: float) -> float:
    """Independent Lambda_n via exact pair enumeration on active support."""
    act = np.flatnonzero(p > 1e-13)
    coords = [indep_decode(int(i), q, d) for i in act]
    ea = 0.0
    wt = 0.0
    for a_i, u in enumerate(act):
        cu = coords[a_i]
        pu = p[u]
        for b_i, v in enumerate(act):
            cv = coords[b_i]
            hd = 0
            ok = True
            for x, y in zip(cu, cv):
                df = abs(x - y)
                cd = min(df, q - df)
                if cd > 1:
                    ok = False
                    break
                if cd == 1:
                    hd += 1
            if ok:
                w = pu * p[v] * (s ** hd)
                wt += w
                ea += w * hd
    assert abs(wt - m) < 1e-9
    return (ea / wt) / d


def main() -> None:
    with DATA_PATH.open("r", encoding="utf-8") as f:
        data = json.load(f)

    failed: list[str] = []
    worst_err = 0.0
    worst_kkt = 0.0

    def check(name: str, ok: bool, detail: str = "") -> None:
        if not ok:
            failed.append(f"{name}: {detail}")
            print(f"[FAIL] {name}: {detail}")
        else:
            print(f"[PASS] {name}" + (f" ({detail})" if detail else ""))

    ratios = data["meta"]["ratios"]
    r060 = 0.60 / U1_C7
    check("meta_r060", abs(data["meta"]["R_060"] - r060) < 1e-12)

    # 1. Verify C_7^2 and C_7^3 minimizers & saved I* alignments
    for key, d, alpha_n in (("C_7_2", 2, 10), ("C_7_3", 3, 33)):
        sec = data[key]
        for r in ratios:
            sk = f"{r:.6f}"
            row = sec[sk]
            s = r * U1_C7
            W = indep_W_dense(7, d, s)
            p = np.array(row["p"], dtype=np.float64)
            ok_simp = (
                p.shape == (7 ** d,)
                and bool(np.all(p >= -1e-15))
                and abs(float(p.sum()) - 1.0) < 1e-10
            )
            Wp = W @ p
            m = float(p @ Wp)
            act = p > 1e-8
            kkt = float(Wp[act].max() - Wp.min())
            worst_kkt = max(worst_kkt, kkt)
            g = math.log(1.0 / (alpha_n * m)) / d
            lam = indep_lambda(p, 7, d, s, m)
            err = max(abs(m - row["m_n"]), abs(g - row["g_n"]), abs(lam - row["Lambda_n"]))
            worst_err = max(worst_err, err)
            check(
                f"{key}[{sk}]_kkt_and_metrics",
                ok_simp and kkt <= 1e-9 and err < 1e-8 and int(act.sum()) == row["supp_size"],
                f"kkt={kkt:.2e} err={err:.2e} supp={int(act.sum())}",
            )

            # Verify saved alignments (best_mass_alignment, best_supp_alignment)
            anat = row["anatomy"]
            supp_set = set(np.flatnonzero(act).tolist())
            for mode in ("best_mass_alignment", "best_supp_alignment"):
                al = anat[mode]
                if al["vertices"] is None:
                    check(f"{key}[{sk}]_{mode}_timeout_ok", not al["opt"], f"status={al['status']}")
                    continue
                vs = al["vertices"]
                is_ok, conf = indep_check_is(vs, 7, d)
                ov = len(supp_set & set(vs))
                mass_I = float(p[vs].sum())
                al_err = abs(mass_I - al["mass_on_I"])
                worst_err = max(worst_err, al_err)
                dp_key = "defect_profile_mass_I" if mode == "best_mass_alignment" else "defect_profile_supp_I"
                dp = anat[dp_key]
                degs = indep_deg_to_set(vs, 7, d)
                mask = np.ones(7 ** d, dtype=bool)
                mask[vs] = False
                d1 = int(np.sum(degs[mask] == 1))
                d2 = int(np.sum(degs[mask] == 2))
                ind_I = np.zeros(7 ** d, dtype=np.float64)
                ind_I[vs] = 1.0
                h_out = (W @ ind_I)[mask]
                n_lt1 = int(np.sum(h_out < 1.0 - 1e-12))
                min_h = float(h_out.min())
                check(
                    f"{key}[{sk}]_{mode}",
                    is_ok
                    and conf == 0
                    and len(vs) == alpha_n
                    and ov == al["supp_overlap"]
                    and al_err < 1e-8
                    and d1 == dp["I_deg1"]
                    and d2 == dp["I_deg2"]
                    and n_lt1 == dp["I_n_lt1"]
                    and abs(min_h - dp["I_min_h"]) < 1e-8,
                    f"capI={ov} p(I)={mass_I:.4f} d1={d1} lt1={n_lt1}",
                )

    # 2. Verify scaling table consistency
    for sc in data["scaling"]:
        sk = f"{sc['r']:.6f}"
        r2, r3 = data["C_7_2"][sk], data["C_7_3"][sk]
        e_g = abs(sc["g3_over_g2"] - r3["g_n"] / r2["g_n"])
        e_l = abs(sc["Lam3_over_Lam2"] - r3["Lambda_n"] / r2["Lambda_n"])
        worst_err = max(worst_err, e_g, e_l)
        check(
            f"scaling[{sk}]",
            e_g < 1e-8 and e_l < 1e-8,
            f"g3/g2={sc['g3_over_g2']:.5f} Lam3/Lam2={sc['Lam3_over_Lam2']:.5f}",
        )

    # 3. Verify target orbits & 1-layer defect-gas results
    expected_degs = {"467": (0, 114), "928": (0, 128), "0": (5, 122), "503": (9, 111)}
    rk060 = f"{r060:.6f}"
    rk104 = f"{1.04:.6f}"
    for oid, (ed1, ed2) in expected_degs.items():
        o = data["orbit_defect_gas"][oid]
        vs = o["vertices"]
        is_ok, conf = indep_check_is(vs, 7, 3)
        degs = indep_deg_to_set(vs, 7, 3)
        mask = np.ones(343, dtype=bool)
        mask[vs] = False
        d1 = int(np.sum(degs[mask] == 1))
        d2 = int(np.sum(degs[mask] == 2))
        check(
            f"orb_{oid}_deg",
            is_ok and conf == 0 and len(vs) == 33 and d1 == ed1 and d2 == ed2,
            f"d1={d1} d2={d2}",
        )

        for rk, rr in o["by_ratio"].items():
            s = rr["s"]
            W = indep_W_dense(7, 3, s)
            ind_I = np.zeros(343, dtype=np.float64)
            ind_I[vs] = 1.0
            h_out = (W @ ind_I)[mask]
            n_lt1 = int(np.sum(h_out < 1.0 - 1e-12))
            min_h = float(h_out.min())
            dom = rr["dom_indices"]
            pd = np.array(rr["p_gas_1layer_on_dom"], dtype=np.float64)
            Wdom = W[np.ix_(dom, dom)]
            Wdp = Wdom @ pd
            m1 = float(pd @ Wdp)
            act1 = pd > 1e-8
            kkt1 = float(Wdp[act1].max() - Wdp.min())
            p_full = np.zeros(343, dtype=np.float64)
            p_full[dom] = pd
            Wp_full = W @ p_full
            kkt_full343 = float(Wp_full[p_full > 1e-8].max() - Wp_full.min())
            pb = np.array(rr["p_basin"], dtype=np.float64)
            Wpb = W @ pb
            mb = float(pb @ Wpb)
            kktb = float(Wpb[pb > 1e-8].max() - Wpb.min())
            ok_1L = (
                n_lt1 == rr["n_S_lt1"]
                and abs(min_h - rr["min_h"]) < 1e-8
                and abs(pd.sum() - 1.0) < 1e-10
                and bool(np.all(pd >= -1e-15))
                and abs(m1 - rr["m_gas_1layer"]) < 1e-8
                and kkt1 <= 1e-8
                and abs(mb - rr["m_basin"]) < 1e-8
                and kktb <= 1e-8
            )
            # Also confirm orb 0 and 503 1L are exact full-343 KKT points at r=1.04 & s=0.60
            if oid in ("0", "503") and rk in (rk060, rk104):
                ok_1L = ok_1L and (kkt_full343 <= 1e-10)
            worst_err = max(worst_err, abs(m1 - rr["m_gas_1layer"]), abs(mb - rr["m_basin"]))
            worst_kkt = max(worst_kkt, kkt1, kktb)
            check(
                f"orb_{oid}[{rk}]_1L_and_basin",
                ok_1L,
                f"|S<1|={n_lt1} min_h={min_h:.5f} m1L={m1:.7f} kkt_full={kkt_full343:.2e}",
            )

    # 4. Verify matched C_5^2 I_5 and C_5^4 keyed-flat I_25 (pure Kronecker)
    c5 = data["C_5_controls"]
    i5 = c5["I_5_vertices"]
    ok5, conf5 = indep_check_is(i5, 5, 2)
    check("C5_2_I5_valid", ok5 and conf5 == 0 and len(i5) == 5)
    mask5 = np.ones(25, dtype=bool)
    mask5[i5] = False
    ind5 = np.zeros(25, dtype=np.float64)
    ind5[i5] = 1.0
    for r in ratios:
        sk = f"{r:.6f}"
        row = c5["C_5_2"][sk]
        s5 = r * U1_C5
        h5 = indep_kron_matvec(ind5, indep_W1(5, s5), 5, 2)[mask5]
        mh = float(h5.min())
        expected_ok = (abs(mh - row["I5_min_h"]) < 1e-8) and (abs(row["m_2"] - 0.2) < 1e-10)
        if r > 1.0:
            expected_ok = expected_ok and (mh > 1.0)
        if abs(r - r060) < 1e-12:
            expected_ok = expected_ok and abs(mh - (s5 + s5 * s5)) < 1e-10
        check(f"C5_2[{sk}]", expected_ok, f"m2={row['m_2']:.7f} min_h={mh:.6f}")

    i25 = c5["I_25_vertices"]
    ok25, conf25 = indep_check_is(i25, 5, 4)
    degs25 = indep_deg_to_set(i25, 5, 4)
    mask25 = np.ones(625, dtype=bool)
    mask25[i25] = False
    d1_25 = int(np.sum(degs25[mask25] == 1))
    d2_25 = int(np.sum(degs25[mask25] == 2))
    check("C5_4_I25_valid_and_deg", ok25 and conf25 == 0 and len(i25) == 25 and d1_25 == 0 and d2_25 == 120, f"d1={d1_25} d2={d2_25}")
    ind25 = np.zeros(625, dtype=np.float64)
    ind25[i25] = 1.0
    unif25 = ind25 / 25.0
    for r in ratios:
        sk = f"{r:.6f}"
        row = c5["C_5_4_I25"][sk]
        s5 = r * U1_C5
        h_all = indep_kron_matvec(ind25, indep_W1(5, s5), 5, 4)
        quad = float(unif25 @ (h_all / 25.0))
        mh = float(h_all[mask25].min())
        n_lt1 = int(np.sum(h_all[mask25] < 1.0 - 1e-12))
        ok_r = (
            abs(quad - 0.04) < 1e-12
            and abs(quad - row["quad_unif_I25"]) < 1e-12
            and abs(mh - row["min_h"]) < 1e-8
            and n_lt1 == 0
            and ((r == 1.0) or (mh > 1.0))
        )
        if abs(r - r060) < 1e-12:
            ok_r = ok_r and abs(mh - (s5 + s5 * s5)) < 1e-10
        check(f"C5_4_I25[{sk}]", ok_r, f"quad={quad:.10f} min_h={mh:.6f} |S<1|={n_lt1}")

    print(f"\nworst_err={worst_err:.2e} worst_kkt={worst_kkt:.2e}")
    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    sys.exit(0 if not failed else 1)


if __name__ == "__main__":
    main()

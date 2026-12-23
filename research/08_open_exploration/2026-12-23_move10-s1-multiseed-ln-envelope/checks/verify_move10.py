#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 10 (T2-C4-2).

Imports NOTHING from move10_multiseed_ln.py or polish_move10.py.
Uses an independent swapaxes+@ Kronecker contraction, independent 3^d offset
loop for Lambda_n (d<=5), independent axis-loop + central finite-difference
check for Lambda_n (d=6), checks every C_5 and C_7 entry, Fekete subadditivity,
and crossing brackets.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

RESULTS_PATH = Path(__file__).resolve().parents[1] / "move10_results.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)


def cycle_W(q: int, s: float) -> np.ndarray:
    W = np.zeros((q, q), dtype=np.float64)
    for i in range(q):
        W[i, i] = 1.0
        W[i, (i + 1) % q] = s
        W[i, (i - 1) % q] = s
    return W


def cycle_A(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.float64)
    for i in range(q):
        A[i, (i + 1) % q] = 1.0
        A[i, (i - 1) % q] = 1.0
    return A


def matvec_swapaxes(v: np.ndarray, M: np.ndarray, q: int, d: int) -> np.ndarray:
    """Independent Kronecker matvec using swapaxes + matrix multiply (no tensordot/moveaxis)."""
    arr = v.reshape((q,) * d).copy()
    for ax in range(d):
        arr = np.swapaxes(arr, 0, ax)
        arr = (M @ arr.reshape(q, -1)).reshape((q,) * d)
        arr = np.swapaxes(arr, 0, ax)
    return arr.reshape(-1)


def lam_direct_shifts(p: np.ndarray, q: int, d: int, s: float, m: float) -> float:
    """Completely independent 3^d shift-loop Lambda_n = (1/(d*m)) sum_h h s^h p^T A_h p."""
    nz = np.flatnonzero(p > 1e-13)
    coords = np.zeros((len(nz), d), dtype=np.int64)
    rem = nz.copy()
    for j in range(d - 1, -1, -1):
        coords[:, j] = rem % q
        rem //= q
    p_nz = p[nz]
    powq = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    tot_w = 0.0
    tot_hw = 0.0
    for shift in itertools.product((-1, 0, 1), repeat=d):
        h = sum(1 for x in shift if x != 0)
        sh = np.array(shift, dtype=np.int64)
        idx2 = ((coords + sh) % q) @ powq
        w = float(np.dot(p_nz, p[idx2])) * (s ** h)
        tot_w += w
        tot_hw += w * h
    assert abs(tot_w - m) < 1e-10, f"shift tot_w {tot_w} != m {m}"
    return (tot_hw / tot_w) / d


def lam_fd(p: np.ndarray, q: int, d: int, s: float, m: float, eps: float = 1e-6) -> float:
    """Independent central finite-difference Lambda_n = (s/(d*m)) * dm/ds."""
    sp = s * (1.0 + eps)
    sm = s * (1.0 - eps)
    mp = float(np.dot(p, matvec_swapaxes(p, cycle_W(q, sp), q, d)))
    mm = float(np.dot(p, matvec_swapaxes(p, cycle_W(q, sm), q, d)))
    return (s / (d * m)) * (mp - mm) / (2.0 * s * eps)


def lam_axis_sum(p: np.ndarray, q: int, d: int, s: float, m: float) -> float:
    W = cycle_W(q, s)
    A = cycle_A(q)
    acc = 0.0
    for j in range(d):
        arr = p.reshape((q,) * d).copy()
        for ax in range(d):
            M = A if ax == j else W
            arr = np.swapaxes(arr, 0, ax)
            arr = (M @ arr.reshape(q, -1)).reshape((q,) * d)
            arr = np.swapaxes(arr, 0, ax)
        acc += float(np.dot(p, arr.reshape(-1)))
    return (s / (d * m)) * acc


def load_p(entry: dict, q: int, env: dict) -> np.ndarray:
    d = entry["d"]
    wp = entry["winner_p"]
    if wp["encoding"] == "sparse":
        p = np.zeros(q ** d, dtype=np.float64)
        p[wp["idx"]] = wp["val"]
        return p
    facs = wp["factors"]
    rk = f"{entry['r']:.6f}"
    p = load_p(env[str(facs[0])][rk], q, env)
    for f in facs[1:]:
        p = np.kron(p, load_p(env[str(f)][rk], q, env))
    return p


def main() -> None:
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
    ratios = data["meta"]["ratios"]
    passed = 0
    failed: list[str] = []

    def check(name: str, ok: bool, detail: str = "") -> None:
        nonlocal passed
        if ok:
            passed += 1
        else:
            failed.append(f"{name}: {detail}")
            print(f"FAIL [{name}]: {detail}", file=sys.stderr)

    # 1. C_5 calibration (14 entries)
    c5 = data["c5_calibration"]
    worst_c5_L = 0.0
    worst_c5_lam = 0.0
    for d in (2, 4):
        for r in ratios:
            rk = f"{r:.6f}"
            e = c5[str(d)][rk]
            s = r * U1_C5
            p = load_p(e, 5, c5)
            sum_err = abs(float(p.sum()) - 1.0)
            pmin = float(p.min())
            Wp = matvec_swapaxes(p, cycle_W(5, s), 5, d)
            m = float(np.dot(p, Wp))
            L = math.log((VT_C5 ** d) * m) / d
            lam = lam_direct_shifts(p, 5, d, s, m)
            kkt = float(Wp[p > 1e-13].max() - Wp.min())
            worst_c5_L = max(worst_c5_L, abs(L))
            worst_c5_lam = max(worst_c5_lam, abs(lam))
            ok = (
                pmin >= -1e-15
                and sum_err <= 1e-10
                and abs(m - e["m"]) < 1e-12
                and abs(L) < 1e-12
                and abs(lam) < 1e-12
                and abs(kkt - e["kkt_full"]) < 1e-10
                and kkt <= 1e-10
            )
            check(f"C5_d{d}_{rk}", ok, f"L={L:.2e} lam={lam:.2e} kkt={kkt:.2e} sum_err={sum_err:.2e}")

    # 2. C_7 envelope (35 entries)
    c7 = data["c7_envelope"]
    kkt_caps = {2: 1e-9, 3: 5e-9, 4: 1e-7, 5: 1e-7, 6: 2e-6}
    worst_dm = 0.0
    worst_dL = 0.0
    worst_dlam = 0.0
    worst_dkkt = 0.0
    worst_fd_err = 0.0
    worst_kkt_by_d: dict[int, float] = {}

    for d in (2, 3, 4, 5, 6):
        worst_kkt_by_d[d] = 0.0
        for r in ratios:
            rk = f"{r:.6f}"
            e = c7[str(d)][rk]
            s = r * U1_C7
            p = load_p(e, 7, c7)
            sum_err = abs(float(p.sum()) - 1.0)
            pmin = float(p.min())
            Wp = matvec_swapaxes(p, cycle_W(7, s), 7, d)
            m = float(np.dot(p, Wp))
            L = math.log((VT_C7 ** d) * m) / d
            if d <= 5:
                lam = lam_direct_shifts(p, 7, d, s, m)
            else:
                lam = lam_axis_sum(p, 7, d, s, m)
                lfd = lam_fd(p, 7, d, s, m)
                fd_err = abs(lam - lfd)
                worst_fd_err = max(worst_fd_err, fd_err)
                check(f"C7_d6_fd_{rk}", fd_err < 1e-7, f"axis={lam:.10f} fd={lfd:.10f} err={fd_err:.2e}")
            kkt = float(Wp[p > 1e-13].max() - Wp.min())
            supp = int(np.sum(p > 1e-8))

            dm = abs(m - e["m"])
            dL = abs(L - e["L_n"])
            dlam = abs(lam - e["Lambda_n"])
            dkkt = abs(kkt - e["kkt_full"])
            worst_dm = max(worst_dm, dm)
            worst_dL = max(worst_dL, dL)
            worst_dlam = max(worst_dlam, dlam)
            worst_dkkt = max(worst_dkkt, dkkt)
            worst_kkt_by_d[d] = max(worst_kkt_by_d[d], kkt)

            ok = (
                pmin >= -1e-15
                and sum_err <= 1e-10
                and dm < 1e-11
                and dL < 1e-10
                and dlam < 1e-8
                and dkkt < 1e-9
                and supp == e["supp_size"]
                and kkt <= kkt_caps[d]
            )
            check(
                f"C7_d{d}_{rk}",
                ok,
                f"dm={dm:.2e} dL={dL:.2e} dlam={dlam:.2e} dkkt={dkkt:.2e} supp={supp}/{e['supp_size']} kkt={kkt:.2e} cap={kkt_caps[d]:.0e}",
            )

    # 3. Fekete subadditivity across all r
    worst_fek = -1.0
    for r in ratios:
        rk = f"{r:.6f}"
        L2 = c7["2"][rk]["L_n"]
        L3 = c7["3"][rk]["L_n"]
        L4 = c7["4"][rk]["L_n"]
        L5 = c7["5"][rk]["L_n"]
        L6 = c7["6"][rk]["L_n"]
        s4 = L4 - L2
        s5 = L5 - (0.4 * L2 + 0.6 * L3)
        s6 = L6 - min(L2, L3, (L2 + 2.0 * L4) / 3.0)
        worst_fek = max(worst_fek, s4, s5, s6)
        check(f"Fekete_d4_{rk}", s4 <= 1e-9, f"slack={s4:.3e}")
        check(f"Fekete_d5_{rk}", s5 <= 1e-9, f"slack={s5:.3e}")
        check(f"Fekete_d6_{rk}", s6 <= 1e-9, f"slack={s6:.3e}")

    # 4. Crossing bracket re-derivation
    for d in (2, 3, 4, 5, 6):
        gas_win = []
        ng_win = []
        for r in ratios:
            e = c7[str(d)][f"{r:.6f}"]
            if e["L_gas"] is not None and e["L_nongas"] is not None:
                if e["L_gas"] < e["L_nongas"] - 1e-10:
                    gas_win.append(r)
                else:
                    ng_win.append(r)
        rec = data["crossings"][str(d)]
        check(f"crossing_d{d}", gas_win == rec["gas_win_r"] and ng_win == rec["nongas_win_r"], f"got={gas_win}/{ng_win} rec={rec}")

    status = "PASS" if not failed else "FAIL"
    print(f"OVERALL: {status} | {passed}/{passed + len(failed)} checks passed | failed={len(failed)}")
    print(f"  C5 worst |L|={worst_c5_L:.2e}, |Lam|={worst_c5_lam:.2e}")
    print(f"  C7 worst dm={worst_dm:.2e}, dL={worst_dL:.2e}, dlam={worst_dlam:.2e}, dkkt={worst_dkkt:.2e}, d6_fd_err={worst_fd_err:.2e}")
    print(f"  C7 worst kkt by d: " + ", ".join(f"d={d}:{worst_kkt_by_d[d]:.2e}" for d in (2, 3, 4, 5, 6)))
    print(f"  Fekete worst slack={worst_fek:.3e}")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()

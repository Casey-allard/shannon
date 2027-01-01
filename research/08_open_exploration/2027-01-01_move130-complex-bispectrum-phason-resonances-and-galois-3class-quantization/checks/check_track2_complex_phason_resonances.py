#!/usr/bin/env python3
"""Move 130 Track 2 verifier:
  - Theorem 130.2(a): Polak-Schrijver 7^d == +-1 (mod M) Isolation Law across d = 4..10
      (exact factorization, fixing the sign label: 7^5 + 1 = 44*382 => 7^5 == -1 mod 382!)
  - Theorem 130.2(b): General 1D standing waves q^d == +-1 (mod M) and 2D complex phason tori
      Z[i]/(alpha) and Z[omega]/(alpha) (omega = (1 + i*sqrt(7))/2) on d = 4 and d = 6,
      testing BOTH Mode 1 (1D real projection) and Mode 2 (paired 2D (Re, Im) projection),
      and explicitly rounding + pruning top candidates into verified C_7^d independent sets!
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_complex_phason_resonances.json"


def check_is_c7(pts: list[tuple[int, ...]]) -> bool:
    if not pts:
        return True
    if len(set(pts)) != len(pts):
        return False
    arr = np.array(pts, dtype=np.int8)
    for i in range(len(arr) - 1):
        diff = np.abs(arr[i + 1:] - arr[i])
        diff = np.minimum(diff, 7 - diff)
        if np.any(np.all(diff <= 1, axis=1)):
            return False
    return True


def prune_to_c7_is(pts: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    uniq = list(dict.fromkeys(pts))
    if not uniq:
        return []
    d = len(uniq[0])
    chosen: list[tuple[int, ...]] = []
    for pt in uniq:
        ok = True
        for q in chosen:
            conflict = True
            for ax in range(d):
                diff = (pt[ax] - q[ax]) % 7
                if 2 <= diff <= 5:
                    conflict = False
                    break
            if conflict:
                ok = False
                break
        if ok:
            chosen.append(pt)
    assert check_is_c7(chosen)
    return chosen


def factor_int(n: int) -> dict[int, int]:
    out: dict[int, int] = {}
    d = 2
    t = n
    while d * d <= t:
        while t % d == 0:
            out[d] = out.get(d, 0) + 1
            t //= d
        d += 1 if d == 2 else 2
    if t > 1:
        out[t] = out.get(t, 0) + 1
    return out


def divisors(n: int) -> list[int]:
    fac = factor_int(n)
    divs = [1]
    for p, e in fac.items():
        new_divs = []
        pe = 1
        for _ in range(e + 1):
            for dv in divs:
                new_divs.append(dv * pe)
            pe *= p
        divs = new_divs
    return sorted(divs)


def scan_7d_resonances() -> list[dict[str, object]]:
    results = []
    for d in range(4, 11):
        lo = int(3.0 ** d)
        hi = int(3.6 ** d)
        cands = []
        div_count = 0
        # 7^d - 1 => 7^d == +1 (mod M); 7^d + 1 => 7^d == -1 (mod M)
        for sign_label, val in [("+1", 7 ** d - 1), ("-1", 7 ** d + 1)]:
            for M in divisors(val):
                if lo <= M <= hi:
                    div_count += 1
                    gs = [pow(7, j, M) for j in range(d)]
                    # Strict early-exit threshold: ratio <= 3.70 <==> k_min >= M / 3.70
                    k_req = int(math.ceil(M / 3.70))
                    k_min = M
                    aborted = False
                    # For d <= 8 exact exhaustive; for d >= 9 check all t <= M//2 with early exit
                    for t in range(1, M // 2 + 1):
                        mx = 0
                        for g in gs:
                            r = (t * g) % M
                            cd = r if r <= M - r else M - r
                            if cd > mx:
                                mx = cd
                                if mx >= k_min:
                                    break
                        if mx < k_min:
                            k_min = mx
                            if mx < k_req:
                                aborted = True
                                break
                    if not aborted:
                        ratio = M / k_min if k_min > 0 else 999.0
                        # Verify rounding directly on d <= 6
                        pruned_is = None
                        if d <= 6:
                            pts = [tuple((7 * ((t * g) % M)) // M for g in gs) for t in range(M)]
                            pruned_is = len(prune_to_c7_is(pts))
                        cands.append({
                            "M": M,
                            "congruence": f"7^{d} == {sign_label} (mod {M})",
                            "k_min": k_min,
                            "ratio_M_over_k": ratio,
                            "M_root": M ** (1.0 / d),
                            "pruned_is": pruned_is,
                        })
        cands.sort(key=lambda x: float(x["ratio_M_over_k"]))
        results.append({"d": d, "window": [lo, hi], "divisors_in_window": div_count, "hits_le_3_70": cands})
    return results


def scan_general_1d_resonances() -> list[dict[str, object]]:
    out = []
    for d, m_lo, m_hi in [(4, 105, 135), (6, 1121, 1320)]:
        best_ratio = 999.0
        best_rec: dict[str, object] | None = None
        for M in range(m_lo, m_hi + 1):
            for q in range(2, M - 1):
                qd = pow(q, d, M)
                if qd not in (1, M - 1):
                    continue
                gs = [pow(q, j, M) for j in range(d)]
                k_min = M
                aborted = False
                for t in range(1, M // 2 + 1):
                    mx = 0
                    for g in gs:
                        r = (t * g) % M
                        cd = r if r <= M - r else M - r
                        if cd > mx:
                            mx = cd
                            if M / max(mx, 1) <= best_ratio and mx >= k_min:
                                break
                    if mx < k_min:
                        k_min = mx
                        if M / max(k_min, 1) >= best_ratio:
                            aborted = True
                            break
                if not aborted and k_min > 0:
                    ratio = M / k_min
                    if ratio < best_ratio:
                        best_ratio = ratio
                        sgn = "+1" if qd == 1 else "-1"
                        pts = [tuple((7 * ((t * g) % M)) // M for g in gs) for t in range(M)]
                        pruned = len(prune_to_c7_is(pts))
                        best_rec = {
                            "d": d,
                            "M": M,
                            "q": q,
                            "sign": sgn,
                            "k_min": k_min,
                            "ratio_M_over_k": ratio,
                            "pruned_c7_is": pruned,
                        }
        assert best_rec is not None
        out.append(best_rec)
    return out


def coset_reps_zi(a: int, b: int) -> tuple[int, list[tuple[int, int]]]:
    """Return (M = a^2 + b^2, M distinct coset reps (re_num, im_num) representing z/alpha mod Z[i] scaled by M)."""
    M = a * a + b * b
    seen: set[tuple[int, int]] = set()
    reps: list[tuple[int, int]] = []
    lim = int(math.ceil(math.sqrt(M))) + 3
    for u in range(-lim, lim + 1):
        for v in range(-lim, lim + 1):
            r = (u * a + v * b) % M
            im = (v * a - u * b) % M
            if (r, im) not in seen:
                seen.add((r, im))
                reps.append((r, im))
                if len(reps) == M:
                    return M, reps
    return M, reps


def coset_reps_zw(a: int, b: int) -> tuple[int, list[tuple[int, int]]]:
    """Kleinian ring Z[omega], omega = (1 + i*sqrt(7))/2, omega^2 = omega - 2, N(a + b*omega) = a^2 + ab + 2b^2.
    For z = u + v*omega, z / (a + b*omega) = (z * conj(alpha)) / M, where conj(a + b*omega) = (a + b) - b*omega.
    Returns (M, M distinct pairs (c0, c1) in [0, M-1]^2 representing (c0 + c1*omega)/M)."""
    M = a * a + a * b + 2 * b * b
    ca = a + b
    cb = -b
    seen: set[tuple[int, int]] = set()
    reps: list[tuple[int, int]] = []
    lim = int(math.ceil(math.sqrt(M))) + 3
    for u in range(-lim, lim + 1):
        for v in range(-lim, lim + 1):
            # (u + v*w)(ca + cb*w) = (u*ca - 2*v*cb) + (u*cb + v*ca + v*cb)*w
            c0 = (u * ca - 2 * v * cb) % M
            c1 = (u * cb + v * ca + v * cb) % M
            if (c0, c1) not in seen:
                seen.add((c0, c1))
                reps.append((c0, c1))
                if len(reps) == M:
                    return M, reps
    return M, reps


def scan_2d_complex_phason_d4() -> dict[str, object]:
    # 1. Gaussian Z[i]/(a+bi), M in [105, 135], Mode 1 (1D Re) & Mode 2 (paired Re, Im)
    zi_m1 = (999.0, 0, ())
    zi_m2 = (0, ())
    for a in range(1, 13):
        for b in range(0, a + 1):
            M = a * a + b * b
            if not (105 <= M <= 135):
                continue
            _, reps = coset_reps_zi(a, b)
            assert len(reps) == M
            for pg in range(1, 6):
                for qg in range(-5, 6):
                    if pg == 1 and qg == 0:
                        continue
                    # Mode 1: Re(gamma^j z / alpha) for j = 0..3
                    k_min = M
                    aborted = False
                    for (r0, m0) in reps:
                        if r0 == 0 and m0 == 0:
                            continue
                        r, im = r0, m0
                        mx = 0
                        for _ in range(4):
                            cd = r if r <= M - r else M - r
                            if cd > mx:
                                mx = cd
                            r, im = (pg * r - qg * im) % M, (qg * r + pg * im) % M
                        if mx < k_min:
                            k_min = mx
                            if M / max(k_min, 1) >= zi_m1[0]:
                                aborted = True
                                break
                    if not aborted and k_min > 0:
                        ratio = M / k_min
                        if ratio < zi_m1[0]:
                            pts = []
                            for (r0, m0) in reps:
                                r, im = r0, m0
                                row = []
                                for _ in range(4):
                                    row.append((7 * r) // M)
                                    r, im = (pg * r - qg * im) % M, (qg * r + pg * im) % M
                                pts.append(tuple(row))
                            pr = len(prune_to_c7_is(pts))
                            zi_m1 = (ratio, pr, (M, a, b, math.gcd(a, b), pg, qg, k_min))
                    # Mode 2: paired (Re, Im) of (z/alpha, gamma*z/alpha) -> Z_7^4
                    pts2 = []
                    for (r0, m0) in reps:
                        r1 = (pg * r0 - qg * m0) % M
                        m1 = (qg * r0 + pg * m0) % M
                        pts2.append(((7 * r0) // M, (7 * m0) // M, (7 * r1) // M, (7 * m1) // M))
                    # Quick zero-cost check before full pruning: must have >= 100 distinct rounded points
                    if len(set(pts2)) > zi_m2[0]:
                        pr2 = len(prune_to_c7_is(pts2))
                        if pr2 > zi_m2[0]:
                            zi_m2 = (pr2, (M, a, b, math.gcd(a, b), pg, qg))

    # 2. Kleinian Z[omega]/(a+b*omega), M in [105, 135], Mode 1 & Mode 2
    zw_m1 = (999.0, 0, ())
    zw_m2 = (0, ())
    for a in range(1, 13):
        for b in range(0, 10):
            M = a * a + a * b + 2 * b * b
            if not (105 <= M <= 135):
                continue
            _, reps = coset_reps_zw(a, b)
            assert len(reps) == M
            for pg in range(1, 5):
                for qg in range(-4, 5):
                    if pg == 1 and qg == 0:
                        continue
                    k_min = M
                    aborted = False
                    for (c0, c1) in reps:
                        if c0 == 0 and c1 == 0:
                            continue
                        x0, x1 = c0, c1
                        mx = 0
                        for _ in range(4):
                            cd = x0 if x0 <= M - x0 else M - x0
                            if cd > mx:
                                mx = cd
                            x0, x1 = (pg * x0 - 2 * qg * x1) % M, (qg * x0 + pg * x1 + qg * x1) % M
                        if mx < k_min:
                            k_min = mx
                            if M / max(k_min, 1) >= zw_m1[0]:
                                aborted = True
                                break
                    if not aborted and k_min > 0:
                        ratio = M / k_min
                        if ratio < zw_m1[0]:
                            pts = []
                            for (c0, c1) in reps:
                                x0, x1 = c0, c1
                                row = []
                                for _ in range(4):
                                    row.append((7 * x0) // M)
                                    x0, x1 = (pg * x0 - 2 * qg * x1) % M, (qg * x0 + pg * x1 + qg * x1) % M
                                pts.append(tuple(row))
                            pr = len(prune_to_c7_is(pts))
                            zw_m1 = (ratio, pr, (M, a, b, math.gcd(a, b), pg, qg, k_min))
                    pts2 = []
                    for (c0, c1) in reps:
                        d0 = (pg * c0 - 2 * qg * c1) % M
                        d1 = (qg * c0 + pg * c1 + qg * c1) % M
                        pts2.append(((7 * c0) // M, (7 * c1) // M, (7 * d0) // M, (7 * d1) // M))
                    if len(set(pts2)) > zw_m2[0]:
                        pr2 = len(prune_to_c7_is(pts2))
                        if pr2 > zw_m2[0]:
                            zw_m2 = (pr2, (M, a, b, math.gcd(a, b), pg, qg))

    return {
        "Zi_d4_mode1_best": {"ratio": zi_m1[0], "pruned_is": zi_m1[1], "params_M_a_b_g_pg_qg_k": list(zi_m1[2])},
        "Zi_d4_mode2_best": {"pruned_is": zi_m2[0], "params_M_a_b_g_pg_qg": list(zi_m2[1])},
        "Zw_d4_mode1_best": {"ratio": zw_m1[0], "pruned_is": zw_m1[1], "params_M_a_b_g_pg_qg_k": list(zw_m1[2])},
        "Zw_d4_mode2_best": {"pruned_is": zw_m2[0], "params_M_a_b_g_pg_qg": list(zw_m2[1])},
    }


def scan_2d_complex_phason_d6_sample() -> dict[str, object]:
    """Sample representative Gaussian Z[i]/(alpha) & Kleinian Z[omega]/(alpha) ideals in M in [1121, 1280] for d = 6."""
    rng = np.random.default_rng(1302)
    zi_ideals = [(a, b, a * a + b * b) for a in range(1, 37) for b in range(0, a + 1) if 1121 <= a * a + b * b <= 1280]
    zw_ideals = [(a, b, a * a + a * b + 2 * b * b) for a in range(1, 37) for b in range(0, 27) if 1121 <= a * a + a * b + 2 * b * b <= 1280]
    # Keep deterministic sample of 12 ideals each (incl. composite gcd > 1!)
    zi_comp = [x for x in zi_ideals if math.gcd(x[0], x[1]) > 1][:6]
    zi_prim = [x for x in zi_ideals if math.gcd(x[0], x[1]) == 1][:6]
    zw_comp = [x for x in zw_ideals if math.gcd(x[0], x[1]) > 1][:6]
    zw_prim = [x for x in zw_ideals if math.gcd(x[0], x[1]) == 1][:6]

    best_zi_m2 = (0, [])
    for a, b, M_exp in zi_comp + zi_prim:
        M, reps = coset_reps_zi(a, b)
        assert M == M_exp and len(reps) == M
        for _ in range(8):
            pg = int(rng.integers(1, 12))
            qg = int(rng.integers(-11, 12))
            if pg == 1 and qg == 0:
                continue
            # Paired (Re, Im) of (z, gamma*z, gamma^2*z) -> Z_7^6
            pts6 = []
            for (r0, m0) in reps:
                r1 = (pg * r0 - qg * m0) % M
                m1 = (qg * r0 + pg * m0) % M
                r2 = (pg * r1 - qg * m1) % M
                m2 = (qg * r1 + pg * m1) % M
                pts6.append(((7 * r0) // M, (7 * m0) // M, (7 * r1) // M, (7 * m1) // M, (7 * r2) // M, (7 * m2) // M))
            pr = len(prune_to_c7_is(pts6))
            if pr > best_zi_m2[0]:
                best_zi_m2 = (pr, [M, a, b, math.gcd(a, b), pg, qg])

    best_zw_m2 = (0, [])
    for a, b, M_exp in zw_comp + zw_prim:
        M, reps = coset_reps_zw(a, b)
        assert M == M_exp and len(reps) == M
        for _ in range(8):
            pg = int(rng.integers(1, 12))
            qg = int(rng.integers(-11, 12))
            if pg == 1 and qg == 0:
                continue
            pts6 = []
            for (c0, c1) in reps:
                d0 = (pg * c0 - 2 * qg * c1) % M
                d1 = (qg * c0 + pg * c1 + qg * c1) % M
                e0 = (pg * d0 - 2 * qg * d1) % M
                e1 = (qg * d0 + pg * d1 + qg * d1) % M
                pts6.append(((7 * c0) // M, (7 * c1) // M, (7 * d0) // M, (7 * d1) // M, (7 * e0) // M, (7 * e1) // M))
            pr = len(prune_to_c7_is(pts6))
            if pr > best_zw_m2[0]:
                best_zw_m2 = (pr, [M, a, b, math.gcd(a, b), pg, qg])

    return {
        "zi_ideals_in_range": len(zi_ideals),
        "zw_ideals_in_range": len(zw_ideals),
        "Zi_d6_mode2_best": {"pruned_is": best_zi_m2[0], "params_M_a_b_g_pg_qg": best_zi_m2[1]},
        "Zw_d6_mode2_best": {"pruned_is": best_zw_m2[0], "params_M_a_b_g_pg_qg": best_zw_m2[1]},
    }


def main() -> int:
    t0 = time.perf_counter()
    res_7d = scan_7d_resonances()
    # Assert Polak-Schrijver d=5 M=382 congruence sign is -1!
    d5_hits = [r for r in res_7d if r["d"] == 5][0]["hits_le_3_70"]
    assert any(h["M"] == 382 and "7^5 == -1" in str(h["congruence"]) for h in d5_hits)

    res_gen_1d = scan_general_1d_resonances()
    res_2d_d4 = scan_2d_complex_phason_d4()
    res_2d_d6 = scan_2d_complex_phason_d6_sample()

    # Safety assertions: track if anything ever beat 108 (d=4) or 1198 (d=6)
    best_d4 = max(
        int(res_gen_1d[0]["pruned_c7_is"]),
        int(res_2d_d4["Zi_d4_mode1_best"]["pruned_is"]),
        int(res_2d_d4["Zi_d4_mode2_best"]["pruned_is"]),
        int(res_2d_d4["Zw_d4_mode1_best"]["pruned_is"]),
        int(res_2d_d4["Zw_d4_mode2_best"]["pruned_is"]),
    )
    best_d6 = max(
        int(res_gen_1d[1]["pruned_c7_is"]),
        int(res_2d_d6["Zi_d6_mode2_best"]["pruned_is"]),
        int(res_2d_d6["Zw_d6_mode2_best"]["pruned_is"]),
    )
    assert best_d4 <= 108, f"SURPRISE: found d=4 IS > 108: {best_d4}"
    assert best_d6 < 1198, f"SURPRISE: found d=6 IS >= 1198: {best_d6}"

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "thm_130_2a_7d_resonances": res_7d,
        "thm_130_2b_general_1d": res_gen_1d,
        "thm_130_2b_2d_complex_d4": res_2d_d4,
        "thm_130_2b_2d_complex_d6_sample": res_2d_d6,
        "best_pruned_d4": best_d4,
        "best_pruned_d6": best_d6,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Move 130 Track 2 PASS] elapsed={elapsed:.2f}s")
    for row in res_7d:
        print(f"  7^{row['d']:2d} ({row['divisors_in_window']:3d} divs in {row['window']}): {len(row['hits_le_3_70'])} hits <= 3.70 -> {row['hits_le_3_70'][:2]}")
    for r in res_gen_1d:
        print(f"  1D gen d={r['d']}: M={r['M']} q={r['q']} ({r['sign']}) M/k={r['ratio_M_over_k']:.5f} pruned_IS={r['pruned_c7_is']}")
    print(f"  2D complex d=4: best_pruned={best_d4} | Zi_m1={res_2d_d4['Zi_d4_mode1_best']} | Zi_m2={res_2d_d4['Zi_d4_mode2_best']} | Zw_m1={res_2d_d4['Zw_d4_mode1_best']} | Zw_m2={res_2d_d4['Zw_d4_mode2_best']}")
    print(f"  2D complex d=6: best_pruned={best_d6} | Zi_m2={res_2d_d6['Zi_d6_mode2_best']} | Zw_m2={res_2d_d6['Zw_d6_mode2_best']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

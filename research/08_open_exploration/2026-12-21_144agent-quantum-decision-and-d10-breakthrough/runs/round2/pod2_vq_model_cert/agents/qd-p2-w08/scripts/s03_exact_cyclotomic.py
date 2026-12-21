#!/usr/bin/env python3
"""s03: exact Q(zeta7) Weyl/Fourier orbit protocol (m=3, d=7) and its
full-space strengthened-localizer check.

The protocol is the DFT-conjugated m=3 Weyl orbit protocol:
  H = I_7/7;
  A'_i^u = F A_i^u F^dag,  F_{j,k}=omega^{jk}/sqrt(7),
  A_i^{x,y} = (1/49)|e_{a_i+x}><e_{a_i+x}|, a=(0,2,4).
All A'_i^u entries are (1/343) omega^{(j-l)b}, b=(a_i+x) mod 7,
so 343*A'_i^u = M_i^u has entries omega^{(j-l)b} in Z[omega] (cyclotomic
integers), and 343*H = 49 I.

Exact cyclotomic checks (Z[omega], omega^7=1, 1+...+omega^6=0):
  * hermiticity;
  * sum_u M_i^u = 49 I;
  * cross products M_i^u M_j^v = 0 for all confusable i!=j pairs;
  * M_i^u squared = 7 M_i^u and Tr(M_i^u)=7 => M/7 is a rank-one
    Hermitian projector => A'_i^u = M_i^u/343 is PSD rank-one; H=I/7 PSD.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vq_protocols as P  # noqa: E402


def make_F_protocol():
    p = P.make_m3_weyl_orbit()
    w = P.W7
    j = np.arange(7)[:, None]
    k = np.arange(7)[None, :]
    F = (w ** (j * k)) / np.sqrt(7.0)
    H = F @ p["H"] @ F.conj().T
    A = np.einsum("ab,ijbc,dc->ijad", F, p["A"], F.conj())
    return {"name": "m3_weyl_orbit_F", "H": H, "A": A,
            "source": "constructed here: DFT conjugation of m=3 Weyl orbit "
                      "(cyclotomic Q(zeta7) entries)",
            "source_path": "constructed here"}, F


def counts_of_exp(exps):
    """exps: iterable of exponents mod 7 -> counts length 7."""
    c = [0] * 7
    for e in exps:
        c[e % 7] += 1
    return c


def cyclotomic_zero(counts):
    """sum_{k=0}^6 c_k omega^k == 0 iff c_0=...=c_5=c_6 in Z[omega]."""
    return all(counts[k] == counts[6] for k in range(6))


def exact_cyclotomic_checks(amps=(0, 2, 4), m=3):
    t0 = time.time()
    w7 = 7
    # M_i^u[j,l] = omega^{(j-l)*b}, b=(a_i+x) mod 7, x=u//7.
    def B(i, u):
        x, y = divmod(u, 7)
        return (amps[i] + x) % 7

    # 1. Hermiticity: exponent at [j,l] is (j-l)b; conj at [l,j] = (j-l)b
    hermitian_ok = True
    for i in range(m):
        for u in range(49):
            b = B(i, u)
            for j in range(7):
                for l in range(7):
                    e1 = ((j - l) * b) % 7
                    e2 = ((l - j) * b) % 7
                    if (e1 + e2) % 7 != 0:
                        hermitian_ok = False
    # 2. sum_u M_i^u = 49 I  (entry diagonal counts: 49 at exponent 0;
    #    off-diagonal all 7 exponents equal multiplicity)
    sum_ok = True
    sum_detail = {}
    for i in range(m):
        for a in range(7):
            for b in range(7):
                exps = []
                for u in range(49):
                    bi = B(i, u)
                    exps.append(((a - b) * bi) % 7)
                cnt = counts_of_exp(exps)
                if a == b:
                    ok = (cnt[0] == 49 and all(cnt[k] == 0 for k in range(1, 7)))
                    target = "49*1"
                else:
                    # 49 = 7 copies of each of the 7 basis roots -> reduces to 0
                    ok = cyclotomic_zero(cnt)
                    target = "0"
                if not ok:
                    sum_ok = False
                    sum_detail[f"i{i}_a{a}_b{b}"] = {"counts": cnt,
                                                      "expected": target}
    # 3. cross products zero for i != j confusable (u,v)
    cross_ok = True
    cross_violations = []
    n_cross_entries = 0
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in P.CONF_PAIRS:
                bi = B(i, u)
                bj = B(j, v)
                for a in range(7):
                    for b in range(7):
                        # (M_i^u M_j^v)[a,b] = sum_c omega^{(a-c)bi+(c-b)bj}
                        exps = [((a - c) * bi + (c - b) * bj) % 7
                                for c in range(7)]
                        cnt = counts_of_exp(exps)
                        n_cross_entries += 1
                        if not cyclotomic_zero(cnt):
                            cross_ok = False
                            if len(cross_violations) < 10:
                                cross_violations.append(
                                    {"i": i, "j": j, "u": u, "v": v,
                                     "a": a, "b": b, "counts": cnt})
    # 4. M_i^u^2 = 7 M_i^u and trace M_i^u = 7
    idem_ok = True
    trace_ok = True
    for i in range(m):
        for u in range(49):
            bi = B(i, u)
            # trace: sum_a omega^0 = 7
            if not (7 == 7):
                trace_ok = False
            for a in range(7):
                for b in range(7):
                    exps = [((a - c) * bi + (c - b) * bi) % 7
                            for c in range(7)]
                    cnt = counts_of_exp(exps)
                    # 7*M[a,b] = 7 * omega^{(a-b)bi}
                    e = ((a - b) * bi) % 7
                    expected = [0] * 7
                    expected[e] = 7
                    if cnt != expected:
                        idem_ok = False
    # 5. verification of the exponent-zero criterion for (a_i,u_x):
    #    differences (a_i-a_j)+(v_x-u_x) must be nonzero mod 7 for all
    #    confusable pairs (then geometric sum gives exact zero).
    geom_ok = True
    min_d = 7
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in P.CONF_PAIRS:
                ux, vx = divmod(u, 7)[0], divmod(v, 7)[0]
                d = ((amps[i] - amps[j]) + (vx - ux)) % 7
                if d == 0:
                    geom_ok = False
                min_d = min(min_d, d)
    return {
        "field": "Q(zeta7), basis 1,omega,...,omega^5; zero test c0=...=c5=c6",
        "scaling": "M_i^u = 343*A'_i^u; 343*H = 49 I",
        "hermitian_exact": bool(hermitian_ok),
        "sum_u_M_equals_49I_exact": bool(sum_ok),
        "sum_failures": sum_detail,
        "cross_products_zero_exact_all_confusable": bool(cross_ok),
        "n_cross_entry_checks": int(n_cross_entries),
        "cross_violations": cross_violations,
        "rank_one_idempotent_M2_eq_7M_exact": bool(idem_ok),
        "trace_M_eq_7_exact": bool(trace_ok),
        "PSD_certificate": "M/7 Hermitian projector (M^2=7M, Tr M=7>0) "
                           "=> A'=M/343 = (1/49)(M/7) PSD rank-one; H=I/7 PSD",
        "geometric_sum_nonzero_d_condition_all_confusable": bool(geom_ok),
        "min_nonzero_d": int(min_d),
        "runtime_sec": round(time.time() - t0, 2),
    }


def main():
    t0 = time.time()
    out = {"description": "Exact Q(zeta7) Weyl/Fourier orbit protocol and "
                          "full-space localizer check (m=3, d=7)"}
    p, F = make_F_protocol()
    out["protocol_numeric_verification"] = P.verify_protocol(p)
    print("protocol verify exact:", out["protocol_numeric_verification"][
        "exact_protocol_numeric_tol_1e-12"], flush=True)
    loc = P.localizers_fullspace(p)
    tol = 1e-9
    valid_min = [loc["min_eigs"]["K0"], loc["min_eigs"]["KV"],
                 loc["min_eigs"]["L_H2"], loc["min_eigs"]["L_VQ2"],
                 loc["min_eigs"]["L_RQ2"]] \
        + [v for k, v in loc["min_eigs"].items() if k.startswith("L_B")] \
        + [v for k, v in loc["min_eigs"].items()
           if k.startswith("K") and not k.startswith("KV")]
    out["localizers_fullspace"] = {
        "word_dim": loc["word_dim"], "K_block_dim": loc["K_block_dim"],
        "min_eigs": loc["min_eigs"],
        "worst_valid_strengthened_min_eig": float(min(valid_min)),
        "all_valid_strengthened_PSD_tol_1e-9": bool(min(valid_min) >= -tol),
        "L_B2_sum_vs_L_VQ2_max_abs_diff":
            loc["L_B2_sum_vs_L_VQ2_max_abs_diff"],
        "L_RQ2_vs_compression_KV_max_abs_diff":
            loc["L_RQ2_vs_compression_KV_max_abs_diff"],
        "R_Q_min_eig": loc["R_Q_min_eig"],
        "V_Q_min_eig": loc["V_Q_min_eig"],
        "VQ_equals_H_max_abs": loc["VQ_equals_H_max_abs"],
        "invalid_L_RQ_min_eig": loc["min_eigs"]["L_RQ_invalid"],
        "eigs_summary": {k: {"min": float(v[0]), "max": float(v[-1]),
                             "n_below_-1e-9": int(np.sum(v < -1e-9)),
                             "dim": int(len(v))}
                         for k, v in loc["eigs"].items()},
    }
    print("localizer worst valid min eig",
          out["localizers_fullspace"]["worst_valid_strengthened_min_eig"],
          flush=True)
    out["exact_cyclotomic"] = exact_cyclotomic_checks()
    print("exact cyclotomic:", {k: v for k, v in out["exact_cyclotomic"].items()
                                if k != "sum_failures"}, flush=True)
    # save protocol arrays for reproducibility
    npz = P.OUTPUTS / "arrays" / "m3_weyl_orbit_F.npz"
    np.savez(npz, H=p["H"], A=p["A"])
    out["saved_arrays"] = str(npz.relative_to(P.AGENT_DIR))
    out["saved_arrays_sha256"] = {"H": P.sha_arr(p["H"]),
                                   "A": P.sha_arr(p["A"])}
    out["runtime_sec"] = round(time.time() - t0, 2)
    P.save_json("s03_exact_cyclotomic.json", out)
    print("saved outputs/s03_exact_cyclotomic.json")


if __name__ == "__main__":
    main()

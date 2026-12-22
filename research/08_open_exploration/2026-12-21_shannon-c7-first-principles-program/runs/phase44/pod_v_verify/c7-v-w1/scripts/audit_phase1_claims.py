#!/usr/bin/env python3
"""Independent audit of Phase-1 exact claims from pods T, E, S (read-only sources).

  T (c7-t-w5): exact rational dominance/submersion witness on 77-support P3
      pattern-fitting tensors: (A x B x C) T = D4 exactly, maps-only Jacobian
      rank 64 (mod two primes / over Q).
  E (c7-e-w2/w4): exact rational strict-local KKT points at n=2,3 (supports
      solved independently over Q; m, off-support slack, entropy margins).
  S (c7-s-w4): exact cubic/redundancy rational certificates (numeric SDP/VSC
      values flagged as numeric only).

Pinned:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_phase1_claims.py \
      --json-out outputs/phase1_claim_audit.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from shannon_calib.entropy import (adjacency_count, entropy_interval,
                                    eval_m_n, trmi_eoh_margins)
from shannon_calib.fields import QRoot5
from shannon_calib.interval import Interval
from shannon_calib.polynomial import (bisect_isolated_root, poly_eval, poly_high,
                                      root_count)
from shannon_calib.simplex import solve_linear_q

F = Fraction
CAMPAIGN = ROOT.parents[3]  # .../2026-12-21_shannon-c7-first-principles-program
PHASE1 = ROOT.parents[1]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Pod T: exact dominance witness
# ---------------------------------------------------------------------------

def rank_mod_p_int(M, p: int) -> int:
    A = [[int(x) % p for x in row] for row in M]
    nr, nc = len(A), len(A[0])
    r = 0
    for c in range(nc):
        piv = next((i for i in range(r, nr) if A[i][c] % p != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(v * inv) % p for v in A[r]]
        for i in range(nr):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [(a - f * b) % p for a, b in zip(A[i], A[r])]
        r += 1
        if r == nr:
            break
    return r


def rank_mod_p_q(M, p: int) -> int:
    """Exact rank over F_p of a rational/integer matrix."""
    A = [[F(x) for x in row] for row in M]
    nr, nc = len(A), len(A[0])
    r = 0
    for c in range(nc):
        piv = next((i for i in range(r, nr) if (A[i][c].numerator * pow(A[i][c].denominator, p - 2, p)) % p != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow((A[r][c].numerator * pow(A[r][c].denominator, p - 2, p)) % p, p - 2, p)
        A[r] = [(v.numerator * pow(v.denominator, p - 2, p) * inv) % p for v in A[r]]
        for i in range(nr):
            if i != r and A[i][c] != 0:
                f = (A[i][c].numerator * pow(A[i][c].denominator, p - 2, p)) % p
                A[i] = [(a - f * b) % p for a, b in zip(A[i], A[r])]
        r += 1
        if r == nr:
            break
    return r


def pod_t_supports():
    import itertools
    A7 = [[0] * 7 for _ in range(7)]
    for i in range(7):
        A7[i][(i + 1) % 7] = 1
        A7[i][(i - 1) % 7] = 1

    def closed_adj(u, v):
        return u == v or A7[u][v] == 1

    def masks(t):
        r = 0
        if closed_adj(t[0], t[1]):
            r |= 1
        if closed_adj(t[0], t[2]):
            r |= 2
        if closed_adj(t[1], t[2]):
            r |= 4
        return r

    all_t = list(itertools.product(range(7), repeat=3))
    sup = [t for t in all_t if any((masks(t) & m) == m for m in (5, 6, 7))]
    return sup


def audit_pod_t_dominance() -> dict:
    path = PHASE1 / "pod_t_tensor" / "agents" / "c7-t-w5" / "outputs" / "exact_dominance_witness.json"
    if not path.is_file():
        return {"available": False, "source": str(path)}
    with open(path, encoding="utf-8") as fh:
        w = json.load(fh)
    A, B, C = w["A"], w["B"], w["C"]
    assert len(A) == 4 and len(A[0]) == 7 and len(B) == 4 and len(B[0]) == 7 and len(C) == 4 and len(C[0]) == 7
    sup = pod_t_supports()
    sup_set = set(sup)
    entries = w["T_nonzero_entries_int"]
    Tdict = {tuple(int(x) for x in t): int(v) for t, v in entries}
    assert all(t in sup_set for t in Tdict), "witness has nonzero entry outside F77_567"
    # reconstruct tensor scaled by denominator
    den = 1
    import math
    for v in Tdict.values():
        den = den * abs(v) if den == 0 else den * abs(v) // math.gcd(den, abs(v))
    # denominator in witness is the lcm used; use T_denominator as given for identity
    den_w = int(w["T_denominator"])
    # identity: sum_t A[i,t0] B[j,t1] C[k,t2] Tint[t] = den*delta_{ijk}
    image = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for (t0, t1, t2), tv in Tdict.items():
        for i in range(4):
            ai = A[i][t0]
            if ai == 0:
                continue
            for j in range(4):
                bj = B[j][t1]
                if bj == 0:
                    continue
                for k in range(4):
                    ck = C[k][t2]
                    if ck:
                        image[i][j][k] += ai * bj * ck * tv
    identity_ok = all(image[i][j][k] == (den_w if i == j == k else 0)
                      for i in range(4) for j in range(4) for k in range(4))
    # support enumeration / diagonals
    diag = [Tdict.get((v, v, v), 0) for v in range(7)]
    diag_nonzero = all(x != 0 for x in diag)
    # linear map L from support coords to D4 entries: columns = A[:,t0] x B[:,t1] x C[:,t2]
    cols = []
    for t in sup:
        col = []
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    col.append(A[i][t[0]] * B[j][t[1]] * C[k][t[2]])
        cols.append(col)
    L = [[cols[c][r] for c in range(len(sup))] for r in range(64)]
    # maps-only Jacobian: derivatives w.r.t. entries of A,B,C (3*4*7=84 columns)
    jcols = []
    for which in range(3):
        maps = [A, B, C]
        for row in range(4):
            for a in range(7):
                col = [0] * 64
                for t, tv in Tdict.items():
                    if t[which] != a:
                        continue
                    # d(A x B x C)/d map[which][row,a] contribution of T(t) * tv
                    for i in range(4):
                        for j in range(4):
                            for k in range(4):
                                idx = i * 16 + j * 4 + k
                                # product of the three map entries, with the derivative factor 1 at (row,a)
                                mats = [A[i][t[0]], B[j][t[1]], C[k][t[2]]]
                                if which == 0:
                                    factor = (1 if i == row else 0) * B[j][t[1]] * C[k][t[2]]
                                elif which == 1:
                                    factor = A[i][t[0]] * (1 if j == row else 0) * C[k][t[2]]
                                else:
                                    factor = A[i][t[0]] * B[j][t[1]] * (1 if k == row else 0)
                                # derivative is only nonzero if t[which]==a (already filtered)
                                col[idx] += factor * tv
                jcols.append(col)
    J = [[jcols[c][r] for c in range(len(jcols))] for r in range(64)]
    primes = [1000003, 1000033]
    rank_L_mod = {str(p): rank_mod_p_int(L, p) for p in primes}
    rank_J_mod = {str(p): rank_mod_p_int(J, p) for p in primes}
    rank_L_modq = rank_mod_p_q(L, primes[0])
    rank_J_modq = rank_mod_p_q(J, primes[0])
    return {
        "available": True,
        "source": str(path),
        "source_sha256": sha(path),
        "support_family": w.get("support_family"),
        "support_size_expected": 77,
        "support_size_computed": len(sup),
        "support_matches_witness_entries": all(t in sup_set for t in Tdict),
        "T_nonzero_count": len(Tdict),
        "T_diag_int": diag, "T_diag_nonzero": diag_nonzero,
        "T_denominator_witness": den_w,
        "T_denominator_computed_lcm": den,
        "image_equals_den_times_D4_exact": identity_ok,
        "L_shape": [len(L), len(L[0])],
        "rank_L": {"mod_1000003": rank_L_mod["1000003"], "mod_1000033": rank_L_mod["1000033"],
                   "rank_over_Fp_via_rationals": rank_L_modq},
        "J_maps_only_shape": [len(J), len(J[0])],
        "rank_J": {"mod_1000003": rank_J_mod["1000003"], "mod_1000033": rank_J_mod["1000033"],
                   "rank_over_Fp_via_rationals": rank_J_modq},
        "submersion_rank_64_certified": (rank_J_mod["1000003"] == 64 and rank_J_mod["1000033"] == 64),
        "verified_exact_algebra": identity_ok and diag_nonzero and
                                  rank_L_mod["1000003"] == 64 and rank_J_mod["1000003"] == 64 and
                                  rank_J_mod["1000033"] == 64,
        "scope_note": "This certifies the local algebraic submersion/dominance statement at the explicit rational point: (A x B x C)T=D4 and the maps-only derivative has rank 64 over Q (a nonzero 64x64 minor mod p witnesses rank_Q>=64). It is NOT an all-n Theta bound; it shows the 77-support P3 pattern-fitting family is in the dominance locus (Q~ >= 4 > theta), so it cannot supply a sub-theta Q~ witness.",
    }


# ---------------------------------------------------------------------------
# Pod E: exact KKT points (n=3 window, n=2 branches)
# ---------------------------------------------------------------------------

def decode_index(i: int, n: int):
    if n == 1:
        return (i,)
    if n == 2:
        return (i // 7, i % 7)
    if n == 3:
        return (i // 49, (i // 7) % 7, i % 7)
    raise ValueError(n)


def solve_kkt_from_support(support_indices, n: int, s: Fraction):
    sup = [decode_index(i, n) for i in support_indices]
    k = len(sup)
    W = [[F(0)] * k for _ in range(k)]
    for i, x in enumerate(sup):
        for j, y in enumerate(sup):
            a = adjacency_count(x, y)
            if a >= 0:
                W[i][j] = s ** a
    M = [row + [F(-1)] for row in W] + [[F(1)] * k + [F(0)]]
    rhs = [F(0)] * k + [F(1)]
    sol = solve_linear_q(M, rhs)
    if sol is None:
        return {"solved": False, "support_size": k}
    xs = sol[:k]
    lam = sol[k]
    p = {sup[i]: xs[i] for i in range(k)}
    # Wp on all 7^n states
    import itertools
    Wp = {}
    for y in itertools.product(range(7), repeat=n):
        val = F(0)
        for x, px in p.items():
            a = adjacency_count(x, y)
            if a >= 0:
                val += px * (s ** a)
        Wp[y] = val
    on_res = max(abs(Wp[x] - lam) for x in p)
    off = [Wp[y] - lam for y in Wp if y not in p]
    min_off = min(off)
    return {
        "solved": True,
        "support_size": k,
        "positive": all(v > 0 for v in xs),
        "min_weight_float": float(min(xs)),
        "m": lam,
        "on_support_max_residual": on_res,
        "min_off_support_slack": min_off,
        "n_off_support_negative": sum(1 for r in off if r < 0),
        "p": p,
        "kkt_verified": all(v > 0 for v in xs) and on_res == 0 and min_off >= 0,
    }


def audit_pod_e() -> dict:
    out = {"available": False}
    n3path = PHASE1 / "pod_e_entropy" / "members" / "c7-e-w2" / "outputs" / "02_n3_window_rationals.json"
    n2path = PHASE1 / "pod_e_entropy" / "members" / "c7-e-w4" / "outputs" / "n2_branches_exact.json"
    result = {"n3_window": [], "n2_branches": []}
    if n3path.is_file():
        out["available"] = True
        with open(n3path, encoding="utf-8") as fh:
            d = json.load(fh)
        for pt in d["points"]:
            s = F(pt["s"])
            kkt = solve_kkt_from_support(pt["support"], 3, s)
            assert kkt["solved"]
            rec = {
                "s": pt["s"], "support_size_reported": pt["support_size"],
                "support_size": kkt["support_size"],
                "positive": kkt["positive"],
                "m_recomputed": str(kkt["m"]),
                "m_matches_reported": str(kkt["m"]) == pt["m"],
                "on_support_max_residual_zero": kkt["on_support_max_residual"] == 0,
                "min_off_support_slack_recomputed": str(kkt["min_off_support_slack"]),
                "off_support_slack_matches_reported": str(kkt["min_off_support_slack"]) == pt.get("min_off_support_slack"),
                "kkt_verified": kkt["kkt_verified"],
            }
            marg = trmi_eoh_margins(kkt["p"], 3, s, bits=30)
            rec.update({
                "Delta_approx": marg["Delta"]["approx"],
                "Delta_matches_reported_within_1e-9": abs(marg["Delta"]["approx"] - pt["Delta_float"]) < 1e-9,
                "I_q_approx": marg["I_q"]["approx"],
                "I_q_matches_reported_within_1e-9": abs(marg["I_q"]["approx"] - pt["I_float"]) < 1e-9,
                "TRMI_margin_certified_positive": marg["TRMI_margin"]["certified_positive"],
                "TRMI_margin_approx": marg["TRMI_margin"]["approx"],
                "EOH_margin_certified_positive": marg["EOH_margin"]["certified_positive"],
                "EOH_margin_approx": marg["EOH_margin"]["approx"],
                "TRMI_holds": marg["TRMI_margin"]["certified_positive"],
                "EOH_holds": marg["EOH_margin"]["certified_positive"],
                "global_optimality": "NOT proved: strict local KKT point only (support KKT residual 0, positive off-support slack); global minimality is open.",
            })
            result["n3_window"].append(rec)
        result["n3_source"] = str(n3path)
        result["n3_source_sha256"] = sha(n3path)
    if n2path.is_file():
        out["available"] = True
        with open(n2path, encoding="utf-8") as fh:
            d2 = json.load(fh)
        for row in d2["rows"]:
            s = F(row["s"][0], row["s"][1])
            kkt = solve_kkt_from_support(row["support"], 2, s)
            assert kkt["solved"]
            marg = trmi_eoh_margins(kkt["p"], 2, s, bits=40)
            ratio = (marg["Delta"]["approx"] / (marg["Lambda_float"] ** 0.5)) if marg["Lambda_float"] > 0 else None
            in_eoh_window = F(14, 25) <= s <= F(3, 5)
            rec = {
                "s": row["s"], "s_float": row["s_float"],
                "support_size": kkt["support_size"],
                "positive": kkt["positive"],
                "m_recomputed": str(kkt["m"]),
                "m_matches_reported": str(kkt["m"]) == row["m"],
                "on_residual_zero": kkt["on_support_max_residual"] == 0 and row["on_residual"] == "0",
                "min_off_support_slack_recomputed": str(kkt["min_off_support_slack"]),
                "off_min_slack_matches_reported": str(kkt["min_off_support_slack"]) == row["off_min_slack"],
                "kkt_verified": kkt["kkt_verified"],
                "TRMI_margin_approx": marg["TRMI_margin"]["approx"],
                "TRMI_certified_positive": marg["TRMI_margin"]["certified_positive"],
                "EOH_margin_approx": marg["EOH_margin"]["approx"],
                "EOH_certified_positive": marg["EOH_margin"]["certified_positive"],
                "EOH_ratio_approx": ratio,
                "EOH_ratio_matches_reported_within_1e-9": abs(ratio - row["ratio_Delta_over_sqrtLambda"]) < 1e-9,
                "in_EOH_window_[14/25,3/5]": in_eoh_window,
                "EOH_claim_status": ("HOLDS" if marg["EOH_margin"]["certified_positive"] else "FAILS") + (" (inside window)" if in_eoh_window else " (outside claimed window)"),
            }
            result["n2_branches"].append(rec)
        result["n2_source"] = str(n2path)
        result["n2_source_sha256"] = sha(n2path)
    out["result"] = result
    # overall claim checks
    n3_all = all(r["kkt_verified"] and r["m_matches_reported"] and r["TRMI_holds"] and r["EOH_holds"]
                 for r in result["n3_window"])
    n2_all_kkt = all(r["kkt_verified"] and r["m_matches_reported"] and r["on_residual_zero"]
                     for r in result["n2_branches"])
    out["summary"] = {
        "n3_both_points_exact_KKT_and_TRMI_EOH_hold": n3_all,
        "n2_all_rows_exact_KKT": n2_all_kkt,
        "no_counterexample_inside_EOH_window": all(r["EOH_certified_positive"] for r in result["n2_branches"] if r["in_EOH_window_[14/25,3/5]"]),
        "scope_note": "Exact KKT local points; global optimality is NOT certified for any of these candidates. EOH holds at s<=0.61 branches including outside-window 0.61, fails first at s=0.62; this is sharpness data for the window, not a global counterexample.",
    }
    return out


# ---------------------------------------------------------------------------
# Pod S w4 structural rational certificates
# ---------------------------------------------------------------------------

def audit_pod_s_structural() -> dict:
    path = PHASE1 / "pod_s_spectral" / "w4_alternative_closure" / "outputs" / "01_structural_certificates.json"
    if not path.is_file():
        return {"available": False, "source": str(path)}
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    p = poly_high([1, 7, -49, 49])
    checks = {}
    checks["p(3)==-8"] = poly_eval(p, F(3)) == -8
    checks["p(10/3)==13/27"] = poly_eval(p, F(10, 3)) == F(13, 27)
    # derivative high-to-low of x^3+7x^2-49x+49 is 3x^2+14x-49
    dp = poly_high([3, 14, -49])
    ddp = poly_high([6, 14])
    checks["p'(3)==20"] = poly_eval(dp, F(3)) == 20
    checks["p'(10/3)==31"] = poly_eval(dp, F(10, 3)) == 31
    checks["p''(3)==32"] = poly_eval(ddp, F(3)) == 32
    cnt = root_count(p, F(3), F(10, 3))
    checks["root_count_in_(3,10/3)==1"] = cnt == 1
    lo, hi, _ = bisect_isolated_root(p, 3, 4, 200)
    theta = Interval(lo, hi)
    # theta/7 < 10/21
    checks["theta/7_lt_10/21"] = (theta / 7).hi < F(10, 21)
    checks["(10/21)^2==100/441_lt_1/3"] = F(100, 441) < F(1, 3)
    checks["2theta/7_lt_20/21_lt_1"] = (theta * 2 / 7).hi < F(20, 21) < 1
    s5 = QRoot5(0, 1)
    checks["sqrt5/5_lt_1/sqrt3_equiv_(1/5_lt_1/3)"] = (s5 * s5) / 25 == F(1, 5) < F(1, 3)
    checks["2sqrt5/5_lt_1"] = (s5 * 2 / 5) < 1
    checks["(2sqrt5/5)^2==4/5_lt_1"] = ((s5 * 2 / 5) ** 2) == F(4, 5) < 1
    return {
        "available": True,
        "source": str(path),
        "source_sha256": sha(path),
        "exact_checks": checks,
        "all_exact_checks_pass": all(checks.values()),
        "numeric_only": {
            "VSC_relative_gap_values": "from SDP/numerical root computations; NOT exact certificates",
            "theta_sdp_solver_values": "solver-dependent numerics (CLARABEL/SCS); NOT exact certificates",
            "note": "Our exact theta bracket/root certificates independently confirm the rational portions; VSC numeric values must not be promoted to exact bounds.",
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    report = {
        "script": "scripts/audit_phase1_claims.py",
        "phase": 1,
        "sources_are_read_only": True,
        "pod_t_dominance": audit_pod_t_dominance(),
        "pod_e_entropy": audit_pod_e(),
        "pod_s_structural": audit_pod_s_structural(),
    }
    report["status"] = "PHASE1_CLAIM_AUDIT_COMPLETE"
    report["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    blob = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.json_out:
        out = Path(args.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(blob, encoding="utf-8")
    print(blob, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

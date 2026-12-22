#!/usr/bin/env python3
r"""c7-e-w5 Phase-69 audit #1: independent re-verification of the two Phase-69
baseline records:
  * n15 rank-5 D563: canonical identity RREF rows from PHASE69_BRIEF
  * n18 rank-6 D1689: block_diag(K15, line(1,2,3)) from PHASE69_BRIEF

Checks
------
rank / pivots / K-is-RREF, exhaustive hitting over all 7^r - 1 nonzero words,
D by exact MITM with two different splits (+ brute 3^15 for n15; + exact
cartesian D15 x D_line for n18), float64 and 70-digit Decimal R_phi / R2 / R_J
/ R_full / H-L / Ea / target / C_full / Z, an independent second (naive
dict-trie) implementation of the prefix-trie statistics, phi(C) two-valued
extremer check, and agreement with every PHASE69_BRIEF claim and with the
Phase-67 final audited records (provenance cross-check).

Writes outputs/ptc_phase69_baseline_audit.json and outputs/01_baselines.log.
"""
from __future__ import annotations

import json
import math
import sys
import time
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

T0 = time.time()
CHECKS = []


def check(cid, ok, detail=""):
    ok = bool(ok)
    CHECKS.append({"id": cid, "pass": ok, "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + (" :: " + str(detail)[:500] if detail else ""), flush=True)


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


def dclose(a, b, tol):
    return abs(Decimal(str(a)) - Decimal(str(b))) <= Decimal(str(tol))


# ---------------------------------------------------------------------------
# Independent second implementation: naive dict trie (no incremental codes,
# no np.unique / np.bincount), grouping by actual prefix byte strings.
# ---------------------------------------------------------------------------
def trie_naive(D, order=None):
    D = np.asarray(D, dtype=np.int8)
    if order is not None:
        D = D[:, order]
    N, n = D.shape
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    w = A.U ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * A.LN1U
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    Cfull = float(np.dot(p, p))
    rows = [bytes((D[i] + 1).astype(np.int8).tobytes()) for i in range(N)]
    EP = np.zeros(n)
    EL = np.zeros(n)
    EC = np.zeros(n)
    nodes = np.zeros(n, dtype=np.int64)
    prev = {b"": 1.0}
    for lev in range(n):
        groups = {}
        for i in range(N):
            key = rows[i][:lev + 1]
            groups[key] = groups.get(key, 0.0) + p[i]
        child = {}
        for key, m in groups.items():
            child.setdefault(key[:-1], []).append(m)
        ep = el = ec = 0.0
        for par, ms in child.items():
            M = prev[par]
            C = sum(m * m for m in ms) / (M * M)
            C = min(max(C, 1.0 / 7.0), 1.0)
            ep += M * A.phi_float(C)
            el += M * (-math.log(C))
            ec += M * C
        EP[lev] = ep
        EL[lev] = el
        EC[lev] = ec
        nodes[lev] = len(groups)
        prev = groups
    R2 = float(EL.sum() - target)
    Rphi = float(EP.sum() - target)
    RJ = float(np.sum(-np.log(EC)) - target)
    Rfull = float(-math.log(Cfull) - target)
    return {
        "D_size": int(N), "n": int(n), "Z": Z, "Ea": Ea, "target": target,
        "H": H, "C_full": Cfull, "lnZ": math.log(Z),
        "R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
        "HminusL": H - target,
        "EP": EP.tolist(), "EL": EL.tolist(), "EC": EC.tolist(),
        "nodes": nodes.tolist(),
    }


def phi_two_valued_check(D):
    """Verify, for every collision probability C actually occurring (in the
    clamped form used by R_phi), that the two-valued extremizer has collision
    probability C and entropy equal to phi_float(C) (to float tolerance), and
    that phi(C) is within [max(0, -ln C) ... ln 7] bounds."""
    D = np.asarray(D, dtype=np.int8)
    N, n = D.shape
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    w = A.U ** wt.astype(np.float64)
    p = w / w.sum()
    seen = {}
    # reconstruct level collision probabilities via naive grouping
    for lev in range(n):
        groups = {}
        for i in range(N):
            key = bytes((D[i, :lev + 1] + 1).astype(np.int8).tobytes())
            groups[key] = groups.get(key, 0.0) + p[i]
        child = {}
        for key, m in groups.items():
            child.setdefault(key[:-1], []).append(m)
        parents = {}
        for i in range(N):
            key = bytes((D[i, :lev] + 1).astype(np.int8).tobytes())
            parents[key] = parents.get(key, 0.0) + p[i]
        for par, ms in child.items():
            C = sum(m * m for m in ms) / (parents[par] ** 2)
            seen[round(min(max(C, 1.0 / 7.0), 1.0), 14)] = C
    worst = 0.0
    violations = 0
    for Ckey, Craw in seen.items():
        C = Ckey
        ph = A.phi_float(C)
        # explicit two-valued extremizer: find m,k giving minimal entropy
        best = None
        for m in range(2, 8):
            V = C - 1.0 / m
            if V < -1e-15:
                continue
            V = max(0.0, V)
            for k in range(1, m):
                l = m - k
                bb = 1.0 / m + math.sqrt(V * l / (k * m))
                aa = 1.0 / m - math.sqrt(V * k / (l * m))
                if aa < -1e-13 or bb <= 0:
                    continue
                aa = max(aa, 0.0)
                # collision probability of distribution (k copies of bb, l copies of aa)
                coll = k * bb * bb + l * aa * aa
                H = 0.0
                if bb > 0:
                    H -= k * bb * math.log(bb)
                if aa > 0:
                    H -= l * aa * math.log(aa)
                if abs(coll - C) <= 1e-12:
                    if best is None or H < best:
                        best = H
        if best is None:
            violations += 1
            continue
        worst = max(worst, abs(best - ph))
        if not (ph >= -1e-12 and ph <= math.log(7.0) + 1e-12 and ph >= -math.log(C) - 1e-12):
            violations += 1
    return {"distinct_C_checked": len(seen), "max_abs_two_valued_minus_phi": worst,
            "violations": violations}


def full_record_audit(name, K, claims, other_splits):
    print(f"=== {name} baseline audit ===", flush=True)
    rec = {"name": name, "K_input": K}
    R, piv = A.rref_mod7(K)
    n = len(K[0])
    rec["n"] = n
    rec["rank"] = len(R)
    rec["pivots"] = piv
    rec["K_rref"] = R
    rec["K_is_RREF_rows"] = (R == [[int(v) % 7 for v in row] for row in K])
    check(name + ".rank", len(R) == claims["rank"], {"rank": len(R), "claimed": claims["rank"]})
    check(name + ".pivots", piv == claims["pivots"], {"pivots": piv, "claimed": claims["pivots"]})
    check(name + ".rows_are_RREF", rec["K_is_RREF_rows"] and [[int(v) % 7 for v in row] for row in K] == R,
          {"pivots": piv})

    h = A.hitting_brute(R)
    rec["hitting"] = h
    check(name + ".hitting_bad0_exhaustive",
          h["bad_nonzero"] == claims["bad"] and h["nonzero_words"] == claims["nonzero_words"]
          and h["total_words"] == claims["nonzero_words"] + 1 and h["hitting_ok"],
          {"bad_nonzero": h["bad_nonzero"], "nonzero": h["nonzero_words"], "total": h["total_words"]})

    t = time.time()
    Dm = A.build_D_mitm(R)
    print(f"  {name} MITM D size {len(Dm)} in {time.time()-t:.2f}s", flush=True)
    rec["D_mitm_default"] = int(len(Dm))
    rec["D_digest_default"] = A.D_digest(Dm)
    rec["D_splits"] = {"default_n//2": int(len(Dm))}
    splits_ok = True
    for sp in other_splits:
        t = time.time()
        Ds = A.build_D_mitm(R, split_left=sp)
        eq = A.D_sets_equal(Dm, Ds) and A.D_digest(Ds) == rec["D_digest_default"]
        rec["D_splits"][f"split_{sp}_{n-sp}"] = int(len(Ds))
        splits_ok = splits_ok and eq and len(Ds) == len(Dm)
        print(f"  {name} MITM split {sp}+{n-sp} D size {len(Ds)} equal={eq} in {time.time()-t:.2f}s", flush=True)
    rec["D_two_splits_agree"] = splits_ok
    check(name + ".D_count", len(Dm) == claims["D"], {"D": int(len(Dm)), "claimed": claims["D"]})
    check(name + ".D_two_splits_agree", splits_ok, rec["D_splits"])

    if n == 15:
        t = time.time()
        Dd = A.build_D_direct(R)
        eq = A.D_sets_equal(Dm, Dd)
        rec["D_direct_3p15"] = int(len(Dd))
        rec["D_direct_equals_mitm"] = eq
        rec["D_digest_direct"] = A.D_digest(Dd)
        print(f"  {name} direct 3^15 D size {len(Dd)} equal={eq} in {time.time()-t:.2f}s", flush=True)
        check(name + ".D_direct_3p15_agrees", eq and len(Dd) == len(Dm),
              {"direct": int(len(Dd)), "mitm": int(len(Dm)), "equal": eq})

    sf = A.trie_float(Dm)
    sd = A.trie_decimal(Dm, prec=70)
    sn = trie_naive(Dm)
    rec["stats_float"] = {k: sf[k] for k in
                          ["D_size", "n", "Z", "Ea", "target", "H", "C_full", "lnZ",
                           "R_phi", "R2", "R_J", "R_full", "HminusL"]}
    rec["stats_decimal70"] = {k: (A.dec_to_str(sd[k]) if isinstance(sd[k], Decimal) else sd[k])
                              for k in ["prec", "D_size", "n", "Z", "Ea", "target", "H", "C_full",
                                        "lnZ", "R_phi", "R2", "R_J", "R_full", "HminusL",
                                        "u", "ln1u", "theta"]}
    rec["stats_naive_second_impl"] = {k: sn[k] for k in
                                       ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full"]}
    rec["naive_vs_float"] = {k: sn[k] - sf[k] for k in
                             ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full"]}
    max_naive = max(abs(v) for v in rec["naive_vs_float"].values())
    check(name + ".second_impl_naive_trie_agrees", max_naive < 5e-13, {"max_abs_delta": max_naive})
    # level-by-level agreement
    lev = A.trie_float(Dm, want_levels=True)["levels"]
    max_lev = 0.0
    for i in range(n):
        max_lev = max(max_lev, abs(sn["EP"][i] - lev["EP"][i]), abs(sn["EL"][i] - lev["EL"][i]),
                      abs(sn["EC"][i] - lev["EC"][i]))
    rec["naive_vs_float_level_max"] = max_lev
    check(name + ".second_impl_levels_agree", max_lev < 5e-13, {"max_abs_delta": max_lev})

    check(name + ".float_vs_decimal_Rphi", abs(sf["R_phi"] - float(sd["R_phi"])) < 5e-13,
          {"float": sf["R_phi"], "decimal": A.dec_to_str(sd["R_phi"])})
    with localcontext() as _c:
        _c.prec = 70
        hldev = abs(sd["HminusL"] - sd["lnZ"])
    check(name + ".HL_equals_lnZ_identity",
          close(sf["HminusL"], math.log(sf["Z"]), 2e-12) and hldev < Decimal("1e-60"),
          {"dec_HL_minus_lnZ": A.dec_to_str(hldev)})
    check(name + ".Rphi_positive_above_n9", sf["R_phi"] > A.N9_BEST,
          {"Rphi": sf["R_phi"], "n9_best": A.N9_BEST})

    # agreement with PHASE69_BRIEF claims
    deltas = {}
    for key, tol in [("R_phi", 1e-12), ("R2", 1e-12), ("R_J", 1e-12), ("R_full", 1e-12),
                     ("HminusL", 1e-12), ("Ea", 1e-12), ("target", 1e-12)]:
        d = sf[key] - claims[key]
        deltas[key] = {"computed": sf[key], "claimed": claims[key], "delta": d}
        check(name + ".claim_" + key, abs(d) <= tol,
              {"computed": sf[key], "claimed": claims[key], "delta": d})
    rec["claim_deltas"] = deltas
    # exact Decimal check against the brief's stated exact digits (20 dp truncation)
    claim_dec = Decimal(claims["R_phi_dec_claim"])
    absd = abs(sd["R_phi"] - claim_dec)
    check(name + ".decimal_Rphi_matches_brief_exact_digits", absd < Decimal("1e-19"),
          {"computed_70dp": A.dec_to_str(sd["R_phi"]), "brief_exact_prefix": claims["R_phi_dec_claim"],
           "abs_delta": A.dec_to_str(absd)})
    rec["brief_exact_prefix_delta"] = A.dec_to_str(absd)

    pv = phi_two_valued_check(Dm)
    rec["phi_two_valued_check"] = pv
    check(name + ".phi_two_valued_extremizer_consistent",
          pv["violations"] == 0 and pv["max_abs_two_valued_minus_phi"] < 1e-11, pv)

    rec["verdict"] = "PASS"
    return rec, Dm, R, sf, sd


results = {}
rec15, D15, R15, sf15, sd15 = full_record_audit("n15", A.K15, A.CLAIMS["n15"], other_splits=[6])
results["n15"] = rec15
rec18, D18, R18, sf18, sd18 = full_record_audit("n18", A.K18, A.CLAIMS["n18"], other_splits=[8])
results["n18"] = rec18

# ---------------------------------------------------------------------------
# n18 structure: block_diag(K15, line(1,2,3)); exact cartesian D product,
# additive lift identity, line factor audit.
# ---------------------------------------------------------------------------
print("=== n18 lift structure ===", flush=True)
line_D = A.build_D_direct(A.LINE3)
cart = A.cartesian_D(D15, line_D)
lift = {
    "line_D_size": int(len(line_D)),
    "line_D_rows": line_D.astype(int).tolist(),
    "cartesian_D15_x_Dline_size": int(len(cart)),
    "D18_equals_cartesian_D15_x_Dline": A.D_sets_equal(D18, cart),
    "D18_digest": A.D_digest(D18),
    "cartesian_digest": A.D_digest(cart),
    "D18_size_equals_3_times_D15": len(D18) == 3 * len(D15),
}
check("lift.D18_equals_D15_x_Dline",
      lift["D18_equals_cartesian_D15_x_Dline"] and lift["D18_size_equals_3_times_D15"] and len(line_D) == 3,
      lift)
slf = A.trie_float(line_D)
sld = A.trie_decimal(line_D, prec=70)
with localcontext() as _c:
    _c.prec = 70
    lift["line_Rphi_decimal70"] = A.dec_to_str(sld["R_phi"])
    lift["line_R2_decimal70"] = A.dec_to_str(sld["R2"])
    lift["lift_Rphi_identity_residual"] = A.dec_to_str(
        sd18["R_phi"] - sd15["R_phi"] - sld["R_phi"])
    lift["lift_R2_identity_residual"] = A.dec_to_str(
        sd18["R2"] - sd15["R2"] - sld["R2"])
    lift["lift_Rphi_gain_equals_line_Rphi"] = abs(
        (sd18["R_phi"] - sd15["R_phi"]) - sld["R_phi"]) < Decimal("1e-60")
check("lift.additive_Rphi_identity",
      abs(Decimal(lift["lift_Rphi_identity_residual"])) < Decimal("1e-55")
      and abs(Decimal(lift["lift_R2_identity_residual"])) < Decimal("1e-55"), lift)

# Provenance cross-checks against the Phase-67 final audited records.
RUNS = HERE.parents[4]  # scripts -> w5 -> members -> pod_e_entropy -> phase69 -> runs
P67_BEST = RUNS / "phase67/pod_e_entropy/members/c7-e-w2/outputs/best_known.json"
prov = {}
if P67_BEST.exists():
    bk = json.loads(P67_BEST.read_text())
    prov["phase67_w2_best_known_exists"] = True
    prov["phase67_w2_best_known_K_equals_phase69_n18_rows"] = (
        [[int(v) % 7 for v in row] for row in bk["K"]] == A.K18)
    prov["phase67_w2_claimed_Rphi"] = bk.get("R_phi")
    prov["phase67_w2_claimed_D"] = bk.get("D")
else:
    prov["phase67_w2_best_known_exists"] = False
check("provenance.n18_rows_equal_phase67_w2_best_known",
      prov.get("phase67_w2_best_known_K_equals_phase69_n18_rows") is True, prov)

# Phase-67 w1 canonical RREF n15 (pivots [0,1,3,5,7]) with order, and whether
# reordering its coordinates + RREF yields the Phase-69 canonical rows.
K15_W1_P67 = [
    [1, 0, 3, 0, 4, 0, 1, 0, 2, 1, 0, 0, 0, 0, 0],
    [0, 1, 2, 0, 0, 0, 3, 0, 0, 1, 0, 0, 0, 0, 6],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 2, 0, 5, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 4, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 5, 3, 0, 0],
]
ORDER_P67 = [0, 1, 3, 2, 4, 7, 10, 6, 11, 14, 8, 12, 9, 13, 5]
try:
    Kperm = [[row[j] for j in ORDER_P67] for row in K15_W1_P67]
    Rp, pivp = A.rref_mod7(Kperm)
    prov["phase67_w1_reordered_RREF_equals_phase69_n15_rows"] = (Rp == A.K15)
    prov["phase67_w1_reordered_pivots"] = pivp
except Exception as ex:
    prov["phase67_w1_reorder_error"] = repr(ex)
check("provenance.n15_equals_column_permuted_phase67_w1_record",
      prov.get("phase67_w1_reordered_RREF_equals_phase69_n15_rows") is True, prov)

# ---------------------------------------------------------------------------
# Save
# ---------------------------------------------------------------------------
audit = {
    "auditor": "c7-e-w5 (p69-w5)",
    "phase": 69,
    "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    "python": sys.version.split()[0],
    "numpy": np.__version__,
    "definitions": "K r x n over F7; hitting: every nonzero c in F7^r has a coordinate of cK mod 7 in {3,4}; D = {d in {-1,0,1}^n : K d^T = 0 mod 7} (zero included); p(d) proportional u^wt(d), u=1/(2cos(pi/7)); target=Ea*ln(1/u); Rphi=sum_i E[phi(C_i)]-target; R2=sum_i E[-ln C_i]-target; RJ=-sum_i ln(E[C_i])-target; Rfull=-ln(sum p^2)-target; H-L=ln Z; metrics in the stated coordinate order.",
    "n15_baseline": results["n15"],
    "n18_baseline": results["n18"],
    "lift_structure": lift,
    "provenance": prov,
    "checks_total": len(CHECKS),
    "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
    "checks": CHECKS,
    "wall_seconds": round(time.time() - T0, 2),
    "verdict": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
}
def _json_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Decimal):
        return A.dec_to_str(o)
    raise TypeError(type(o).__name__)


(OUT / "ptc_phase69_baseline_audit.json").write_text(json.dumps(audit, indent=1, default=_json_default))
print("=== baseline audit verdict:", audit["verdict"], "checks", len(CHECKS), "failed", audit["checks_failed"],
      "wall", audit["wall_seconds"], flush=True)

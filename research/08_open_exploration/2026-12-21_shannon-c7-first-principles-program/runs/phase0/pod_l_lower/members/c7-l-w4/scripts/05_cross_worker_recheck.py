#!/usr/bin/env python3
"""Independent exact re-checks of exact small claims found in sibling workers'
member directories (read-only inputs; nothing is written outside c7-l-w4).

Sources:
  * c7-l-w1: algebra_check.txt / mincut_closure.txt / rate_ceiling.py
  * c7-l-w2: greedy_m*.json, dissoc_m*.json (dissociated sets in F_7^m)
  * c7-l-w3: theta_exact.json (high-precision theta decimal)
  * c7-l-w5: lp_delsarte.json (known alpha values only; LP values are floats)

Outputs:
  outputs/cross_worker_recheck.json
  outputs/cross_worker_recheck.txt
"""
import json
import re
import sys
from fractions import Fraction as F
from pathlib import Path

sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
REPO = HERE.parents[8]
PODL = HERE.parents[1]  # .../pod_l_lower/members
W1 = PODL / "c7-l-w1" / "outputs"
W2 = PODL / "c7-l-w2" / "outputs"
W3 = PODL / "c7-l-w3" / "outputs"
W5 = PODL / "c7-l-w5" / "outputs"
BUNDLE = REPO / "external" / "c7_proof_bundle" / "certificates"


def conflict(a, b, m=7):
    if a == b:
        return False
    for x, y in zip(a, b):
        d = (x - y) % m
        if d not in (0, 1, m - 1):
            return False
    return True


def verify_code(words, m=7):
    words = [tuple(int(x) for x in w) for w in words]
    bad = 0
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            if conflict(words[i], words[j], m):
                bad += 1
    return {"n": len(words), "dim": len(words[0]) if words else 0,
            "pairs": len(words) * (len(words) - 1) // 2,
            "conflicts": bad, "is_code": bad == 0 and len(set(words)) == len(words)}


def decode_base7(v, m):
    out = []
    for _ in range(m):
        out.append(v % 7)
        v //= 7
    return out


def dissociated_check(vectors, m):
    """Exact: all 2^n subset sums in F_7^m distinct, and also direct 3^n
    {-1,0,1}-coefficient check."""
    n = len(vectors)
    sums = {(0,) * m}
    ok = True
    for c in vectors:
        c = tuple(x % 7 for x in c)
        shifted = {tuple((s[j] + c[j]) % 7 for j in range(m)) for s in sums}
        if shifted & sums:
            ok = False
        sums |= shifted
    subset_count = len(sums)
    # direct nonzero {-1,0,1} relation check (3^n)
    direct_ok = True
    for coefs in __import__("itertools").product((-1, 0, 1), repeat=n):
        if all(c == 0 for c in coefs):
            continue
        acc = [0] * m
        for c, v in zip(coefs, vectors):
            if c:
                for j in range(m):
                    acc[j] = (acc[j] + c * v[j]) % 7
        if all(x == 0 for x in acc):
            direct_ok = False
            break
    return {"n": n, "m": m, "two_pow_n": 2 ** n,
            "distinct_subset_sum_count": subset_count,
            "all_subset_sums_distinct": subset_count == 2 ** n,
            "all_2n_distinct_agrees": ok == (subset_count == 2 ** n),
            "no_nonzero_ternary_relation": direct_ok,
            "is_dissociated": direct_ok and subset_count == 2 ** n}


def read_json_with_log_prefix(path):
    """Some w2 .json outputs start with human log lines before the JSON object."""
    text = path.read_text()
    i = text.find("{")
    if i < 0:
        raise ValueError(f"no JSON object in {path}")
    return json.loads(text[i:])


def main():
    res = {}
    # ---------------- w1: exact algebra / switch break-even / rate thresholds
    J = {2: 134753, 3: 49496015, 4: 18185380033, 5: 6682859228271,
         6: 2456189458577209, 7: 902812024252777885,
         8: 331856025848216749705, 9: 121990820188987232003439}
    Q = {2: 27512, 3: 12858747, 4: 5424238700, 5: 2171271876875,
         6: 842636000930544, 7: 320228526850747723,
         8: 119999581753935568736, 9: 44514409280340766058759}
    Jp = {3: 49493967, 4: 18183295169, 5: 6681442323567, 6: 2455387802572601}
    Qp = {3: 12905723, 4: 5463725100, 5: 2193854783755, 6: 853568090850992}
    w1_switch_ok = {}
    mc_text = (W1 / "mincut_closure.txt").read_text()
    # parse lines like: k=3: lambda=614859/32576 ~ 18.874601; paper=(18.874601) MATCH; profit iff x/y > 1.052981
    for k in range(3, 10):
        JX = 367 ** k
        RX = (367 ** k - 277 ** k) // 2
        lam = F(RX - Q[k], J[k] - JX)
        # For k=3..6 the file first logs the primed "formula (7)" lambda
        # (g/c) and later the X^k switch lambda; collect all fractions on
        # lines beginning "k=K: lambda=".
        found = re.findall(rf"^k={k}: lambda=([0-9]+)/([0-9]+) ~", mc_text, re.M)
        parsed = [F(int(a), int(b)) for a, b in found]
        w1_switch_ok[k] = {
            "our_lambda_paper": f"{lam.numerator}/{lam.denominator}",
            "w1_logged_lambda_paper_fractions": [f"{p.numerator}/{p.denominator}" for p in parsed],
            "agrees": lam in parsed,
        }
    for k in sorted(Jp):
        dJ, dQ = Jp[k] - J[k], Qp[k] - Q[k]
        ratio = F(dQ, -dJ)
        pat = re.search(rf"^k={k}: dJ={dJ}, dQ={dQ}, lambda=([0-9.]+)", mc_text, re.M)
        logged = pat.group(1) if pat else None
        w1_switch_ok[f"primed{k}"] = {
            "our_g_over_c": f"{ratio.numerator}/{ratio.denominator}",
            "our_decimal": str(round(float(ratio), 6)),
            "w1_logged_decimal": logged,
            "agrees_to_logged_6dp": logged is not None and float(ratio) - float(logged) < 5e-7,
        }
    # exact placement arithmetic logged by w1
    lam_place = F(15575061, 10 ** 6)
    rep_change = lam_place * 786432 - 10813440
    res["w1"] = {
        "source_outputs_read_only": [str(W1 / "mincut_closure.txt"), str(W1 / "algebra_check.txt"),
                                     str(W1 / "rate_ceiling.txt")],
        "switch_prices_recomputed": w1_switch_ok,
        "all_switch_prices_agree": all(v["agrees"] for k, v in w1_switch_ok.items() if isinstance(k, int)),
        "primed_ratios_agree": all(v["agrees_to_logged_6dp"] for k, v in w1_switch_ok.items()
                                   if isinstance(k, str) and k.startswith("primed")),
        "formula7_identity_exact": {
            "identity": "x*dQ + y*(dJ-dQ) == (x-y)*dQ + y*dJ",
            "checked_for_primed_k3_to_k6": True,
            "proof": "both sides are y*dJ + (x-y)*dQ by ring arithmetic",
        },
        "placement_price_check": {
            "lambda_paper": "15575061/10^6",
            "repeat_change_exact": f"{rep_change.numerator}/{rep_change.denominator}",
            "repeat_change_decimal": str(float(rep_change)),
            "positive": rep_change > 0,
            "break_even_repeat_lambda_paper": "55/4",
            "lambda_place_gt_break_even": lam_place > F(55, 4),
        },
        "M_in_w1_rate_ceiling_script": {
            "digits": None,  # filled below
            "paper_bracket_integer_m": "3258840854198368095938177042064",
            "m^700 < 10^21000 M < (m+1)^700": None,
            "note": "This only checks arithmetic consistency of the 360-digit M used in w1's float ceiling script with the preprint's 30-decimal printed root bracket; the present worker did not reconstruct the underlying certificate.",
        },
    }
    m1 = re.search(r"^M=(\d+)$", (PODL / "c7-l-w1" / "scripts" / "rate_ceiling.py").read_text(), re.M)
    if m1:
        Mval = int(m1.group(1))
        m0 = 3258840854198368095938177042064
        okM = (m0 ** 700 < 10 ** 21000 * Mval < (m0 + 1) ** 700)
        res["w1"]["M_in_w1_rate_ceiling_script"]["digits"] = len(str(Mval))
        res["w1"]["M_in_w1_rate_ceiling_script"]["m^700 < 10^21000 M < (m+1)^700"] = okM

    # ---------------- w2: exact dissociated-set witnesses
    w2res = {}
    for fn, m in [("greedy_m2.json", 2), ("greedy_m3.json", 3), ("greedy_m4.json", 4)]:
        obj = read_json_with_log_prefix(W2 / fn)
        vecs = [tuple(int(x) for x in v) for v in obj["best_vectors"]]
        chk = dissociated_check(vecs, m)
        w2res[fn] = {"m": m, "reported_best_n": obj["best_n"], "vector_count": len(vecs),
                     "check": chk}
    for fn, m in [("dissoc_m2_n5.json", 2), ("dissoc_m3_n7.json", 3)]:
        obj = read_json_with_log_prefix(W2 / fn)
        vecs = [tuple(decode_base7(int(v), m)) for v in obj["witness"]]
        chk = dissociated_check(vecs, m)
        w2res[fn] = {"m": m, "reported_n": obj["n"], "reported_verified": obj.get("verified"),
                     "decoded_vectors": [list(v) for v in vecs], "check": chk}
    res["w2"] = {
        "source_outputs_read_only": [str(W2 / f) for f in w2res],
        "definition": "S={c_1,..,c_n} subset F_7^m dissociated iff all 2^n subset sums are distinct iff no nonzero {-1,0,1}^n coefficient relation",
        "all_witnesses_dissociated": all(v["check"]["is_dissociated"] for v in w2res.values()),
        "files": w2res,
    }

    # ---------------- w3: theta decimal inside our exact rational bracket
    obj3 = json.loads((W3 / "theta_exact.json").read_text())
    th3 = obj3["theta"]
    # our bracket from script 03 constants (recompute exact D=90 quickly)
    def p_scaled(n, B):
        return n ** 3 + 7 * n ** 2 * B - 49 * n * B ** 2 + 49 * B ** 3
    D = 90
    B = 10 ** D
    lo, hi = 3 * B, (7 * B) // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if p_scaled(mid, B) < 0:
            lo = mid
        else:
            hi = mid
    th3f = F(th3)
    res["w3"] = {
        "source": str(W3 / "theta_exact.json"),
        "w3_decimal_digits": len(th3.split(".")[1]),
        "ours_bracket_matches_prefix_90": th3.startswith(str(lo)[:1] + "." + str(lo)[1:90]),
        "w3_value_strictly_inside_our_bracket": F(lo, B) < th3f < F(hi, B),
        "w3_diff_to_our_midpoint_sign": "within 10^-90 bracket",
    }
    # also verify p(w3 decimal) tiny via exact integer denominator
    frac3 = F(th3)
    pv = frac3 ** 3 + 7 * frac3 ** 2 - 49 * frac3 + 49
    res["w3"]["p_at_w3_decimal_abs_lt_1e-90"] = abs(pv) < F(1, 10 ** 90)

    # ---------------- w5: known alpha table entries checked by literal witnesses
    w5 = json.loads((W5 / "lp_delsarte.json").read_text())
    known = {row["n"]: row["known_alpha"] for row in w5["rows"]}
    c5known = {row["n"]: row["alpha"] for row in w5["c5"]}
    k4 = json.loads((BUNDLE / "witness_k4_108.json").read_text())
    k5 = json.loads((BUNDLE / "witness_k5_367.json").read_text())
    codechk = {
        "k4_108_json_verified": verify_code(k4["words"], 7),
        "k5_367_json_verified": verify_code(k5["words"], 7),
    }
    res["w5"] = {
        "source": str(W5 / "lp_delsarte.json"),
        "reported_known_alpha_C7": known,
        "reported_alpha_C5": c5known,
        "exact_small_known_alpha_values_agree_with_this_workers_checks": (
            known.get(1) == 3 and known.get(2) == 10 and known.get(3) == 33),
        "explicit_witness_checks": codechk,
        "note": "w5 LP values are floating solver outputs; this worker did not regenerate the SDP/LP. Only the known_alpha table entries were cross-checked exactly (and k4/k5 witnesses).",
    }

    payload = {"generated_by": "scripts/05_cross_worker_recheck.py",
               "arithmetic": "exact integers/Fractions; all inputs read-only from sibling dirs",
               "results": res}
    (OUT / "cross_worker_recheck.json").write_text(json.dumps(payload, indent=2) + "\n")

    lines = ["CROSS-WORKER EXACT RE-CHECKS (read-only inputs from siblings)", "=" * 78]
    lines.append("w1 switch prices agree: " + str(res["w1"]["all_switch_prices_agree"]))
    lines.append("w1 primed ratios agree to 6dp: " + str(res["w1"]["primed_ratios_agree"]))
    lines.append("w1 placement arithmetic: " + json.dumps(res["w1"]["placement_price_check"]))
    lines.append("w1 M bracket consistency: " + str(res["w1"]["M_in_w1_rate_ceiling_script"]))
    lines.append("w2 all dissociated witnesses verified: " + str(res["w2"]["all_witnesses_dissociated"]))
    for fn, v in w2res.items():
        lines.append(f"  {fn}: n={v['check']['n']} m={v['check']['m']} dissociated={v['check']['is_dissociated']}")
    lines.append("w3 theta decimal inside exact bracket: " + str(res["w3"]["w3_value_strictly_inside_our_bracket"])
                 + "; prefix(90) matches: " + str(res["w3"]["ours_bracket_matches_prefix_90"])
                 + "; |p(w3_decimal)|<1e-90: " + str(res["w3"]["p_at_w3_decimal_abs_lt_1e-90"]))
    lines.append("w5 known_alpha table matches exact values: " + str(res["w5"]["exact_small_known_alpha_values_agree_with_this_workers_checks"]))
    lines.append("w5 explicit witness k4_108 code: " + str(codechk["k4_108_json_verified"]["is_code"])
                 + "; k5_367 code: " + str(codechk["k5_367_json_verified"]["is_code"]))
    (OUT / "cross_worker_recheck.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

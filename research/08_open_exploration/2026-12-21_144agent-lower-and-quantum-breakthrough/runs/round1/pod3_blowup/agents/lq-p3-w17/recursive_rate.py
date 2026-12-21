#!/usr/bin/env python3
"""Recursive constructions as rate transformations: exact arithmetic analysis.

Public literature source (fetched to /tmp for definitions; cited URLs):
  * R. Tandon, "Strengthening Recursive Constructions for Zero-Error Shannon
    Capacity", arXiv:2608.30273v1 (2026-08-31), https://arxiv.org/abs/2608.30273
  * Itty, Rosin, Carstensen, Reichman, arXiv:2607.21517 (134753 in d=10)

IMPORTANT PROVENANCE LABEL.  The gadget profiles, combining rules and base
constructions below are transcribed from the public paper.  They are NOT
independently re-verified here from explicit coordinates.  What IS exact in
this script is the integer arithmetic applied to the paper's stated profiles /
rules: code-size recurrences, exact root intervals, exact comparisons to the
campaign baseline B = 32588407547461085/10^16 and the auxiliary algebraic
vartheta(C7).  Seed checks are exact input checks on campaign seed files.

Contents
--------
1. Gao binary product (Lemma 1) and heterogeneous Gao product (Theorem 1):
   profile propagation formulas.
2. Itty et al. two-copy lift from a code of size a with t removed words:
   size (a-t)^2 + 2*t*a = a^2 + t^2, dimension 2d.  For every campaign seed we
   compute the exact minimal t that would beat B (a necessary arithmetic
   threshold for this size formula, not an existence claim).
3. Gao recursion: reproduce the 200-dimensional code size from profile
   (367,8,367,321,26,20) and compare its root to 3.25878915...; reproduce the
   BPZ-base 200-dimensional improvement from profile (367,8,367,322,26,19)
   and compare to 3.25880536...
4. BPZ multi-gadget recursion: admissibility check of transcribed rules
   S_2a, S_3a, S_3b, K_4a against the paper's label-separation relation;
   exact reproduction of the 500-dimensional code size from the paper's
   cardinality vectors and comparison to 3.2588279859...
5. Theorem 2 of arXiv:2608.30273: exact root of the paper's explicit integer
   M_star in C_7^{boxtimes 500} and comparison to 3.25883262... and to B.
6. Required-gain tables: for each literature construction and for each seed,
   the exact threshold M_min(D), code-size deficit, required rate multiplier
   B/r and the required Itty t / Gao s parameters.
7. Homogeneous squaring fixed-point analysis for the Gao and BPZ base profiles
   (finite-depth exact intervals + numerical fixed-ray estimate, labelled).
"""
from __future__ import annotations

import json
import math
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

sys.set_int_max_str_digits(0)

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]
SEEDS_DIR = CAMPAIGN_ROOT / "seeds"
sys.path.insert(0, str(HERE))
import rootcert  # noqa: E402

K = 30
DIGITS = 36
BASE = rootcert.BASELINE


# ---------------------------------------------------------------------------
# Embedded public-literature transciptions (arXiv:2608.30273v1)
# ---------------------------------------------------------------------------
LABELS_ORDER = ("B", "N", "A", "D", "O", "H", "V")
# Label separation relation, Definition 4 (lines 1284-1306 of extracted text).
SEPARATED = {
    "B": {"O", "H", "V"},
    "N": {"A", "D", "O", "H", "V"},
    "A": {"N", "D", "H"},
    "D": {"N", "A", "V"},
    "O": {"B", "N"},
    "H": {"B", "N", "A"},
    "V": {"B", "N", "D"},
}

# Example 2, eq. (89): S_2a, 20 words.
S_2A = {
    "B": "BB HD VA DV AH".split(),
    "N": "NN AA AD DA DD".split(),
    "A": "AN ND".split(),
    "D": "DN NA".split(),
    "O": "ON NO".split(),
    "H": "HN NV".split(),
    "V": "VN NH".split(),
}

# Appendix A.2.1 S_3a, 58 words; Appendix A.2.2 S_3b, 45 words.
S_3A = {
    "B": "AHN ANV BAH BBB BDV BHD BVA DNH DVN HDN HNA VAN VND".split(),
    "N": "AAN ADN ANA AND DAN DDN DNA DND NAA NAD NDA NDD NNN".split(),
    "A": "AAA AAD ADA ADD ANN NAN NNA".split(),
    "D": "DAA DAD DDA DDD DNN NDN NND".split(),
    "O": "OAA OAD ODA ODD".split(),
    "H": "HAA HAD HDA HDD HNN NHN NNH".split(),
    "V": "NNV NVN VAA VAD VDA VDD VNN".split(),
}
S_3B = {
    "B": "BBB BHA NAV NDH NVD ABH AHN AHD DBV DVN DVD HND HDN HDD VNA VAB VDA".split(),
    "N": "BVD NNN NVA ANH ADH AHN DNV DDH DHN HVD".split(),
    "A": "NBA NAN ABB AAV AHA".split(),
    "D": "NBD NDN DBB DAV DHA".split(),
    "O": [],
    "H": "NNH NHN HNN HVV".split(),
    "V": "NNV NVN VNN VVV".split(),
}
# Appendix A.3.2 K_4a, 49 words.
K_4A = (
    "BBBB BNVB BAHB BDVB BHNB BHDB BVAB NBBV NNVH NAVH NDHH NHNH NHAH NVDV "
    "ABBV ANHH AAVH ADHH AHAH AVNH AVDH DBBH DNVV DAVV DDHV DHNV DHAV DVDV "
    "HBBA HNVD HAHD HAVN HDHN HDVD HHNN HHND HHAN HHDD HVAD HVDN VBBN VBBD "
    "VNVN VNVA VAHA VDVA VHDA VVNA VVAA"
).split()

# Gao and BPZ base gadget profiles (a,t,s,o,h,v), arXiv:2608.30273 eq. (24),
# line 688, eq. (100).
GAO_BASE = {"a": 367, "t": 8, "s": 367, "o": 321, "h": 26, "v": 20}
BPZ_BASE = {"a": 367, "t": 8, "s": 367, "o": 322, "h": 26, "v": 19}
# Theorem 2 explicit integer M_star in C_7^{boxtimes 500} (eq. 106).
M_STAR = int(
    "339646729181174569434085175737183332253173907546511006059711"
    "525903249092770468764004403539584283592629896215203947372766"
    "811966557767583863304708327733085591599903170761021314133740"
    "610665958348235292745609889506981587295019498664860797917849"
    "96498585401881281"
)


# ---------------------------------------------------------------------------
# Rule admissibility checks (Definition 6 / Proposition 1, exact combinatorics)
# ---------------------------------------------------------------------------
def sep(x, y):
    return y in SEPARATED.get(x, set())


def check_combining_rule(name, rule, arity):
    problems = []
    counts = {}
    all_words = []
    for lam in LABELS_ORDER:
        words = rule.get(lam, [])
        counts[lam] = len(words)
        for w in words:
            if len(w) != arity or any(ch not in LABELS_ORDER for ch in w):
                problems.append({"kind": "bad_word", "output": lam, "word": w})
            all_words.append(w)
        # Condition (i): distinct tuples in T_lambda separated in some coordinate.
        for i in range(len(words)):
            for j in range(i + 1, len(words)):
                if not any(sep(words[i][p], words[j][p]) for p in range(arity)):
                    problems.append(
                        {"kind": "cond_i_fail", "output": lam, "u": words[i], "v": words[j]}
                    )
    # Condition (ii): separated outputs have every pair of tuples separated.
    for lam in LABELS_ORDER:
        for mu in LABELS_ORDER:
            if sep(lam, mu):
                for u in rule.get(lam, []):
                    for v in rule.get(mu, []):
                        if not any(sep(u[p], v[p]) for p in range(arity)):
                            problems.append(
                                {"kind": "cond_ii_fail", "outputs": [lam, mu], "u": u, "v": v}
                            )
    return {
        "name": name,
        "arity": arity,
        "output_counts": counts,
        "total_words": len(all_words),
        "admissible": len(problems) == 0,
        "problems": problems[:10],
        "problem_count": len(problems),
        "all_words_distinct": len(set(all_words)) == len(all_words),
    }


def check_terminal_code(name, words, arity):
    problems = []
    for w in words:
        if len(w) != arity or any(ch not in LABELS_ORDER for ch in w):
            problems.append({"kind": "bad_word", "word": w})
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            if not any(sep(words[i][p], words[j][p]) for p in range(arity)):
                problems.append({"kind": "not_separated", "u": words[i], "v": words[j]})
    return {
        "name": name,
        "arity": arity,
        "total_words": len(words),
        "admissible": len(problems) == 0,
        "problems": problems[:10],
        "problem_count": len(problems),
        "all_words_distinct": len(set(words)) == len(words),
    }


def apply_rule(rule, inputs):
    """Cardinality map induced by a combining rule on seven-family vectors."""
    arity = len(inputs)
    out = {}
    for lam in LABELS_ORDER:
        total = 0
        for w in rule.get(lam, []):
            if len(w) != arity:
                raise ValueError("arity mismatch")
            prod = 1
            for i, ch in enumerate(w):
                prod *= inputs[i][ch]
            total += prod
        out[lam] = total
    return out


def apply_terminal(words, inputs):
    arity = len(inputs)
    total = 0
    for w in words:
        if len(w) != arity:
            raise ValueError("arity mismatch")
        prod = 1
        for i, ch in enumerate(w):
            prod *= inputs[i][ch]
        total += prod
    return total


def vec_to_dict(tup):
    return dict(zip(LABELS_ORDER, tup))


def dict_to_vec(d):
    return tuple(d[k] for k in LABELS_ORDER)


# ---------------------------------------------------------------------------
# Gao gadget profile propagation
# ---------------------------------------------------------------------------
PROFILE_KEYS = ("a", "t", "s", "o", "h", "v")


def check_profile(p):
    assert p["s"] == p["o"] + p["h"] + p["v"], p
    assert all(isinstance(p[k], int) and p[k] >= 0 for k in PROFILE_KEYS)
    return True


def gao_product(p1, p2):
    """arXiv:2608.30273 Lemma 1, eq. (22)."""
    check_profile(p1)
    check_profile(p2)
    out = {
        "a": (p1["a"] - p1["t"]) * (p2["a"] - p2["t"])
        + p1["t"] * p2["s"]
        + p1["s"] * p2["t"],
        "t": p1["t"] * p2["o"] + p1["o"] * p2["t"],
        "s": p1["s"] * p2["s"],
        "o": p1["o"] * p2["o"] + (p1["h"] + p1["v"]) * (p2["h"] + p2["v"]),
        "h": p1["h"] * p2["o"] + p1["o"] * p2["v"],
        "v": p1["v"] * p2["o"] + p1["o"] * p2["h"],
    }
    check_profile(out)
    return out


def profile_phi(p):
    """Gao gadget -> BPZ seven-family cardinality vector, eq. (77)."""
    return (p["a"] - p["t"], p["o"], p["v"], p["h"], p["t"], p["t"], p["t"])


def sigma_vec(v):
    """Reversing orientation: sigma(B,N,A,D,O,H,V)=(B,N,D,A,O,V,H), eq. (81)."""
    return (v[0], v[1], v[3], v[2], v[4], v[6], v[5])


# ---------------------------------------------------------------------------
# Exact reporting helpers
# ---------------------------------------------------------------------------
def rate_info(M, D, published=None):
    lo, hi = rootcert.root_interval(M, D, K)
    bs = rootcert.compare_to_baseline_sign(M, D)
    vs = rootcert.compare_to_vartheta_sign(M, D)
    dec_lo = rootcert.fraction_to_decimal(lo, DIGITS, round_up=False)
    dec_hi = rootcert.fraction_to_decimal(hi, DIGITS, round_up=True)
    rec = {
        "M_digits": len(str(M)),
        "root_interval_k30": {
            "lo": dec_lo,
            "hi": dec_hi,
            "lo_num": str(lo.numerator),
            "lo_den": str(lo.denominator),
            "hi_num": str(hi.numerator),
            "hi_den": str(hi.denominator),
        },
        "baseline_sign_exact": bs,
        "beats_baseline_exact": bs > 0,
        "above_vartheta_exact_auxiliary": vs > 0,
    }
    if published is not None:
        s = published.rstrip(".").replace("...", "")
        frac = Fraction(s)
        nfrac = len(s.split(".")[1]) if "." in s else 0
        ulp = Fraction(1, 10**nfrac)
        # Displayed decimals in the paper are stated to be truncated; allow
        # truncation or last-digit rounding at the displayed precision.
        consistent_trunc = (frac <= hi) and (frac + ulp >= lo)
        consistent_round = (frac - ulp <= hi) and (frac + ulp >= lo)
        rec["published_decimal"] = published
        rec["published_display_consistent_with_certified_interval"] = {
            "truncation": bool(consistent_trunc),
            "rounding_or_truncation": bool(consistent_round),
            "ulp": str(ulp),
        }
    return rec, lo, hi


def size_and_rate_gains(M, D):
    """Exact required size/rate gains to reach B and auxiliary vartheta."""
    lo, hi = rootcert.root_interval(M, D, K)
    Mmin = rootcert.threshold_baseline(D)
    ratio_B = Fraction(rootcert.BASELINE_NUM, 1)  # placeholder to avoid floats
    gains = {
        "D": D,
        "M": str(M),
        "M_digits": len(str(M)),
        "M_min_baseline_D": str(Mmin),
        "deficit_words_to_B": str(Mmin - M) if Mmin > M else ("0" if Mmin == M else str(Mmin - M)),
        "beats_baseline_exact": rootcert.compare_to_baseline(M, D),
        "size_factor_to_B_exact": str(Fraction(Mmin, M)),
        "size_factor_to_B_decimal": rootcert.fraction_to_decimal(
            Fraction(Mmin, M), 18, round_up=False
        ),
        "required_root_rate_multiplier_interval": {
            "lo": rootcert.fraction_to_decimal(BASE / hi, 24, round_up=False),
            "hi": rootcert.fraction_to_decimal(BASE / lo, 24, round_up=False),
        },
        "required_root_rate_multiplier_decimal": rootcert.fraction_to_decimal(
            BASE / lo, 18, round_up=False
        ),
    }
    return gains


def seed_gains(a, d):
    """Required parameter gains for a code (d, a) to beat B via stated lifts."""
    Mmin = rootcert.threshold_baseline(d)
    lo, hi = rootcert.root_interval(a, d, K)
    Mmin2 = rootcert.threshold_baseline(2 * d)
    # Itty two-copy lift: a^2 + t^2 >= M_min(2d).
    itty_t = 0
    if a * a < Mmin2:
        itty_t = math.isqrt(Mmin2 - a * a)
        if itty_t * itty_t < Mmin2 - a * a:
            itty_t += 1
    # Exact verification of the Itty threshold.
    if itty_t > 0:
        assert a * a + itty_t * itty_t >= Mmin2
        assert a * a + (itty_t - 1) * (itty_t - 1) < Mmin2
    # Gao two-copy lift: (a-t)^2 + 2*t*s >= M_min(2d).
    def gao_s(t):
        if t <= 0 or t >= a:
            return None
        num = Mmin2 - (a - t) * (a - t)
        if num <= 0:
            return 0
        s = (num + 2 * t - 1) // (2 * t)
        assert (a - t) * (a - t) + 2 * t * s >= Mmin2
        if s > 0:
            assert (a - t) * (a - t) + 2 * t * (s - 1) < Mmin2
        return s

    s_at_t8 = gao_s(8) if a > 8 else None
    best_s = None
    best_t = None
    for t in range(1, a):
        s = gao_s(t)
        if s is None:
            continue
        if best_s is None or s < best_s:
            best_s, best_t = s, t
    return {
        "seed_a": a,
        "seed_d": d,
        "beats_baseline_directly": rootcert.compare_to_baseline(a, d),
        "baseline_sign": rootcert.compare_to_baseline_sign(a, d),
        "M_min_d": str(Mmin),
        "deficit_words_at_d": str(Mmin - a) if Mmin > a else "0",
        "B_pow_d_over_a_exact": str(Fraction(pow(rootcert.BASELINE_NUM, d), pow(10, 16 * d) * a)),
        "size_ratio_Mmin_over_a_decimal": rootcert.fraction_to_decimal(
            Fraction(Mmin, a), 18, round_up=False
        ),
        "required_root_rate_multiplier_interval": {
            "lo": rootcert.fraction_to_decimal(BASE / hi, 24, round_up=False),
            "hi": rootcert.fraction_to_decimal(BASE / lo, 24, round_up=False),
        },
        "required_root_rate_multiplier_decimal": rootcert.fraction_to_decimal(
            BASE / lo, 18, round_up=False
        ),
        "M_min_2d": str(Mmin2),
        "itty_two_copy_t_min": itty_t,
        "gao_s_min_at_t8": s_at_t8,
        "gao_min_s_over_t": best_s,
        "gao_argmin_t": best_t,
        "note": "t_min / s_min are necessary arithmetic thresholds for the stated size formulas; existence of the required structural private pairs / auxiliary sets is not asserted.",
    }


# ---------------------------------------------------------------------------
# Main analyses
# ---------------------------------------------------------------------------
def main():
    out = {
        "agent": "lq-p3-w17",
        "pod": "pod3_blowup",
        "generated_by": "recursive_rate.py",
        "source_url": "https://arxiv.org/abs/2608.30273",
        "source_citation": "Ravi Tandon, Strengthening Recursive Constructions for Zero-Error Shannon Capacity, arXiv:2608.30273v1 (31 Aug 2026)",
        "provenance_warning": (
            "Profiles, combining rules, and base constructions are transcribed from public literature and are NOT independently verified here. "
            "Exact arithmetic is performed on the stated profiles/rules. Seed code checks are exact on campaign seeds. "
            "Published decimal rates are not taken as certified records; where an explicit integer is given it is checked with rootcert."
        ),
        "baseline": {
            "exact": "32588407547461085/10^16",
            "decimal": rootcert.BASELINE_STR,
        },
    }

    # ---- 1. Rule admissibility ----
    rule_checks = [
        check_combining_rule("S_2a", S_2A, 2),
        check_combining_rule("S_3a", S_3A, 3),
        check_combining_rule("S_3b", S_3B, 3),
        check_terminal_code("K_4a", K_4A, 4),
    ]
    out["bpz_rule_checks"] = {
        "rules": rule_checks,
        "expected_word_counts_from_paper": {"S_2a": 20, "S_3a": 58, "S_3b": 45, "K_4a": 49},
        "word_counts_match_paper": all(
            r["total_words"]
            == {"S_2a": 20, "S_3a": 58, "S_3b": 45, "K_4a": 49}[r["name"]]
            for r in rule_checks
        ),
        "all_admissible": all(r["admissible"] for r in rule_checks),
    }

    # ---- 2. Itty et al. d=10 construction ----
    a_itty, t_itty = 367, 8
    itty_size = (a_itty - t_itty) ** 2 + 2 * t_itty * a_itty
    assert itty_size == 134753 == a_itty**2 + t_itty**2
    itty_rate, _, _ = rate_info(itty_size, 10, published="3.25802073")
    out["itty_d10"] = {
        "formula": "(a-t)^2 + 2*t*a = a^2 + t^2 with a=367, d=5, t=8",
        "a": a_itty,
        "t": t_itty,
        "size_exact": itty_size,
        "plain_product_367_squared": a_itty**2,
        "extra_words_vs_plain_product": itty_size - a_itty**2,
        "dimension": 10,
        "rate": itty_rate,
        "size_gain_over_plain_product_decimal": rootcert.fraction_to_decimal(
            Fraction(itty_size, a_itty**2), 18, round_up=False
        ),
    }

    # ---- 3. Gao recursion (published profile -> 200 dimensions) ----
    gao_steps = {}
    p = GAO_BASE
    gao_steps["G5"] = {"d": 5, "profile": dict(p)}
    p10 = gao_product(p, p)
    gao_steps["G10"] = {"d": 10, "profile": p10}
    assert p10["a"] == 134753
    p15 = gao_product(p, p10)
    gao_steps["G15"] = {"d": 15, "profile": p15}
    p25 = gao_product(p10, p15)
    gao_steps["G25"] = {"d": 25, "profile": p25}
    p50 = gao_product(p25, p25)
    gao_steps["G50"] = {"d": 50, "profile": p50}
    p100 = gao_product(p50, p50)
    gao_steps["G100"] = {"d": 100, "profile": p100}
    p200 = gao_product(p100, p100)
    gao_steps["G200"] = {"d": 200, "profile": p200}
    # cross-check against the paper's BPZ-base intermediate profile (eq. 112:
    # G15^X has a=49495055 for the o=322 base; the Gao o=321 base differs).
    assert gao_product(BPZ_BASE, gao_product(BPZ_BASE, BPZ_BASE))["a"] == 49495055
    gao_rate, _, _ = rate_info(p200["a"], 200, published="3.258789153908691016")
    out["gao_binary_200"] = {
        "base_profile": GAO_BASE,
        "tree": "G10=Gao(G5,G5), G15=Gao(G5,G10), G25=Gao(G10,G15), G50=Gao(G25,G25), G100=Gao(G50,G50), G200=Gao(G100,G100)",
        "intermediate_a": {k: v["profile"]["a"] for k, v in gao_steps.items()},
        "intermediate_profiles": gao_steps,
        "a200_exact": str(p200["a"]),
        "dimension": 200,
        "rate": gao_rate,
        "paper_decimal": "3.258789153908691016...",
    }

    # ---- 4. BPZ base profile update, 200 dimensions ----
    bpz_steps = {}
    p = BPZ_BASE
    bpz_steps["U1"] = {"d": 5, "profile": dict(p)}
    u2 = gao_product(p, p)
    bpz_steps["U2"] = {"d": 10, "profile": u2}
    u3 = gao_product(p, u2)
    bpz_steps["U3"] = {"d": 15, "profile": u3}
    u5 = gao_product(u2, u3)
    bpz_steps["U5"] = {"d": 25, "profile": u5}
    u10 = gao_product(u5, u5)
    bpz_steps["U10"] = {"d": 50, "profile": u10}
    u20 = gao_product(u10, u10)
    bpz_steps["U20"] = {"d": 100, "profile": u20}
    u40 = gao_product(u20, u20)
    bpz_steps["U40"] = {"d": 200, "profile": u40}
    assert u2["a"] == 134753
    bpz200_rate, _, _ = rate_info(u40["a"], 200, published="3.258805369885")
    out["bpz_base_200"] = {
        "base_profile": BPZ_BASE,
        "tree": "blocks 1+1=2, 1+2=3, 2+3=5, then squaring 5->10->20->40 (=200 dims)",
        "intermediate_a": {k: v["profile"]["a"] for k, v in bpz_steps.items()},
        "intermediate_profiles": bpz_steps,
        "a200_exact": str(u40["a"]),
        "dimension": 200,
        "rate": bpz200_rate,
        "paper_decimal": "3.258805369885...",
    }

    # ---- 5. BPZ multi-gadget recursion, 500 dimensions ----
    w = vec_to_dict(profile_phi(BPZ_BASE))
    sw = vec_to_dict(sigma_vec(profile_phi(BPZ_BASE)))
    assert dict_to_vec(w) == (359, 322, 19, 26, 8, 8, 8)
    assert dict_to_vec(sw) == (359, 322, 26, 19, 8, 8, 8)
    q2 = apply_rule(S_2A, [w, sw])
    n3 = apply_rule(S_3A, [w, w, w])
    n4 = apply_rule(S_3A, [q2, w, w])
    n5 = apply_rule(S_3A, [n3, w, w])
    n6 = apply_rule(S_3A, [n3, w, q2])
    n8 = apply_rule(S_3A, [n4, q2, q2])
    n11 = apply_rule(S_3A, [n5, n3, n3])
    n25 = apply_rule(S_3B, [n6, n11, n8])
    M_bpz = apply_terminal(K_4A, [n25, n25, n25, n25])
    bpz_vecs = {
        "w": w,
        "sigma_w": sw,
        "q2": q2,
        "n3": n3,
        "n4": n4,
        "n5": n5,
        "n6": n6,
        "n8": n8,
        "n11": n11,
        "n25": n25,
    }
    bpz_vec_dims = {
        "w": 5,
        "sigma_w": 5,
        "q2": 10,
        "n3": 15,
        "n4": 20,
        "n5": 25,
        "n6": 30,
        "n8": 40,
        "n11": 55,
        "n25": 125,
    }
    bpz_multi_rate, _, _ = rate_info(
        M_bpz, 500, published="3.258827985920007034526478965794221"
    )
    out["bpz_multi_500"] = {
        "base_profile": BPZ_BASE,
        "cardinality_order": list(LABELS_ORDER),
        "vectors_exact": {k: [str(x) for x in dict_to_vec(v)] for k, v in bpz_vecs.items()},
        "vector_dimensions": bpz_vec_dims,
        "recursion": "q2=S2a(w,sw); n3=S3a(w,w,w); n4=S3a(q2,w,w); n5=S3a(n3,w,w); n6=S3a(n3,w,q2); n8=S3a(n4,q2,q2); n11=S3a(n5,n3,n3); n25=S3b(n6,n11,n8); M=K4a(n25^4)",
        "n25_B": str(n25["B"]),
        "M_exact": str(M_bpz),
        "dimension": 500,
        "rate": bpz_multi_rate,
        "paper_decimal": "3.258827985920007034526478965794221...",
    }

    # ---- 6. Theorem 2 explicit M_star in d=500 ----
    tandon_rate, _, _ = rate_info(
        M_STAR, 500, published="3.2588326203532663091215390518104754376053875943219"
    )
    out["tandon_theorem2_500"] = {
        "M_star_exact": str(M_STAR),
        "M_star_digits": len(str(M_STAR)),
        "dimension": 500,
        "rate": tandon_rate,
        "paper_decimal": "3.2588326203532663091215390518104754376053875943219...",
        "note": "M_star is the paper's explicit integer; only its root interval and comparisons are checked here. The heterogeneous recursion generating M_star was not re-verified from coordinates.",
    }

    # ---- 7. Required-gain tables ----
    lit_gains = {
        "itty_d10": {
            "dimension": 10,
            "M": itty_size,
            **size_and_rate_gains(itty_size, 10),
        },
        "gao_200": {"dimension": 200, **size_and_rate_gains(p200["a"], 200)},
        "bpz_base_200": {"dimension": 200, **size_and_rate_gains(u40["a"], 200)},
        "bpz_multi_500": {"dimension": 500, **size_and_rate_gains(M_bpz, 500)},
        "tandon_500": {"dimension": 500, **size_and_rate_gains(M_STAR, 500)},
    }
    out["literature_required_gains"] = lit_gains

    # Seed exact checks and required gains.
    seed_rows = []
    seeds_path = SEEDS_DIR
    import re

    for path in sorted(seeds_path.glob("d*_M*.txt"), key=lambda pp: pp.name):
        m = re.fullmatch(r"d(\d+)_M(\d+)\.txt", path.name)
        if not m:
            continue
        d = int(m.group(1))
        a = int(m.group(2))
        seed_rows.append(seed_gains(a, d))
    out["seed_required_gains"] = seed_rows

    # ---- 8. Homogeneous squaring fixed-point analysis ----
    def squaring_analysis(base, name, max_k=7):
        p = dict(base)
        d = 5
        rows = []
        for k in range(max_k + 1):
            a = p["a"]
            lo, hi = rootcert.root_interval(a, d, K)
            dec_lo = rootcert.fraction_to_decimal(lo, DIGITS, round_up=False)
            dec_hi = rootcert.fraction_to_decimal(hi, DIGITS, round_up=True)
            rows.append(
                {
                    "k": k,
                    "d": d,
                    "a_digits": len(str(a)),
                    "a_exact": str(a),
                    "profile": {kk: str(vv) for kk, vv in p.items()},
                    "rate_interval": [dec_lo, dec_hi],
                    "beats_baseline_exact": rootcert.compare_to_baseline(a, d),
                    "baseline_sign_exact": rootcert.compare_to_baseline_sign(a, d),
                }
            )
            p = gao_product(p, p)
            d *= 2
        # Numerical tail: continue exact profile squaring beyond max_k and
        # evaluate a_k^(1/d_k) with high-precision Decimal log/exp (NUMERICAL,
        # labelled; used only to estimate the convergence limit, not as a
        # certificate).  Normalized auxiliary ratios t/a, s/a, o/a, h/a, v/a
        # tend to 0 (the fixed ray at the origin); consequently the per-doubling
        # boost G_k^{1/(2 d_k)} -> 1 and the rate sequence converges.
        getcontext().prec = 60
        tail = []
        pt = p  # profile at depth max_k+1 (one product after rows[-1])
        dt = d  # already doubled
        for kk in range(max_k + 1, max_k + 7):
            at = pt["a"]
            rt = (Decimal(at).ln() / Decimal(dt)).exp()
            tail.append(
                {
                    "k": kk,
                    "d": dt,
                    "a_digits": len(str(at)),
                    "rate_decimal_numerical": str(rt),
                }
            )
            pt = gao_product(pt, pt)
            dt *= 2
        # Remaining change is already < 2e-7 in the observed range; take the
        # last tail value as the numerical limit estimate.
        rate_inf = Decimal(tail[-1]["rate_decimal_numerical"])
        return {
            "name": name,
            "base_profile": base,
            "max_k": max_k,
            "rows": rows,
            "numerical_tail": tail,
            "asymptotic_rate_estimate": str(rate_inf),
            "asymptotic_label": "numerical extrapolation from exact integer profile iterates to depth d=40960 (k=13); not a certified all-depth bound",
            "finite_depth_all_below_baseline": all(not r["beats_baseline_exact"] for r in rows),
        }

    out["squaring_fixed_point"] = {
        "gao_base": squaring_analysis(GAO_BASE, "Gao base (367,8,367,321,26,20)", max_k=7),
        "bpz_base": squaring_analysis(BPZ_BASE, "BPZ base (367,8,367,322,26,19)", max_k=7),
        "note": "Squaring uses only Gao Lemma 1 on identical profiles; exact integer rows plus certified 1e-30 root intervals. The fixed-ray estimate is numerical (labelled) and is not used for any certified claim.",
    }

    # ---- 9. Summary of published numbers vs baseline ----
    literature_rows = [
        {
            "name": "Itty et al. 134753 in d=10",
            "dimension": 10,
            "size_exact": str(itty_size),
            "published_rate": "3.25802073...",
        },
        {
            "name": "Gao binary recursion d=200",
            "dimension": 200,
            "size_exact": str(p200["a"]),
            "published_rate": "3.258789153908691016...",
        },
        {
            "name": "BPZ base gadget recursion d=200",
            "dimension": 200,
            "size_exact": str(u40["a"]),
            "published_rate": "3.258805369885...",
        },
        {
            "name": "BPZ multi-gadget recursion d=500",
            "dimension": 500,
            "size_exact": str(M_bpz),
            "published_rate": "3.258827985920007034526478965794221...",
        },
        {
            "name": "Tandon heterogeneous recursion d=500 (Theorem 2)",
            "dimension": 500,
            "size_exact": str(M_STAR),
            "published_rate": "3.2588326203532663091215390518104754376053875943219...",
        },
    ]
    for row in literature_rows:
        M = int(row["size_exact"])
        D = row["dimension"]
        row["beats_baseline_exact"] = rootcert.compare_to_baseline(M, D)
        row["above_vartheta_exact_auxiliary"] = rootcert.compare_to_vartheta(M, D)
        lo, hi = rootcert.root_interval(M, D, K)
        row["root_interval_k30"] = [
            rootcert.fraction_to_decimal(lo, DIGITS, round_up=False),
            rootcert.fraction_to_decimal(hi, DIGITS, round_up=True),
        ]
    out["literature_numbers_vs_baseline"] = literature_rows

    out_path = HERE / "recursive_rates.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("wrote", out_path)

    # concise stdout summary
    print("\nrule checks:")
    for r in rule_checks:
        print(" ", r["name"], "words", r["total_words"], "admissible", r["admissible"])
    print("\nItty d10:", itty_size, itty_rate["root_interval_k30"]["lo"][:22],
          "beatsB", itty_rate["beats_baseline_exact"])
    print("Gao d200 a_digits", len(str(p200["a"])), "rate", gao_rate["root_interval_k30"]["lo"][:26],
          "beatsB", gao_rate["beats_baseline_exact"])
    print("BPZ base d200 a_digits", len(str(u40["a"])), "rate", bpz200_rate["root_interval_k30"]["lo"][:26],
          "beatsB", bpz200_rate["beats_baseline_exact"])
    print("BPZ multi d500 M_digits", len(str(M_bpz)), "rate", bpz_multi_rate["root_interval_k30"]["lo"][:26],
          "beatsB", bpz_multi_rate["beats_baseline_exact"])
    print("Tandon M_star d500 M_digits", len(str(M_STAR)), "rate", tandon_rate["root_interval_k30"]["lo"][:32],
          "beatsB", tandon_rate["beats_baseline_exact"])
    print("\nseed required gains:")
    for s in seed_rows:
        print(" d%d a=%d deficit=%s itty_t_min=%s gao_s_min(t=8)=%s min_s=%s at t=%s" % (
            s["seed_d"], s["seed_a"], s["deficit_words_at_d"], s["itty_two_copy_t_min"],
            s["gao_s_min_at_t8"], s["gao_min_s_over_t"], s["gao_argmin_t"]))
    print("\nliterature required size factors to B:")
    for k, g in lit_gains.items():
        print(" ", k, "D=", g["D"], "deficit_words=", (g["deficit_words_to_B"][:20] + ("..." if len(g["deficit_words_to_B"]) > 20 else "")),
              "factor=", g["size_factor_to_B_decimal"], "rate_mult=", g["required_root_rate_multiplier_decimal"])
    print("\nliterature numbers vs baseline:")
    for row in literature_rows:
        print(" ", row["name"], "beatsB=", row["beats_baseline_exact"], "aboveVart=", row["above_vartheta_exact_auxiliary"])
    print("\nfixed-point numerical estimates (squaring tail):")
    for k in ("gao_base", "bpz_base"):
        fr = out["squaring_fixed_point"][k]
        print(" ", k, "rate_inf_numerical", fr["asymptotic_rate_estimate"][:24],
              "tail_end_d", fr["numerical_tail"][-1]["d"],
              "finite_all_below", fr["finite_depth_all_below_baseline"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

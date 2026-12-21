#!/usr/bin/env python3
"""Exact BPZ multi-gadget recursion from Tandon arXiv:2608.30273v1 eq. (103).

Uses the extracted rule tables (bpz_rules.json) and the verified base
seven-family cardinality vector w = (359,322,19,26,8,8,8) from base_gadget.json.

Every cardinality is an exact Python integer.  The final terminal code K4a is
applied to four copies of n25 (dimension 125), giving an independent set in
C_7^{\\boxtimes 500}.

Output: bpz_recursion_output.json
"""
from __future__ import annotations

import json
import math
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABELS = ["B", "N", "A", "D", "O", "H", "V"]
C_BASELINE = 32588407547461085
DEN_BASELINE = 10 ** 16
PAPER_RATE_PREFIX = "3.258827985920007034526478965794221"
D_FINAL = 500


def vec_dict(v):
    return {lab: int(v[i]) for i, lab in enumerate(LABELS)}


def sigma(v):
    # sigma(B,N,A,D,O,H,V) = (B,N,D,A,O,V,H)
    return (v[0], v[1], v[3], v[2], v[4], v[6], v[5])


def apply_rule(rules, name, inputs):
    rule = rules[name]
    comp = rule["components"]
    out = []
    for lab in LABELS:
        s = 0
        for word in comp[lab]:
            prod = 1
            for i, co in enumerate(word):
                prod *= inputs[i][LABELS.index(co)]
            s += prod
        out.append(s)
    return tuple(out)


def apply_terminal(terms, name, inputs):
    code = terms[name]
    s = 0
    for word in code["words"]:
        prod = 1
        for i, co in enumerate(word):
            prod *= inputs[i][LABELS.index(co)]
        s += prod
    return s


def main():
    with (HERE / "bpz_rules.json").open() as f:
        rule_data = json.load(f)
    with (HERE / "base_gadget.json").open() as f:
        base = json.load(f)
    rules = rule_data["combining_rules"]
    terms = rule_data["terminal_codes"]

    w = tuple(base["cardinality_tuple_BNADOHV"])
    assert w == (359, 322, 19, 26, 8, 8, 8)
    sw = sigma(w)
    assert sw == (359, 322, 26, 19, 8, 8, 8)

    stages = {}

    def add_stage(name, dimension, vector, expr, rule_or_code=None):
        stages[name] = {
            "dimension": dimension,
            "vector_BNADOHV": list(vector),
            "vector": vec_dict(vector),
            "size_FB_plus_FO_independent": int(vector[0] + vector[4]),
            "expression": expr,
            "rule_or_code": rule_or_code,
        }

    add_stage("w", 5, w, {"type": "base", "orientation": "w"},
              "base seven-family representation in C7^{\\boxtimes 5}")
    add_stage("sigma_w", 5, sw,
              {"type": "base", "orientation": "sigma_w"},
              "orientation-reversed base (F_A<->F_D, F_H<->F_V)")

    def rule_stage(name, rule_name, input_names):
        ins = [tuple(stages[x]["vector_BNADOHV"]) for x in input_names]
        v = apply_rule(rules, rule_name, ins)
        dim = sum(stages[x]["dimension"] for x in input_names)
        add_stage(name, dim, v,
                  {"type": "rule", "rule": rule_name,
                   "inputs": list(input_names)}, rule_name)
        return v

    q2 = rule_stage("q2", "S2a", ["w", "sigma_w"])
    n3 = rule_stage("n3", "S3a", ["w", "w", "w"])
    n4 = rule_stage("n4", "S3a", ["q2", "w", "w"])
    n5 = rule_stage("n5", "S3a", ["n3", "w", "w"])
    n6 = rule_stage("n6", "S3a", ["n3", "w", "q2"])
    n8 = rule_stage("n8", "S3a", ["n4", "q2", "q2"])
    n11 = rule_stage("n11", "S3a", ["n5", "n3", "n3"])
    n25 = rule_stage("n25", "S3b", ["n6", "n11", "n8"])

    assert q2[0] + q2[4] == 134753

    final_inputs = [n25, n25, n25, n25]
    M = apply_terminal(terms, "K4a", final_inputs)
    final_expr = {"type": "terminal", "code": "K4a",
                  "inputs": ["n25", "n25", "n25", "n25"],
                  "dimension": D_FINAL}
    stages["final_d500_independent_set"] = {
        "dimension": D_FINAL,
        "size": int(M),
        "expression": final_expr,
        "rule_or_code": "K4a",
        "independent_by": ("terminal-code pairwise separation on four copies "
                           "of the seven-family representation n25"),
    }

    # Exact high-precision rate.
    with localcontext() as ctx:
        ctx.prec = 100
        rate = Decimal(M) ** (Decimal(1) / Decimal(D_FINAL))
        rate_str = format(rate, "f")
        baseline = Decimal(C_BASELINE) / Decimal(DEN_BASELINE)
        ratio_to_B = rate / baseline
        gap = rate - baseline

    # Exact integer inequality M * 10^(16D) > C^D.
    lhs = M * (DEN_BASELINE ** D_FINAL)
    rhs = C_BASELINE ** D_FINAL
    beats = bool(lhs > rhs)
    m_min_needed = rhs // (DEN_BASELINE ** D_FINAL) + 1
    deficit = m_min_needed - M
    with localcontext() as ctx:
        ctx.prec = 60
        M_ratio = Decimal(M) / Decimal(m_min_needed)
        relative_deficit = Decimal(deficit) / Decimal(m_min_needed)
        exact_lhs_minus_rhs_sign = "positive" if lhs > rhs else ("zero" if lhs == rhs else "negative")

    # Per-stage rates for the explicit independent set F_B union F_O
    # (B perp O is one of the 11 required separation relations).
    stage_rates = []
    with localcontext() as ctx:
        ctx.prec = 80
        for name, st in stages.items():
            if "vector_BNADOHV" in st:
                D = st["dimension"]
                size = st["size_FB_plus_FO_independent"]
                r = Decimal(size) ** (Decimal(1) / Decimal(D))
                stage_rates.append({
                    "stage": name, "dimension": D, "size_FB_plus_FO": size,
                    "rate": format(r, "f")[:40],
                    "beats_baseline_rate": bool(r > baseline),
                })
            else:
                r = Decimal(st["size"]) ** (Decimal(1) / Decimal(st["dimension"]))
                stage_rates.append({
                    "stage": name, "dimension": st["dimension"],
                    "size": st["size"], "rate": format(r, "f")[:40],
                    "beats_baseline_rate": bool(r > baseline),
                })

    out = {
        "agent": "lq-p3-w08",
        "construction": "BPZ multi-gadget recursion, Tandon arXiv:2608.30273v1 eq. (103)",
        "paper_rate_prefix": PAPER_RATE_PREFIX,
        "reproduced_rate_prefix": rate_str[:len(PAPER_RATE_PREFIX)],
        "paper_rate_matches_to_33_digits": rate_str.startswith(PAPER_RATE_PREFIX),
        "stages": stages,
        "stage_rates_FB_plus_FO": stage_rates,
        "final": {
            "dimension": D_FINAL,
            "size_M": int(M),
            "size_M_digits": len(str(M)),
            "rate_decimal_100": rate_str,
            "exact_baseline_B": f"{C_BASELINE}/10^16",
            "baseline_decimal": format(baseline, "f"),
            "rate_over_B": format(ratio_to_B, "f")[:40],
            "rate_minus_B": format(gap, "f")[:40],
            "exact_inequality": "M * 10^(16*500) > 32588407547461085^500",
            "exact_inequality_result": exact_lhs_minus_rhs_sign,
            "beats_baseline": beats,
            "M_min_integer_to_beat_baseline_at_D500": int(m_min_needed),
            "M_min_digits": len(str(m_min_needed)),
            "M_deficit_to_beat_baseline": int(deficit),
            "M_over_M_min": format(M_ratio, "f")[:40],
            "relative_deficit": format(relative_deficit, "f")[:40],
        },
        "honest_status": ("EXACT REPRODUCTION of the BPZ 500-dimensional bound; "
                          "rate 3.258827985920007... is strictly BELOW the "
                          "campaign certified baseline 3.2588407547461085. "
                          "It is a valid lift engine / verification tool, not "
                          "a new lower-bound record."),
    }
    with (HERE / "bpz_recursion_output.json").open("w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    print("stage dimensions/vectors:")
    for name, st in stages.items():
        if "vector_BNADOHV" in st:
            print(f"  {name:8s} d={st['dimension']:3d} vector={st['vector_BNADOHV']}"
                  f" F_B+F_O={st['size_FB_plus_FO_independent']}")
        else:
            print(f"  {name:8s} d={st['dimension']:3d} M={st['size']}")
    print("final D =", D_FINAL, " M =", M)
    print("rate =", rate_str)
    print("paper prefix match:", out["paper_rate_matches_to_33_digits"])
    print("beats baseline (exact integer inequality):", beats)
    print("M_min_needed_digits =", len(str(m_min_needed)),
          " M_digits =", len(str(M)))
    print("rate_over_B =", format(ratio_to_B, "f")[:30])


if __name__ == "__main__":
    main()

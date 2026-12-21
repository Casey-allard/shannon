#!/usr/bin/env python3
"""Exact admissibility verification of every BPZ combining rule and exact
pairwise-separation verification of every terminal code in bpz_rules.json.

The checks are pure finite combinatorial enumerations (no floating point).
Output: verify_rules_output.json
"""
from __future__ import annotations

import json
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABELS = ["B", "N", "A", "D", "O", "H", "V"]


def main() -> None:
    with (HERE / "bpz_rules.json").open() as f:
        data = json.load(f)
    meta = data["meta"]
    sep = {k: set(v) for k, v in meta["separation"].items()}
    labels = meta["labels"]
    assert labels == LABELS

    # Basic consistency of the symmetric separation relation.
    relation_checks = []
    for a in labels:
        for b in labels:
            if b in sep[a]:
                assert a in sep[b], (a, b)
    for a in labels:
        relation_checks.append({"label": a, "separated_from": sorted(sep[a]),
                                "self_separated": a in sep[a]})
    assert all(not (a in sep[a]) for a in labels)

    def separated_word(w1, w2):
        return any(w2[i] in sep[w1[i]] for i in range(len(w1)))

    rules_out = {}
    all_ok = True
    total_cond1_checks = 0
    total_cond2_checks = 0
    total_rule_words = 0
    for name, rule in data["combining_rules"].items():
        comp = rule["components"]
        arity = rule["arity"]
        total_words = rule["total_words"]
        assert set(comp) == set(LABELS), name
        assert total_words == sum(len(v) for v in comp.values())
        # Validate symbols / arity / duplicate words within a component.
        symbol_errors = []
        duplicate_words = []
        for lab in LABELS:
            seen = set()
            for w in comp[lab]:
                if len(w) != arity or any(x not in sep for x in w):
                    symbol_errors.append((lab, w))
                t = tuple(w)
                if t in seen:
                    duplicate_words.append((lab, w))
                seen.add(t)

        cond1_checked = 0
        cond1_violations = []
        for lab in LABELS:
            words = [tuple(w) for w in comp[lab]]
            for w1, w2 in combinations(words, 2):
                cond1_checked += 1
                if not separated_word(w1, w2):
                    cond1_violations.append({"output_label": lab,
                                             "word1": list(w1), "word2": list(w2)})

        cond2_checked = 0
        cond2_violations = []
        for i, lam in enumerate(LABELS):
            for mu in LABELS:
                if lam == mu or mu not in sep[lam]:
                    continue
                # Count each unordered separated label pair once.
                if LABELS.index(mu) < i:
                    continue
                for w1 in comp[lam]:
                    for w2 in comp[mu]:
                        cond2_checked += 1
                        if not separated_word(tuple(w1), tuple(w2)):
                            cond2_violations.append({
                                "output_label_1": lam, "output_label_2": mu,
                                "word1": list(w1), "word2": list(w2)})

        ok = (not symbol_errors and not duplicate_words
              and not cond1_violations and not cond2_violations)
        all_ok = all_ok and ok
        total_cond1_checks += cond1_checked
        total_cond2_checks += cond2_checked
        total_rule_words += total_words
        rules_out[name] = {
            "arity": arity,
            "total_words": total_words,
            "component_sizes": {lab: len(comp[lab]) for lab in LABELS},
            "condition_i_checked_pairs": cond1_checked,
            "condition_i_violations": len(cond1_violations),
            "condition_ii_checked_pairs": cond2_checked,
            "condition_ii_violations": len(cond2_violations),
            "symbol_errors": symbol_errors,
            "duplicate_words": [list(x) for x in duplicate_words],
            "admissible": ok,
        }
        if cond1_violations:
            rules_out[name]["condition_i_examples"] = cond1_violations[:5]
        if cond2_violations:
            rules_out[name]["condition_ii_examples"] = cond2_violations[:5]

    codes_out = {}
    total_code_words = 0
    total_code_pair_checks = 0
    for name, code in data["terminal_codes"].items():
        words = [tuple(w) for w in code["words"]]
        arity = code["arity"]
        symbol_errors = [list(w) for w in words
                         if len(w) != arity or any(x not in sep for x in w)]
        dup = len(words) != len(set(words))
        checked = 0
        violations = []
        for w1, w2 in combinations(words, 2):
            checked += 1
            if not separated_word(w1, w2):
                violations.append({"word1": list(w1), "word2": list(w2)})
        ok = not symbol_errors and not dup and not violations
        all_ok = all_ok and ok
        total_code_words += len(words)
        total_code_pair_checks += checked
        codes_out[name] = {
            "arity": arity,
            "total_words": len(words),
            "pairwise_separation_checked_pairs": checked,
            "pairwise_separation_violations": len(violations),
            "symbol_errors": symbol_errors,
            "has_duplicate_words": dup,
            "pairwise_separated": ok,
        }
        if violations:
            codes_out[name]["violation_examples"] = violations[:5]

    out = {
        "agent": "lq-p3-w08",
        "input": "bpz_rules.json",
        "relation_symmetric": True,
        "relation_checks": relation_checks,
        "combining_rules": rules_out,
        "terminal_codes": codes_out,
        "totals": {
            "combining_rules_checked": len(rules_out),
            "rule_words_total": total_rule_words,
            "condition_i_pairs_total": total_cond1_checks,
            "condition_ii_pairs_total": total_cond2_checks,
            "terminal_codes_checked": len(codes_out),
            "terminal_code_words_total": total_code_words,
            "terminal_code_pair_checks_total": total_code_pair_checks,
        },
        "all_combining_rules_admissible": all(
            v["admissible"] for v in rules_out.values()),
        "all_terminal_codes_pairwise_separated": all(
            v["pairwise_separated"] for v in codes_out.values()),
        "status": "PASS" if all_ok else "FAIL",
    }
    with (HERE / "verify_rules_output.json").open("w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    print("status:", out["status"])
    for name, r in rules_out.items():
        print(f"  {name}: words={r['total_words']:2d} cond(i)={r['condition_i_checked_pairs']:4d}"
              f" viol={r['condition_i_violations']} cond(ii)={r['condition_ii_checked_pairs']:5d}"
              f" viol={r['condition_ii_violations']} admissible={r['admissible']}")
    for name, c in codes_out.items():
        print(f"  {name}: words={c['total_words']:2d} pairs={c['pairwise_separation_checked_pairs']:4d}"
              f" viol={c['pairwise_separation_violations']} pairwise_separated={c['pairwise_separated']}")
    if not all_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

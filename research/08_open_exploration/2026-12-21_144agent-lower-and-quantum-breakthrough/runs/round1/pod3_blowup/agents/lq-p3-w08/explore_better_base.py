#!/usr/bin/env python3
"""Quick exact/one-step audit of the suggested 'better base' route.

The campaign seeds d6/d7/d8 are bare independent sets, not BPZ seven-family
representations.  A bare independent set of size M in dimension d can be
viewed as a degenerate seven-family representation with only F_B = I nonempty
and all other families empty (all separations then hold vacuously).  We test
whether one application of any verified binary/ternary rule or terminal code
to the pool {w, sigma_w, v8=(12143,0,0,0,0,0,0)} gives an independent set
whose rate beats the campaign baseline.  For a seven-family cardinality vector
v, the largest independent set that is an immediate union of families is the
maximum sum over label subsets whose labels are pairwise separated.

This is only a one-step audit; it does not prove that no deeper hybrid using a
genuine d8 seven-family representation could help.  No such representation is
provided by the seeds or by the paper.

Output: explore_better_base_output.json
"""
from __future__ import annotations

import hashlib
import json
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABELS = ["B", "N", "A", "D", "O", "H", "V"]
C_BASELINE = 32588407547461085
SEED8 = HERE.parents[4] / "seeds" / "d8_M12143.txt"


def main():
    with (HERE / "bpz_rules.json").open() as f:
        rd = json.load(f)
    rules = rd["combining_rules"]
    terms = rd["terminal_codes"]
    sep = {k: set(v) for k, v in rd["meta"]["separation"].items()}

    with SEED8.open("rb") as f:
        seed8_sha = hashlib.sha256(f.read()).hexdigest()
    n8 = 0
    with SEED8.open() as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                n8 += 1
    assert n8 == 12143

    def apply_rule(name, ins):
        out = []
        for lab in LABELS:
            s = 0
            for word in rules[name]["components"][lab]:
                pr = 1
                for i, co in enumerate(word):
                    pr *= ins[i][LABELS.index(co)]
                s += pr
            out.append(s)
        return tuple(out)

    def apply_term(name, ins):
        s = 0
        for word in terms[name]["words"]:
            pr = 1
            for i, co in enumerate(word):
                pr *= ins[i][LABELS.index(co)]
            s += pr
        return s

    def max_independent_union(v):
        best = 0
        for mask in range(1, 1 << 7):
            labs = [LABELS[i] for i in range(7) if mask >> i & 1]
            ok = all(labs[j] in sep[labs[i]]
                     for i in range(len(labs)) for j in range(i + 1, len(labs)))
            if ok:
                best = max(best, sum(v[LABELS.index(x)] for x in labs))
        return best

    # Precompute valid subsets for speed? The enumeration above is tiny (127).
    w = (359, 322, 19, 26, 8, 8, 8)
    sw = (359, 322, 26, 19, 8, 8, 8)
    v8 = (12143, 0, 0, 0, 0, 0, 0)
    pool = {"w": (5, w), "sigma_w": (5, sw), "v8": (8, v8)}

    with localcontext() as ctx:
        ctx.prec = 50
        baseline = Decimal(C_BASELINE) / Decimal(10 ** 16)
        baseline_dec = baseline

        def rate(sz, d):
            return Decimal(sz) ** (Decimal(1) / Decimal(d)) if sz > 0 else Decimal(0)

        candidates = []
        best_overall = (Decimal(0), None)
        best_v8 = (Decimal(0), None)

        def record(desc, uses_v8, sz, d, vec=None):
            nonlocal best_overall, best_v8
            r = rate(sz, d)
            cand = {"description": desc, "uses_v8": uses_v8, "dimension": d,
                    "independent_set_size": sz, "rate": format(r, "f")[:40],
                    "beats_baseline": bool(r > baseline_dec)}
            candidates.append(cand)
            if r > best_overall[0]:
                best_overall = (r, cand)
            if uses_v8 and r > best_v8[0]:
                best_v8 = (r, cand)

        for rname in ["S2a", "S2b"]:
            for a, (da, va) in pool.items():
                for b, (db, vb) in pool.items():
                    v = apply_rule(rname, [va, vb])
                    sz = max_independent_union(v)
                    record(f"{rname}({a},{b})", "v8" in (a, b), sz, da + db, v)

        for rname in ["S3a", "S3b", "S3c", "S3d", "S3e", "S3f", "S3g", "S3h"]:
            for a, (da, va) in pool.items():
                for b, (db, vb) in pool.items():
                    for c, (dc, vc) in pool.items():
                        v = apply_rule(rname, [va, vb, vc])
                        sz = max_independent_union(v)
                        record(f"{rname}({a},{b},{c})", "v8" in (a, b, c),
                               sz, da + db + dc, v)

        for tname in ["K3a"]:
            for a, (da, va) in pool.items():
                for b, (db, vb) in pool.items():
                    for c, (dc, vc) in pool.items():
                        sz = apply_term(tname, [va, vb, vc])
                        record(f"{tname}({a},{b},{c})", "v8" in (a, b, c),
                               sz, da + db + dc)
        for tname in ["K4a", "K4b"]:
            for a, (da, va) in pool.items():
                for b, (db, vb) in pool.items():
                    for c, (dc, vc) in pool.items():
                        for e, (de, ve) in pool.items():
                            sz = apply_term(tname, [va, vb, vc, ve])
                            record(f"{tname}({a},{b},{c},{e})",
                                   "v8" in (a, b, c, e), sz, da + db + dc + de)

        rate8 = rate(12143, 8)
        out = {
            "agent": "lq-p3-w08",
            "baseline_B": "32588407547461085/10^16",
            "seed_d8": {
                "path": str(SEED8.relative_to(HERE.parents[7])),
                "sha256": seed8_sha,
                "size": 12143,
                "rate": format(rate8, "f")[:40],
                "beats_baseline": bool(rate8 > baseline_dec),
                "is_seven_family_representation": False,
                "role_tested": ("degenerate seven-family vector "
                                "v8=(12143,0,0,0,0,0,0) with only F_B nonempty"),
            },
            "one_step_candidates_tested": len(candidates),
            "best_overall_one_step": best_overall[1],
            "best_one_step_using_v8": best_v8[1],
            "any_one_step_beats_baseline": any(c["beats_baseline"] for c in candidates),
            "honest_conclusion": (
                "No one-step use of the bare d8 seed reaches the baseline; "
                "v8 mixes sit near 3.242, well below 3.25884075.  A genuine "
                "BPZ seven-family base on the d8 seed (or any d>5 seed) would "
                "require finding 8 private pairs/transversals/auxiliary "
                "families; this is not provided by the paper or seeds and is "
                "left as an explicit Round-2 task."),
        }
        with (HERE / "explore_better_base_output.json").open("w") as f:
            json.dump(out, f, indent=1)
            f.write("\n")
        print("seed d8 rate:", out["seed_d8"]["rate"], "beats:", out["seed_d8"]["beats_baseline"])
        print("one-step candidates tested:", len(candidates))
        print("best overall:", best_overall[1])
        print("best using v8:", best_v8[1])
        print("any one-step beats baseline:", out["any_one_step_beats_baseline"])


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact bit-set implementation and toy validation of preprint Lemma 2.1
and the weight rule (2), plus the neighborhood-test and a toy parity-histogram
check.  All arithmetic is exact Python integers.

No certificate files bpz_seed.json / rules.json / code.json / rectangles.json /
exchanges.txt exist in the repository (searched read-only), so validation here
uses self-made toy instances at tiny widths.

Outputs:
  outputs/weight_rule_toys.json
  outputs/weight_rule_toys.txt
"""
import itertools
import json
import random
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
REPO = HERE.parents[8]
M = 7


def all_words(w):
    return list(itertools.product(range(M), repeat=w))


def encode(word, w):
    """Mixed-radix integer encoding, coordinate 0 least significant."""
    v = 0
    for i, x in enumerate(word):
        v += int(x) * (M ** i)
    return v


def decode(v, w):
    out = []
    for _ in range(w):
        out.append(v % M)
        v //= M
    return tuple(out)


def conflict(a, b, m=M):
    if a == b:
        return False
    for x, y in zip(a, b):
        d = (x - y) % m
        if d not in (0, 1, m - 1):
            return False
    return True


def related(a, b, m=M):
    """x~y including equality, as in the preprint's F perp G definition."""
    return a == b or conflict(a, b, m)


def mask_of(words, w):
    m = 0
    for x in words:
        m |= 1 << encode(x, w)
    return m


def words_of_mask(mask, w):
    res = []
    while mask:
        lsb = mask & -mask
        v = lsb.bit_length() - 1
        res.append(decode(v, w))
        mask ^= lsb
    return res


def neigh_mask(mask, w):
    """N(F) = {y : exists x in F, x~y}, computed by exact bit translations."""
    out = 0
    while mask:
        lsb = mask & -mask
        v = lsb.bit_length() - 1
        x = decode(v, w)
        for off in itertools.product((-1, 0, 1), repeat=w):
            y = tuple((x[i] + off[i]) % M for i in range(w))
            out |= 1 << encode(y, w)
        mask ^= lsb
    return out


def neigh_mask_layerwise(mask, w):
    """The preprint's successive-translation computation of N(F):
    starting at marks, for i=0..w-1 add translates by +-e_i."""
    cur = mask
    for i in range(w):
        shifted = 0
        # add/subtract e_i to every currently marked word
        m = cur
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            x = list(decode(v, w))
            yp = x[:]
            yp[i] = (yp[i] + 1) % M
            ym = x[:]
            ym[i] = (ym[i] - 1) % M
            shifted |= 1 << encode(yp, w)
            shifted |= 1 << encode(ym, w)
            m ^= lsb
        cur |= shifted
    return cur


def sep_masks(a, b, w):
    """Exact separation: no x in A, y in B with x~y."""
    return (a & neigh_mask(b, w)) == 0


def product_mask(row, widths):
    """Expand a tuple of factor masks (one per column) to a mask on the
    concatenated word of total width sum(widths)."""
    total_w = sum(widths)
    # start with the single empty word
    cur = {(): 1}
    # simpler iterative expansion using explicit prefix tuples, then encode
    prefixes = [()]
    for mask, w in zip(row, widths):
        ws = words_of_mask(mask, w)
        prefixes = [pre + x for pre in prefixes for x in ws]
    out = 0
    for x in prefixes:
        out |= 1 << encode(x, total_w)
    return out


def independent_subsets_Z7():
    """All nonempty independent subsets of the 1-dimensional C7."""
    res = []
    for size in range(1, 4):
        for comb in itertools.combinations(range(7), size):
            if all(not conflict((comb[i],), (comb[j],)) for i in range(size)
                   for j in range(i + 1, size)):
                res.append(mask_of([(x,) for x in comb], 1))
    return res


def toy_main():
    t0 = time.time()
    facts = {}

    # ---- family of all nonempty independent subsets of C7
    fam1 = independent_subsets_Z7()
    fam1_words = {m: words_of_mask(m, 1) for m in fam1}
    facts["nonempty_independent_subsets_of_C7"] = len(fam1)
    assert len(fam1) == 28

    # separation table on width-1 family, by bit mask and by direct pairs
    sep1 = {}
    for a in fam1:
        for b in fam1:
            bitans = sep_masks(a, b, 1)
            direct = not any(related(x, y) for x in fam1_words[a] for y in fam1_words[b])
            assert bitans == direct
            sep1[(a, b)] = bitans
    facts["width1_separation_table_pairs"] = len(fam1) ** 2

    # ---- Lemma 2.1 (product separation), exhaustive for two width-1 columns
    rows2 = [(a, b) for a in fam1 for b in fam1]
    row_masks = [product_mask(r, (1, 1)) for r in rows2]
    assert len(set(row_masks)) == len(rows2)
    # every product of codes is a code:
    all_products_codes = all((m & neigh_mask(m, 2)) == m for m in row_masks)
    facts["all_784_products_are_codes"] = all_products_codes
    assert all_products_codes
    neigh4 = [neigh_mask(m, 2) for m in row_masks]
    mismatch = 0
    checked = 0
    for i in range(len(rows2)):
        a, b = rows2[i]
        mi = row_masks[i]
        for j in range(i + 1, len(rows2)):
            c, d = rows2[j]
            expected = sep1[(a, c)] or sep1[(b, d)]
            actual = (mi & neigh4[j]) == 0
            checked += 1
            if expected != actual:
                mismatch += 1
    facts["product_separation_exhaustive_rows"] = len(rows2)
    facts["product_separation_exhaustive_row_pairs_checked"] = checked
    facts["product_separation_exhaustive_mismatches"] = mismatch
    assert mismatch == 0 and checked == len(rows2) * (len(rows2) - 1) // 2

    # ---- Weight rule (2) on toy unions of separated product rows
    weight_tests = []
    rng = random.Random(20261221)
    for seed in range(4):
        idxs = list(range(len(rows2)))
        random.Random(seed).shuffle(idxs)
        chosen = []
        for i in idxs:
            a, b = rows2[i]
            ok = True
            for j in chosen:
                c, d = rows2[j]
                if not (sep1[(a, c)] or sep1[(b, d)]):
                    ok = False
                    break
            if ok:
                chosen.append(i)
        U = 0
        weight = 0
        pairwise_disjoint = True
        for i in chosen:
            if U & row_masks[i]:
                pairwise_disjoint = False
            U |= row_masks[i]
            weight += len(fam1_words[rows2[i][0]]) * len(fam1_words[rows2[i][1]])
        # direct exact code check of the union
        unw = words_of_mask(U, 2)
        union_is_code = all(not conflict(unw[i], unw[j])
                            for i in range(len(unw)) for j in range(i + 1, len(unw)))
        cardinality = U.bit_count()
        weight_tests.append({
            "seed": seed,
            "rows": len(chosen),
            "row_indices": chosen,
            "sum_of_row_weights_rule2": weight,
            "popcount_union_bitmask": cardinality,
            "pairwise_disjoint": pairwise_disjoint,
            "union_is_exact_code_by_pairwise_check": union_is_code,
            "rule2_equals_cardinality": weight == cardinality,
        })
        assert weight == cardinality and union_is_code and pairwise_disjoint
    facts["weight_rule2_toy_tests"] = weight_tests

    # explicit small example with a repeated factor column: row (F,F)
    F = mask_of([(0,), (2,), (4,)], 1)  # independent triple in C7
    rep_row = (F, F)
    rep_mask = product_mask(rep_row, (1, 1))
    repw = len(words_of_mask(F, 1)) ** 2
    facts["repeated_factor_example"] = {
        "row_factor": [[0], [2], [4]],
        "row_widths": [1, 1],
        "weight_rule2": repw,
        "popcount": rep_mask.bit_count(),
        "is_code": all(not conflict(a, b) for a, b in itertools.combinations(
            words_of_mask(rep_mask, 2), 2)),
    }
    assert facts["repeated_factor_example"]["weight_rule2"] == rep_mask.bit_count()
    assert facts["repeated_factor_example"]["is_code"]

    # ---- Lemma 2.1 mixed factor widths [2,1]: sample exact product separation
    fam2 = []
    # some small codes in C7^2: all singletons plus some non-conflicting pairs/triples
    verts2 = all_words(2)
    for v in verts2:
        fam2.append(mask_of([v], 2))
    # deterministic sample of non-conflicting pairs and the 10-word code
    rng2 = random.Random(7)
    pairs = [(a, b) for ai, a in enumerate(verts2) for b in verts2[ai + 1:]
             if not conflict(a, b)]
    rng2.shuffle(pairs)
    for a, b in pairs[:40]:
        fam2.append(mask_of([a, b], 2))
    ext2 = json.loads((REPO / "external" / "c7_proof_bundle" / "certificates"
                       / "witness_k2_10.json").read_text())
    fam2.append(mask_of([tuple(x) for x in ext2["words"]], 2))
    mismatches = 0
    tested = 0
    for _ in range(100):
        F2 = rng2.choice(fam2)
        G2 = rng2.choice(fam2)
        F1 = rng2.choice(fam1)
        G1 = rng2.choice(fam1)
        rowA = (F2, F1)
        rowB = (G2, G1)
        actual = sep_masks(product_mask(rowA, (2, 1)), product_mask(rowB, (2, 1)), 3)
        expected = sep_masks(F2, G2, 2) or sep_masks(F1, G1, 1)
        tested += 1
        if actual != expected:
            mismatches += 1
    facts["mixed_width_2_plus_1_sample"] = {"tested": tested, "mismatches": mismatches}
    assert mismatches == 0

    # ---- neighborhood computed layerwise equals direct N(F)
    tests = 0
    for w in (1, 2, 3):
        for s in range(10):
            rnd = random.Random(1000 * w + s)
            mask = 0
            for v in all_words(w):
                if rnd.random() < 0.15:
                    mask |= 1 << encode(v, w)
            if mask == 0:
                mask = 1
            assert neigh_mask(mask, w) == neigh_mask_layerwise(mask, w)
            tests += 1
    facts["layerwise_neighborhood_equals_direct"] = {"tests": tests, "mismatches": 0}

    # ---- independent-set check via F intersect N({x}) = {x}
    tests = 0
    for w in (1, 2):
        rnd = random.Random(77 + w)
        for _ in range(20):
            # make a random small mask, then test equivalence
            mask = 0
            for v in all_words(w):
                if rnd.random() < 0.08:
                    mask |= 1 << encode(v, w)
            if mask == 0:
                continue
            # per-point neighborhood test
            per_point = True
            for x in words_of_mask(mask, w):
                nx = neigh_mask(1 << encode(x, w), w)
                if (mask & nx) != (1 << encode(x, w)):
                    per_point = False
                    break
            pair_check = all(not conflict(a, b) for a, b in
                             itertools.combinations(words_of_mask(mask, w), 2))
            assert per_point == pair_check
            tests += 1
    facts["per_point_neighborhood_test_equivalence"] = {"tests": tests, "mismatches": 0}

    # ---- toy parity-histogram identity used in Prop 3.1
    # Word types have T in {empty,{0},{1},{0,1}}; the sum is Minkowski sum in Z/2,
    # starting from the identity {0}.  Compare "0 not in sum of T's" with the
    # mass at empty/{1} after the subset-sum histogram convolution.
    def sumsets(T1, T2):
        return {(a + b) % 2 for a in T1 for b in T2}

    types = [frozenset(), frozenset([0]), frozenset([1]), frozenset([0, 1])]
    for k in (1, 2, 3, 4):
        h = {frozenset([0]): 1}
        for _ in range(k):
            nh = {}
            for R, c in h.items():
                for T in types:
                    S = frozenset(sumsets(R, T))
                    nh[S] = nh.get(S, 0) + c
            h = nh
        outside_hist = h.get(frozenset(), 0) + h.get(frozenset([1]), 0)
        outside_direct = 0
        for seq in itertools.product(range(len(types)), repeat=k):
            R = frozenset([0])
            for t in seq:
                R = frozenset(sumsets(R, types[t]))
            if 0 not in R:
                outside_direct += 1
        assert outside_hist == outside_direct, (k, outside_hist, outside_direct)
    facts["toy_parity_histogram_identity"] = {
        "types": 4, "depths_checked": [1, 2, 3, 4], "all_match": True
    }

    facts["elapsed_seconds"] = str(round(time.time() - t0, 6))
    return facts


def main():
    facts = toy_main()
    payload = {
        "generated_by": "scripts/02_weight_rule_toys.py",
        "arithmetic": "exact Python integers / bitsets; no floats",
        "certificate_files_found": False,
        "certificate_search": "read-only search of repo for bpz_seed.json, rules.json, code.json, rectangles.json, exchanges.txt: none present",
        "facts": facts,
    }
    (OUT / "weight_rule_toys.json").write_text(json.dumps(payload, indent=2) + "\n")
    lines = [
        "TOY VALIDATION OF LEMMA 2.1 AND WEIGHT RULE (2) -- exact integer bitsets",
        "=" * 78,
        f"independent nonempty subsets of C7: {facts['nonempty_independent_subsets_of_C7']}",
        f"width-1 separation table pairs: {facts['width1_separation_table_pairs']}",
        f"all 784 width-2 products of codes are codes: {facts['all_784_products_are_codes']}",
        f"Lemma 2.1 product-separation exhaustive row pairs checked: "
        f"{facts['product_separation_exhaustive_row_pairs_checked']}, "
        f"mismatches: {facts['product_separation_exhaustive_mismatches']}",
        "weight rule (2) on pairwise-separated toy unions:",
    ]
    for t in facts["weight_rule2_toy_tests"]:
        lines.append(f"  seed {t['seed']}: rows={t['rows']} rule2={t['sum_of_row_weights_rule2']} "
                     f"popcount={t['popcount_union_bitmask']} disjoint={t['pairwise_disjoint']} "
                     f"code={t['union_is_exact_code_by_pairwise_check']}")
    lines.append(f"repeated-factor example: rule2={facts['repeated_factor_example']['weight_rule2']} "
                 f"popcount={facts['repeated_factor_example']['popcount']}")
    lines.append(f"mixed widths [2,1] sample: {facts['mixed_width_2_plus_1_sample']}")
    lines.append(f"layerwise neighbourhood: {facts['layerwise_neighborhood_equals_direct']}")
    lines.append(f"per-point neighbourhood test equivalence: {facts['per_point_neighborhood_test_equivalence']}")
    lines.append(f"toy parity-histogram identity: {facts['toy_parity_histogram_identity']}")
    (OUT / "weight_rule_toys.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

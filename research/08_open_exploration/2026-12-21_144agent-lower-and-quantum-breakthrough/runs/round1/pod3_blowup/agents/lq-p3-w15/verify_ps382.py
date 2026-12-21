#!/usr/bin/env python3
"""Exact verification of Polak-Schrijver Proposition 2.1 and the failed direct lift.

Definitions (Polak-Schrijver, IPL 143 (2019) 37-40):
  C_{k,n}: vertex set Z_n, distinct u,v adjacent iff cyclic distance
           dist_n(u,v) = min((u-v) mod n, (v-u) mod n) is < k.
  In C_{k,n}^D two distinct words are adjacent iff dist_n(x_i,y_i) < k for
           every coordinate i; hence a set is independent iff every pair has
           max_i dist_n(x_i,y_i) >= k.

This script uses exact Python integers only for the certification.
Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_ps382.py
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
n, k, D = 382, 108, 5
BASE_NUM, BASE_DEN = 32588407547461085, 10 ** 16


def cd(u, v, mod):
    """Cyclic distance on Z_mod (exact Python ints)."""
    d = abs(u - v)
    return min(d, mod - d)


def main():
    out = {}
    vec = [1, 7, 7 ** 2, 7 ** 3, 7 ** 4]
    vec_mod = [x % n for x in vec]
    out["definition"] = {
        "n": n, "k": k, "D": D,
        "vector_integer": vec, "vector_mod_n": vec_mod,
        "S_description": "S = { t * (1,7,49,343,2401) mod 382 : t in Z_382 }",
        "n_over_k": [n, k],
        "n_over_k_exceeds_7_over_2": 2 * n > 7 * k,
    }
    S = [tuple((t * a) % n for a in vec_mod) for t in range(n)]
    assert len(set(S)) == n, "S must have 382 distinct words"
    out["num_words"] = len(S)
    out["distinct_words"] = len(set(S))

    # ------------------------------------------------------------------
    # METHOD 1: brute force all 382*381/2 = 72771 unordered pairs,
    # direct exact Python integer cyclic distances.
    # ------------------------------------------------------------------
    min_maxdist = None
    min_pair = None
    histogram = {}
    bad = []
    n_pairs = 0
    for i in range(n):
        xi = S[i]
        for j in range(i + 1, n):
            xj = S[j]
            md = 0
            for q in range(D):
                d = cd(xi[q], xj[q], n)
                if d > md:
                    md = d
            n_pairs += 1
            histogram[md] = histogram.get(md, 0) + 1
            if md < k:
                bad.append([i, j, md])
            if min_maxdist is None or md < min_maxdist:
                min_maxdist, min_pair = md, [i, j]
    out["method1_pair_bruteforce"] = {
        "pairs_checked": n_pairs,
        "expected_pairs": n * (n - 1) // 2,
        "bad_pairs_lt_k": bad,
        "num_bad_pairs": len(bad),
        "min_over_pairs_of_max_coord_distance": min_maxdist,
        "attained_at_pair_indices": min_pair,
        "attained_at_pair_words": [list(S[min_pair[0]]), list(S[min_pair[1]])],
        "independent_in_C_k,n^D": len(bad) == 0 and min_maxdist >= k,
        "histogram_maxdist": {str(a): b for a, b in sorted(histogram.items())},
    }
    assert n_pairs == n * (n - 1) // 2 == 72771
    assert not bad and min_maxdist == 108

    # ------------------------------------------------------------------
    # METHOD 2: translation/difference-set check (independent logic).
    # Verify S is an additive subgroup of Z_n^D; then every nonzero
    # difference x-y of distinct elements of S lies in S\{0}, and
    # conversely every nonzero s in S occurs as a difference.  Thus S is
    # independent iff all 381 nonzero s in S have max_q cd(s_q,0) >= k.
    # Also check with numpy int64 vectorisation of the *differences*.
    # ------------------------------------------------------------------
    Sset = set(S)
    zero = tuple([0] * D)
    closed_under_add = True
    for x in S:
        for y in S:
            if tuple((x[q] + y[q]) % n for q in range(D)) not in Sset:
                closed_under_add = False
                break
        if not closed_under_add:
            break
    diffs = sorted(
        tuple((S[i][q] - S[j][q]) % n for q in range(D))
        for i in range(n) for j in range(n) if i != j
    )
    diff_set_equals_S_minus_0 = set(diffs) == (Sset - {zero})
    assert closed_under_add and diff_set_equals_S_minus_0
    bad_s = []
    min_s = None
    for s in S:
        if s == zero:
            continue
        md = max(cd(s[q], 0, n) for q in range(D))
        if md < k:
            bad_s.append([list(s), md])
        if min_s is None or md < min_s:
            min_s = md
    # numpy exact-int64 vectorised difference evaluation
    A = np.array([s for s in S if s != zero], dtype=np.int64)  # (381,5)
    cent = np.minimum(A, n - A)
    md_np = cent.max(axis=1)
    out["method2_difference_subgroup"] = {
        "S_closed_under_addition": closed_under_add,
        "all_differences_of_S_equal_S_minus_0": diff_set_equals_S_minus_0,
        "num_nonzero_differences_checked": len(diffs),
        "num_bad_nonzero_differences_lt_k": len(bad_s),
        "min_nonzero_difference_max_coord_distance": min_s,
        "numpy_int64_min_of_maxdist": int(md_np.min()),
        "numpy_int64_all_ge_k": bool((md_np >= k).all()),
    }
    assert len(bad_s) == 0 and min_s == 108 and int(md_np.min()) == 108

    # ------------------------------------------------------------------
    # 382 in dimension 5 exceeds 367 (exact integer comparison).
    # ------------------------------------------------------------------
    out["382_vs_367"] = {
        "382_gt_367": 382 > 367,
        "382_pow_5": 382 ** 5,
        "367_pow_5": 367 ** 5,
        "382_pow_5_gt_367_pow_5": 382 ** 5 > 367 ** 5,
        "reference_only_d5_382_root_exceeds_d5_367_root":
            "382^(1/5) > 367^(1/5) since 382>367; these are sizes in different graphs/host graphs",
        "note": "382 is the size of S in C_{108,382}^5, not an independent set in C_7^5.",
    }

    # ------------------------------------------------------------------
    # Exact non-lift obstruction: phi(i) = floor(2i/108) mod 7.
    # ------------------------------------------------------------------
    def phi(i):
        return ((2 * i) // k) % 7

    phi_values = [phi(i) for i in range(n)]
    raw_floor = [(2 * i) // k for i in range(n)]
    out["map_phi"] = {
        "formula": "phi(i) = floor(2*i/k) mod 7, k=108, i in {0,...,381}",
        "raw_floor_max": max(raw_floor),
        "raw_floor_values_outside_0_to_6":
            [[i, raw_floor[i]] for i in range(n) if raw_floor[i] > 6],
        "phi_values_count_histogram": {str(v): phi_values.count(v) for v in range(7)},
        "well_defined_as_function_on_cyclic_group": False,
        "non_well_defined_demo": {
            "i": 378,
            "i_equals_minus_4_mod_382": (378 - 382) == -4,
            "phi_from_representative_378": phi(378),
            "floor_2_times_minus4_over_108": (-8) // k,
            "mod_7_of_that": ((-8) // k) % 7,
            "reason": "floor(2i/k) depends on the integer representative; 378..381 give floor=7 which vanishes mod 7 but the negative representatives give -1 mod 7 = 6.",
        },
    }
    # collisions of full image words
    image_words = {}
    for t in range(n):
        img = tuple(phi(x) for x in S[t])
        image_words.setdefault(img, []).append(t)
    collisions = [[list(map(int, k_)), v] for k_, v in image_words.items() if len(v) > 1]
    out["map_phi"]["num_distinct_image_words"] = len(image_words)
    out["map_phi"]["collisions_of_full_image_words"] = collisions
    # confusable pair in C_7^5: all coordinate cyclic distances <= 1
    def c7(a, b):
        return min((a - b) % 7, (b - a) % 7)

    confusable = None
    for i in range(n):
        for j in range(i + 1, n):
            dists = [c7(phi(S[i][q]), phi(S[j][q])) for q in range(D)]
            if max(dists) <= 1:
                confusable = {
                    "t1": i, "t2": j,
                    "word1": list(S[i]), "word2": list(S[j]),
                    "difference_word_mod_382": [(S[j][q] - S[i][q]) % n for q in range(D)],
                    "images_under_phi_coordinatewise": [phi(x) for x in S[i]],
                    "image_of_word2": [phi(x) for x in S[j]],
                    "coordinate_cyclic_distances_mod_7": dists,
                    "max_coordinate_distance_mod_7": max(dists),
                    "confusable_in_C_7^5": max(dists) <= 1,
                }
                break
        if confusable is not None:
            break
    assert confusable is not None
    out["map_phi"]["explicit_confusable_pair"] = confusable
    # Show algebraically the failing inequality: independent pairs need
    # d = floor(2i/k)-floor(2j/k) to satisfy both >=2 and <=5.
    out["homomorphism_proof_audit"] = {
        "claim_for_n_over_k_le_7_over_2": (
            "If x,y in Z_n^D are independent in C_{k,n}^D then phi(x),phi(y) are "
            "independent in C_7^D and distinct, where phi is applied coordinatewise. "
            "For D=5, n/k<=7/2 is exactly the hypothesis 2n<=7k."),
        "coordinate_lemma": (
            "Let representatives i>j in [0,n-1] with k <= i-j <= n-k "
            "(cyclic distance >= k). a=2i/k, b=2j/k in [0,7). Then "
            "floor(a)-floor(b) >= floor(a-b) >= 2 and "
            "floor(a)-floor(b) <= a-b <= 2(n-k)/k = 2n/k - 2 <= 5. "
            "Thus the integer difference d is in {2,3,4,5}; mod 7 its cyclic "
            "distance is min(d,7-d) in {2,3}. Also floor(a)<=floor(2(n-1)/k)<=6 "
            "when 2n<=7k, so phi lands in Z_7."),
        "where_n_over_k_gt_7_over_2_breaks": (
            "Here n/k=382/108=191/54=3.5370... > 7/2. The upper bound "
            "a-b <= 2n/k-2 is 5.074... > 5, so floor(a)-floor(b) can be 6 or 7 "
            "and wrapping mod 7 can turn the difference into 0 or 1; additionally "
            "floor(2i/k) hits 7 for i>=378, so 'mod 7' is representative-dependent. "
            "The explicit pair t=7,15 above realizes the failure."),
    }

    # Check the sufficient-direction lemma exhaustively for small (n,k)
    # with 2n <= 7k, and the reverse inclusion at equality n/k=7/2.
    def check_forward(nn, kk):
        for i in range(nn):
            for j in range(i + 1, nn):
                if cd(i, j, nn) >= kk:
                    a = (2 * i) // kk
                    b = (2 * j) // kk
                    if not (0 <= a <= 6 and 0 <= b <= 6):
                        return False, ("range", nn, kk, i, j, a, b)
                    if c7(a, b) < 2:
                        return False, ("dist", nn, kk, i, j, a, b)
        return True, None

    forward_checks = []
    for nn in range(2, 61):
        for kk in range(1, nn // 2 + 1):
            if 2 * nn <= 7 * kk:
                ok, why = check_forward(nn, kk)
                forward_checks.append([nn, kk, ok])
                assert ok, why
    out["finite_sanity_forward_map_checks"] = {
        "all_passed": all(x[2] for x in forward_checks),
        "num_pairs_n_k_checked": len(forward_checks),
        "range": "all 2<=n<=60, 1<=k<=n/2 with 2n<=7k",
    }
    # equality case: n=7m, k=2m, reverse map psi(a)=m*a
    reverse_checks = []
    for m in range(1, 9):
        nn, kk = 7 * m, 2 * m
        ok = True
        for a in range(7):
            for b in range(a + 1, 7):
                if c7(a, b) >= 2:
                    if cd(m * a, m * b, nn) < kk:
                        ok = False
        reverse_checks.append([m, nn, kk, ok])
        assert ok
    out["equality_case_two_way_homomorphism_checks"] = {
        "description": "For n/k=7/2 (n=7m,k=2m), psi(a)=m*a maps independent sets of C_7^D to independent sets of C_{2m,7m}^D. Forward phi gives the reverse inequality, so alpha equal for every D.",
        "checks_m_1_to_8": reverse_checks,
        "all_passed": all(x[3] for x in reverse_checks),
    }

    # exact baseline comparison for d=5 M=382 and M=367 (informational only)
    out["root_comparison_informational"] = {
        "baseline_exact": "32588407547461085/10^16",
        "d5_382_beats_baseline_exact": 382 * BASE_DEN ** 5 > BASE_NUM ** 5,
        "d5_367_beats_baseline_exact": 367 * BASE_DEN ** 5 > BASE_NUM ** 5,
        "note": "Neither 382 nor 367 is a C_7^5 witness; 382 is only an S size in C_{108,382}^5 and cannot be lifted since 2n>7k.",
    }
    out["conclusion"] = {
        "proposition_2_1_verified": True,
        "S_independent_in_C108_382^5": True,
        "direct_phi_lift_to_C7^5_valid": False,
        "min_max_coordinate_distance": min_maxdist,
        "closest_pair_indices": min_pair,
        "explicit_confusable_pair_t": [confusable["t1"], confusable["t2"]],
    }

    with open(os.path.join(HERE, "ps382_verification.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(json.dumps({k_: out[k_] for k_ in [
        "num_words", "distinct_words", "method1_pair_bruteforce",
        "method2_difference_subgroup", "382_vs_367",
        "conclusion"]}, indent=2))
    print("confusable pair:", json.dumps(confusable, indent=2))
    print("wrote ps382_verification.json")


if __name__ == "__main__":
    main()

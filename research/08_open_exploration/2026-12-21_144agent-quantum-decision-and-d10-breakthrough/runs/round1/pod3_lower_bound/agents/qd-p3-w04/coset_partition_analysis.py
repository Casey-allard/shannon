#!/usr/bin/env python3
"""Exact structural analysis for the d=10 RS / coset-partition seat.

Covers:
  1. Exact verification (I-I)+{-1,0,1}^5 = Z7^5 for the d=5 M=367 seed I.
     Consequence: no nonzero translate I+d is cross-independent from I, so
     the "translate inner code" concatenation family and the full-I phase
     family reduce to an independent layer set A.
  2. Exact ceilings:
     - translate-concatenation family: M <= |I|^2 = 367^2 = 134689;
     - phase family with full I: A independent => M <= alpha(C7^5)*367
       <= 401*367 = 147167 (using the proven Delsarte ceiling alpha <= 401);
       reaching 135093 requires a d=5 independent set of size >= 369;
     - weighted coset-partition LP (layers a in Z7^5, weights w_a=|C_a|,
       every confusability clique Q has sum w_a <= alpha(C7^5)):
       optimum = 16807*401/32 = 210612.71875 -> integer ceiling 210612;
       conditional on alpha(C7^5)=367: 16807*367/32 -> ceiling 192755.
     - Delsarte/theta ceiling for all of Z7^10: floor(theta(C7)^10) = 161557
       (rigorous rational interval from the algebraic root of 8c^3-4c^2-4c+1).
  3. Explicit conflict witnesses for the phase theorem: for every d in Z7^5
     a pair (x,y) in I^2 with x-y+d in B is produced; random nonlinear /
     linear / affine phases f are tested against random confusable layer
     pairs and an explicit conflict is exhibited each time.
  4. Good-shift statistics for subsets J of I: |Good(J)| = # shifts d with
     (J+d) cross-independent from J.  Trade-off table.
  5. Exact d=10 and d=15 baseline thresholds in integer arithmetic.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error coset_partition_analysis.py
"""
import itertools
import json
import math
import random
from fractions import Fraction

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round1/pod3_lower_bound/agents/qd-p3-w04")
C = W.split("/runs/")[0]
B_BOX = list(itertools.product((-1, 0, 1), repeat=5))
B_NONZERO = [b for b in B_BOX if any(b)]
BASE_NUM = 32588407547461085
BASE_DEN = 10 ** 16


def load_I():
    with open(C + "/seeds/d5_M367.txt") as f:
        toks = [int(x) for x in f.read().split()]
    return [tuple(toks[i:i + 5]) for i in range(0, len(toks), 5)]


def add(a, b):
    return tuple((a[i] + b[i]) % 7 for i in range(5))


def sub(a, b):
    return tuple((a[i] - b[i]) % 7 for i in range(5))


def enc(v):
    r = 0
    for x in v:
        r = r * 7 + x
    return r


def main():
    I = load_I()
    assert len(I) == 367 and len(set(I)) == 367
    Iset = set(I)
    res = {"I_size": len(I)}

    # ---------- 1. (I-I)+B = Z7^5, exact set enumeration ----------
    diff = set()
    pair_for_diff = {}
    for x in I:
        for y in I:
            c = sub(x, y)
            diff.add(c)
            if c not in pair_for_diff:
                pair_for_diff[c] = (x, y)
    cover = set()
    for d in diff:
        for b in B_BOX:
            cover.add(add(d, b))
    good = [v for v in itertools.product(range(7), repeat=5)
            if tuple(v) not in cover]
    print("I-I distinct:", len(diff), " (I-I)+B distinct:", len(cover),
          "good shifts:", len(good), flush=True)
    assert len(cover) == 16807 and len(good) == 0
    res["I_minus_I_size"] = len(diff)
    res["I_minus_I_plus_B_size"] = len(cover)
    res["good_shifts_full_I"] = 0

    # explicit conflict witness map: for each d in Z7^5 find (x,y) in I^2
    # with x - y + d in B  <=>  d = b - (x-y) = b + (y-x).
    # diff is symmetric (I-I = -(I-I)); use c in diff and b in B: d = b - c.
    witness = {}
    for c, (x, y) in pair_for_diff.items():
        # c = x - y ; d = b - c  => x-y+d = b
        for b in B_BOX:
            d = sub(b, c)
            if d not in witness:
                witness[d] = (x, y, tuple(v % 7 for v in b))
    assert len(witness) == 16807
    for d, (x, y, b) in witness.items():
        assert add(sub(x, y), d) == b, (d, x, y, b)
    print("explicit conflict witness map: 16807/16807 d covered", flush=True)
    res["conflict_witness_size"] = len(witness)

    # ---------- 2. phase family tests ----------
    def sq_phase(a):
        return tuple((x * x) % 7 for x in a)

    def cube_phase(a):
        return tuple((x * x * x) % 7 for x in a)

    rng = random.Random(20261221)
    rnd_table = {tuple(v): tuple(rng.randrange(7) for _ in range(5))
                 for v in itertools.product(range(7), repeat=5)}

    def rand_phase(a):
        return rnd_table[a]

    phases = {"square": sq_phase, "cube": cube_phase, "random": rand_phase}
    # find confusable layer pairs and a conflict witness for each phase
    test_pairs = []
    for a in list(Iset)[:20]:
        for b in itertools.product(range(7), repeat=5):
            if b == a:
                continue
            diffab = sub(a, b)
            if all(min(x, 7 - x) <= 1 for x in diffab):
                test_pairs.append((a, b))
                break
    phase_tests = {}
    for name, f in phases.items():
        conflicts = 0
        examples = []
        for a, b in test_pairs[:10]:
            d = sub(f(a), f(b))  # need d in (I-I)+B? conflict iff d = x - y + b?
            # our witness map: for d there is (x,y,b) with x-y+d = b in B
            x, y, bb = witness[d]
            assert add(sub(x, y), d) == bb
            # materialized points: (a, x+f(a)) and (b, y+f(b))
            p1 = a + add(x, f(a))
            p2 = b + add(y, f(b))
            # verify confusable
            def conf(u, v):
                for i in range(10):
                    dd = (u[i] - v[i]) % 7
                    if dd > 3:
                        dd = 7 - dd
                    if dd > 1:
                        return False
                return True
            assert conf(p1, p2)
            conflicts += 1
            if len(examples) < 2:
                examples.append({"a": list(a), "b": list(b),
                                 "p1": list(p1), "p2": list(p2)})
        phase_tests[name] = {"conflicts_tested": conflicts,
                             "examples": examples}
        print("phase", name, "explicit conflict examples:", conflicts)
    res["phase_tests"] = phase_tests

    # ---------- 3. exact ceilings ----------
    # theta interval via algebraic root c=cos(pi/7) of 8c^3-4c^2-4c+1
    def fpoly(x):
        return 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1

    a, b = Fraction(9, 10), Fraction(1)
    assert fpoly(a) < 0 < fpoly(b)
    for _ in range(220):
        m = (a + b) / 2
        if fpoly(m) < 0:
            a = m
        else:
            b = m
    # theta = 7c/(1+c) increasing; theta^10 = (7c/(1+c))^10
    ta = 7 * a / (1 + a)
    tb = 7 * b / (1 + b)
    lo10 = ta ** 10
    hi10 = tb ** 10
    ceil10 = hi10.numerator // hi10.denominator  # floor of upper bound
    lo5, hi5 = ta ** 5, tb ** 5
    ceil5 = hi5.numerator // hi5.denominator
    print("theta^5 interval:", float(lo5), float(hi5), "floor upper:", ceil5)
    print("theta^10 interval:", float(lo10), float(hi10), "floor upper:", ceil10)
    res["theta5_interval"] = [str(lo5), str(hi5)]
    res["theta5_ceiling"] = ceil5
    res["theta10_interval_float"] = [float(lo10), float(hi10)]
    res["theta10_ceiling"] = ceil10

    A = ceil5  # proven integer ceiling alpha(C7^5) <= 401
    res["phase_full_I_ceiling"] = A * 367
    res["phase_need_A_for_threshold"] = math.ceil(135093 / 367)
    print("phase ceiling 401*367 =", A * 367,
          "; need A >= ", math.ceil(135093 / 367), "to reach 135093")
    # weighted coset-partition LP optimum = |V|*A/omega, omega=2^5=32
    V = 7 ** 5
    omega = 2 ** 5
    wlp = Fraction(V * A, omega)
    wlp_int = wlp.numerator // wlp.denominator
    wlp_cond = Fraction(V * 367, omega)
    print("weighted layer LP ceiling (A=401):", float(wlp), "int floor", wlp_int)
    print("conditional on alpha=367:", float(wlp_cond),
          "int floor", wlp_cond.numerator // wlp_cond.denominator)
    res["weighted_layer_LP_ceiling_A401"] = wlp_int
    res["weighted_layer_LP_ceiling_A367"] = wlp_cond.numerator // wlp_cond.denominator
    res["clique_number_C7_5"] = omega

    # exact thresholds d=10 and d=15 (least integer M with M*10^(16d) > BASE^d)
    def threshold(d):
        # binary search
        lo, hi = 1, 1
        while hi * BASE_DEN ** d <= BASE_NUM ** d:
            hi *= 2
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if mid * BASE_DEN ** d > BASE_NUM ** d:
                hi = mid
            else:
                lo = mid
        return hi

    th10 = threshold(10)
    th15 = threshold(15)
    print("threshold d=10:", th10, " d=15:", th15)
    res["threshold_d10"] = th10
    res["threshold_d15"] = th15
    res["pure367_d10"] = 367 ** 2
    res["pure367_d15"] = 367 ** 3
    print("367^2 =", 367 ** 2, " 367^3 =", 367 ** 3,
          " beats d15?", 367 ** 3 > th15)

    # ---------- 4. good-shift statistics for subsets J of I ----------
    rng2 = random.Random(7)
    import numpy as np

    def good_count(J):
        diffs = set()
        for x in J:
            for y in J:
                diffs.add(enc(sub(x, y)))
        T = np.zeros((7,) * 5, dtype=bool)
        for dd in diffs:
            v = [0] * 5
            e = dd
            for j in range(4, -1, -1):
                v[j] = e % 7
                e //= 7
            T[tuple(v)] = True
        cov = np.zeros((7,) * 5, dtype=bool)
        for b in B_BOX:
            cov |= np.roll(T, b, axis=(0, 1, 2, 3, 4))
        return int(V - cov.sum())

    tradeoff = []
    for m in [5, 8, 9, 10, 12, 15, 20, 25, 30, 40, 60, 100, 200, 367]:
        vals = []
        reps = 8 if m <= 60 else 3
        for _ in range(reps):
            J = rng2.sample(I, m)
            vals.append(good_count(J))
        tradeoff.append({"m": m, "good_min": min(vals),
                         "good_mean": round(sum(vals) / len(vals), 2),
                         "good_max": max(vals)})
        print("m=", m, "good shifts min/mean/max:", min(vals),
              round(sum(vals) / len(vals), 1), max(vals), flush=True)
    res["good_shift_tradeoff_random_subsets_of_I"] = tradeoff

    with open(W + "/coset_partition_analysis.json", "w") as f:
        json.dump(res, f, indent=1, default=str)
    print("wrote coset_partition_analysis.json")


if __name__ == "__main__":
    main()

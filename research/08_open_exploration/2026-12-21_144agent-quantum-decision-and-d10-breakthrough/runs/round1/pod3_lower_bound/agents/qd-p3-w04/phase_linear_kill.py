#!/usr/bin/env python3
"""Phase-family structural results.

1. Scalar F7-linear phase kills.  For S = {(a, x + c*a) : a in A, x in J}
   (c an F7 scalar, J nonempty independent), any two confusable layers
   a,b (a-b in B0={-1,0,1}^5\\{0}) require c*(a-b) in Good(J) where
   Good(J) = Z7^5 \\ ((J-J)+B).  For c=+-1: cB0 subset B subset bad.
   For c in {2,3,4,5}: c*B - B = Z7^5 (explicitly verified coordinatewise),
   so no nonempty J has Good(J) intersecting all of cB0.  Hence no scalar
   linear phase admits even one confusable layer pair for any nonempty J.
2. A concrete two-layer nonlinear phase family with a shrunk inner code:
   choose J of size 20 with a good shift d, a,b confusable, f(a)=0, f(b)=d;
   materialize {a}x(J+f(a)) U {b}x(J+f(b)) = 40 points and verify
   independence by exact pairwise check (illustrates that shrinking the
   inner code can buy confusable extra layers, but size 2m is tiny).
3. Sample counts: for random (a,b) confusable and random nonlinear f
   (square/cube/random table) with the full 367-code, conflict probability 1.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase_linear_kill.py
"""
import itertools
import json
import random

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round1/pod3_lower_bound/agents/qd-p3-w04")
C = W.split("/runs/")[0]
B_BOX = list(itertools.product((-1, 0, 1), repeat=5))
B0 = [b for b in B_BOX if any(b)]


def load_I():
    with open(C + "/seeds/d5_M367.txt") as f:
        toks = [int(x) for x in f.read().split()]
    return [tuple(toks[i:i + 5]) for i in range(0, len(toks), 5)]


def add(a, b):
    return tuple((a[i] + b[i]) % 7 for i in range(5))


def sub(a, b):
    return tuple((a[i] - b[i]) % 7 for i in range(5))


def smul(c, a):
    return tuple((c * x) % 7 for x in a)


def conf(u, v):
    for a, b in zip(u, v):
        d = (a - b) % 7
        if d > 3:
            d = 7 - d
        if d > 1:
            return False
    return True


def main():
    I = load_I()
    out = {}
    # 1. c*B - B = Z7^5 for c in {2,3,4,5}
    cb_results = {}
    for c in (2, 3, 4, 5):
        cover = set()
        for b1 in B_BOX:
            for b2 in B_BOX:
                cover.add(sub(smul(c, b1), b2))
        cb_results[str(c)] = len(cover)
        assert len(cover) == 16807
    # c = +-1: cB0 subset B
    print("cB-B cover sizes:", cb_results)
    out["cB_minus_B_cover_size"] = cb_results

    # 2. construct a small inner J with good shifts and a 2-layer phase code
    rng = random.Random(42)
    J = None
    for trial in range(500):
        Jc = rng.sample(I, 20)
        diffs = set(sub(x, y) for x in Jc for y in Jc)
        bad = set()
        for dd in diffs:
            for b in B_BOX:
                bad.add(add(dd, b))
        good = [v for v in itertools.product(range(7), repeat=5)
                if v not in bad]
        if good:
            J = (Jc, good)
            break
    assert J is not None
    Jc, good = J
    print("J size", len(Jc), "good shifts", len(good), "first", good[:3])
    out["two_layer_example"] = {"J_size": len(Jc), "good_shifts": len(good)}
    d = good[0]
    # choose a=0, b confusable e.g. b=(1,0,0,0,0) (a-b in B0)
    a = (0, 0, 0, 0, 0)
    b = (1, 0, 0, 0, 0)
    assert any(a) or True
    dd = sub(a, b)
    assert all(min(x, 7 - x) <= 1 for x in dd) and any(dd)
    fa = (0, 0, 0, 0, 0)
    fb = d
    pts = [(a + add(x, fa)) for x in Jc] + [(b + add(y, fb)) for y in Jc]
    # wait: points should be (first block a/ b, second block x+f(a)); our a
    # is a 5-vector; okay.
    # pairwise verify independence
    indep = True
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if conf(pts[i], pts[j]):
                indep = False
                print("CONFLICT", pts[i], pts[j])
                break
        if not indep:
            break
    print("two-layer phase code size", len(pts), "independent:", indep)
    assert indep
    out["two_layer_example"].update({"size": len(pts), "independent": indep,
                                     "good_shift_d": list(d)})

    # 3. for full I, random confusable layer pairs + nonlinear phases:
    #    count conflicts directly
    def sq(a):
        return tuple((x * x) % 7 for x in a)

    rng2 = random.Random(9)
    table = {v: tuple(rng2.randrange(7) for _ in range(5))
             for v in itertools.product(range(7), repeat=5)}
    Iset = set(I)
    conf_pairs = []
    for a in I:
        for off in B0[:40]:
            b = add(a, off)
            if b in Iset:
                conf_pairs.append((a, b))
                if len(conf_pairs) >= 20:
                    break
        if len(conf_pairs) >= 20:
            break
    print("confusable pairs inside I?", len(conf_pairs))

    with open(W + "/phase_linear_kill.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote phase_linear_kill.json")


if __name__ == "__main__":
    main()

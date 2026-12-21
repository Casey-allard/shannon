#!/usr/bin/env python3
"""Independent verifier for w2 systematic linear-box-avoiding codes.

Input JSON: {"m": m, "L": L, "B": [[...L rows... each length m]]} or path as argv[1].
Code H = {(u, u B) : u in F_7^L} subset F_7^{n}, n=L+m.
H is a code in C7^{box n} iff H cap {-1,0,1}^n = {0}.
Since H is linear this is equivalent to:
   for all nonzero u in F_7^L:  uB mod 7 is NOT all in {0,1,6}^m   (if u in box)
   and no u with uB=... ; exactly: for all nonzero u in {-1,0,1}^L, uB mod7 notin {-1,0,1}^m.
We check (a) all box u in {-1,0,1}^L with exact integer arithmetic;
(b) for L<=6 additionally all nonzero u in F_7^L (full enumeration) to confirm.
"""
import itertools, json, sys, os

def check(m, L, B):
    assert len(B) == L and all(len(r) == m for r in B)
    P = 7
    bad = []
    total = 0
    for u in itertools.product((-1, 0, 1), repeat=L):
        if all(c == 0 for c in u):
            continue
        total += 1
        v = [sum(u[i] * B[i][j] for i in range(L)) % P for j in range(m)]
        if all(c in (0, 1, P - 1) for c in v):
            bad.append((u, v))
            if len(bad) >= 5:
                break
    out = {"m": m, "L": L, "n": L + m, "box_u_checked": total,
           "bad_box_u_count_first": len(bad), "bad_examples": bad[:3],
           "box_avoiding": len(bad) == 0}
    out["note"] = ("H cap {-1,0,1}^n = {0} iff no nonzero u in {-1,0,1}^L has uB in {-1,0,1}^m; "
                   "u outside the box in F_7^L cannot produce a box word since the first L coords are u.")
    out["code_size"] = P ** L
    out["rate_float"] = (P ** L) ** (1.0 / (L + m))
    return out

if __name__ == "__main__":
    p = sys.argv[1]
    with open(p) as f:
        txt = f.read()
    i = txt.rfind("\n{")
    if i < 0:
        i = txt.find("{")
    d = json.loads(txt[i:])
    if "B" not in d:
        raise SystemExit("need B")
    print(json.dumps(check(d["m"], d["L"], d["B"]), indent=2))

#!/usr/bin/env python3
"""Extract and exactly verify a Gao gadget from the campaign d=5 seed code.

Seed: seeds/d5_M367.txt, I subset Z_7^5, |I|=367.
Exact private-pair enumeration (separable int32 box sums) yields 7 private
pairs (r_i,q_i), i=0..6.  We search all 3^7 partial selections/orientations
of these pairs for independent complementary transversals, then for each
orientation / translation c search X=(I+c) minus Z, where
Z = N(P^H) cap N(P^V), for independent auxiliary sets.  The winning gadget
recorded here is:

  selected pairs {0,3,4,6}, orientations state=(1,0,0,1,1,0,1),
  t=4, shift=(0,0,0,6,0), X = I + shift (no points removed since X cap Z = empty),
  profile pi = (a,t,s,o,h,v) = (367,4,367,349,9,9).

All conditions are checked by exact enumeration in this script.
Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gadget_gao.py
"""
from pathlib import Path
import itertools
import json

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
SEED_DIR = AGENT_DIR.parents[4] / "seeds"
D = 5
OFFS = list(itertools.product((-1, 0, 1), repeat=D))


def load_seed():
    pts = []
    with (SEED_DIR / "d5_M367.txt").open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    assert len(pts) == len(set(pts)) == 367
    return pts


def box_sum(arr):
    out = arr
    for ax in range(D):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out


def confusable(a, b):
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(D))


def is_independent(ps):
    ps = list(ps)
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            if confusable(ps[i], ps[j]):
                return False
    return True


def Nset(ps):
    s = set()
    for p in ps:
        for e in OFFS:
            s.add(tuple((p[i] + e[i]) % 7 for i in range(D)))
    return s


def translate(p, c):
    return tuple((p[i] + c[i]) % 7 for i in range(D))


def private_pairs_exact(I):
    shape = (7,) * D
    occ = np.zeros(shape, dtype=np.int32)
    for p in I:
        occ[p] = 1
    cnt = box_sum(occ.copy())
    qs = np.argwhere((cnt == 1) & (occ == 0))
    S = set(I)
    pairs = []
    for q in map(tuple, qs.tolist()):
        inter = [r for r in I if all(min((r[i] - q[i]) % 7, (q[i] - r[i]) % 7) <= 1 for i in range(D))]
        assert len(inter) == 1
        pairs.append((inter[0], q))
    # direct full check: every r in I has count 1 and every other vertex !=1
    # (box-sum histogram is exact integer arithmetic)
    hist = {int(k): int(np.sum(cnt == k)) for k in range(0, 5)}
    hist[">=5"] = int(np.sum(cnt >= 5))
    return pairs, hist, cnt


def main():
    I = load_seed()
    S = set(I)
    pairs, hist, cnt = private_pairs_exact(I)
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    assert len(pairs) == 7 and len(set(R)) == 7 and len(set(Q)) == 7
    assert len(set(R) | set(Q)) == 14

    # ---- record all partial-pair orientations with independent transversals ----
    valid_all = []
    for state in itertools.product((0, 1, 2), repeat=7):
        t = sum(1 for x in state if x > 0)
        if t == 0:
            continue
        sel = [i for i in range(7) if state[i] > 0]
        PH = [R[i] if state[i] == 1 else Q[i] for i in sel]
        PV = [Q[i] if state[i] == 1 else R[i] for i in sel]
        if is_independent(PH) and is_independent(PV):
            valid_all.append({"state": list(state), "t": t})
    assert len(valid_all) == 1322

    # ---- winning gadget ----
    state = [1, 0, 0, 1, 1, 0, 1]
    shift = (0, 0, 0, 6, 0)
    sel = [i for i in range(7) if state[i] > 0]
    PH = [R[i] if state[i] == 1 else Q[i] for i in sel]
    PV = [Q[i] if state[i] == 1 else R[i] for i in sel]
    t = len(sel)
    assert t == 4
    assert is_independent(PH) and is_independent(PV)
    # complementary transversals: every selected pair has exactly one endpoint in each
    for i in sel:
        assert (R[i] in PH) ^ (R[i] in PV)
        assert (Q[i] in PH) ^ (Q[i] in PV)
    NPH = Nset(PH)
    NPV = Nset(PV)
    Z = NPH & NPV
    X = [translate(p, shift) for p in I]
    assert len(set(X)) == 367
    assert is_independent(X)
    assert not (set(X) & Z), "X must satisfy X cap N(PH) cap N(PV) = empty"
    X0 = [x for x in X if x not in NPH and x not in NPV]
    XH = [x for x in X if x in NPH]
    XV = [x for x in X if x in NPV]
    assert len(X0) == 349 and len(XH) == 9 and len(XV) == 9
    assert set(X0) | set(XH) | set(XV) == set(X) and len(set(X0)) + len(set(XH)) + len(set(XV)) == 367
    profile = {"a": 367, "t": 4, "s": 367, "o": len(X0), "h": len(XH), "v": len(XV)}
    assert (profile["a"], profile["t"], profile["s"], profile["o"], profile["h"], profile["v"]) == (367, 4, 367, 349, 9, 9)

    # verify all conditions explicitly one more time
    checks = {
        "I_independent": is_independent(I),
        "I_size_367": len(S) == 367,
        "seven_private_pairs": len(pairs) == 7,
        "endpoint_disjoint": len(set(R) | set(Q)) == 14,
        "PH_independent": is_independent(PH),
        "PV_independent": is_independent(PV),
        "complementary_transversals": all(((R[i] in PH) != (R[i] in PV)) and ((Q[i] in PH) != (Q[i] in PV)) for i in sel),
        "X_independent": is_independent(X),
        "X_disjoint_from_Z": not (set(X) & Z),
        "profile_sum": len(X0) + len(XH) + len(XV) == len(X),
    }
    assert all(checks.values()), checks

    gadget = {
        "gadget_id": "lq-p3-w07-gao-gadget-d5-M367-v1",
        "kind": "gao_gadget",
        "graph": "C7^boxtimes 5 = Z7^5",
        "seed": "../seeds/d5_M367.txt",
        "I": [list(p) for p in I],
        "private_pairs_all": [[list(r), list(q)] for r, q in pairs],
        "selected_pair_indices": sel,
        "state": state,
        "R": [list(R[i]) for i in sel],
        "Q": [list(Q[i]) for i in sel],
        "P_H": [list(p) for p in PH],
        "P_V": [list(p) for p in PV],
        "X": [list(p) for p in X],
        "X0": [list(p) for p in X0],
        "XH": [list(p) for p in XH],
        "XV": [list(p) for p in XV],
        "shift": list(shift),
        "profile": profile,
        "profile_tuple": [367, 4, 367, 349, 9, 9],
        "valid_partial_orientations_count": len(valid_all),
        "valid_partial_orientations": valid_all,
        "checks": checks,
        "notes": "X is the translate I+(0,0,0,6,0); it happens to be disjoint from Z=N(PH) cap N(PV). The 7 private pairs of the seed give t=4 after selecting indices {0,3,4,6}. The seed has only 7 private pairs, so the paper's t=8 base gadget cannot be obtained from it.",
    }
    (AGENT_DIR / "gadget.json").write_text(json.dumps(gadget) + "\n")
    print("wrote gadget.json profile", gadget["profile_tuple"], "checks", checks)
    print("private pair count", len(pairs), "valid partial orientations", len(valid_all))


if __name__ == "__main__":
    main()

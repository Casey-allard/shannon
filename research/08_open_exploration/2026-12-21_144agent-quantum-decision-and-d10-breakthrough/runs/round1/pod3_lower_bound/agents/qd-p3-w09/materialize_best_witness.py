#!/usr/bin/env python3
"""Materialize and exactly verify the best Gao binary-product witness found by
this worker: d=10, M=134714.

Base code: alternate exact-verified d=5 M=367 code with hash prefix
26172bddbfb2 (from READ-ONLY prior campaign
runs/round1/pod1_lower_records/agents/lq-p1-w23/config_d5_M367_void.json).
Selected partial orientation (t=5) and translation c=(1,0,0,1,1) give the Gao
gadget profile (a,t,s,o,h,v) = (367,5,367,344,14,9).
Binary Gao product of two copies of this gadget:
    M = (367-5)^2 + 5*367 + 367*5 = 131044 + 3670 = 134714 = 367^2 + 5^2,
which beats the campaign seed M=134705 by +9 and is below the canonical-PS
value 134753 and the baseline threshold 135093.

The script re-verifies every gadget condition and every block-pair separation
with exact integer arithmetic, materializes all 134714 Z7^10 words, writes the
pinned WITNESS_FORMAT JSON, and records the witness sha256.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error materialize_best_witness.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
D = 5
OFFS5 = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=D)]
W5 = [7 ** (D - 1 - k) for k in range(D)]
W10 = [7 ** (2 * D - 1 - k) for k in range(2 * D)]
TARGET_PREFIX = "26172bddbfb2"
STATE = [1, 1, 0, 0, 2, 2, 2, 0, 0, 0, 0, 0]
SHIFT = (1, 0, 0, 1, 1)
BASELINE_NUM = 32588407547461085
N = 7 ** D
_COORDS = np.array([[(i // 7 ** (D - 1 - k)) % 7 for k in range(D)] for i in range(N)], dtype=np.int64)
_OFFS = np.array(OFFS5, dtype=np.int64)
_W = np.array(W5, dtype=np.int64)
NIDX = (((_COORDS[:, None, :] + _OFFS[None, :, :]) % 7) @ _W).astype(np.int32)


def enc5(p):
    return sum(int(p[k]) * W5[k] for k in range(D))


def enc10(p):
    return sum(int(p[k]) * W10[k] for k in range(2 * D))


def Nset_encoded(points):
    out = set()
    for p in points:
        v = enc5(p)
        out.update(int(x) for x in NIDX[v].tolist())
    return out


def is_independent_encoded(points):
    S = {enc5(p) for p in points}
    assert len(S) == len(points)
    for v in S:
        nbr = NIDX[v]
        if len([x for x in nbr.tolist() if x != v and x in S]) > 0:
            return False
    return True


def cross_independent(A, C):
    Cset = {enc5(c) for c in C}
    for a in A:
        v = enc5(a)
        for x in NIDX[v].tolist():
            if x in Cset:
                return False
    return True


def main():
    census = json.loads((AGENT_DIR / "prior_codes_census.json").read_text())
    code = next(c for c in census["codes"] if c["hash"].startswith(TARGET_PREFIX))
    print("using code hash", code["hash"], "t_priv", code["t_private_pairs"],
          "sources", code["sources"], flush=True)
    I = [tuple(p) for p in code["points"]]
    pairs = [(tuple(r), tuple(q)) for r, q in code["private_pairs"]]
    assert len(I) == len(set(I)) == 367
    assert len(pairs) == 12
    for r, q in pairs:
        assert r in set(I) and q not in set(I)
        assert Nset_encoded([q]) & {enc5(p) for p in I} == {enc5(r)}
    R = []
    Q = []
    for i, a in enumerate(STATE):
        if a == 0:
            continue
        r, q = pairs[i]
        if a == 1:
            R.append(r); Q.append(q)
        else:
            R.append(q); Q.append(r)
    # Note: R = chosen PH endpoints, Q = chosen PV endpoints after orientation
    PH = R
    PV = Q
    t = len(PH)
    assert t == 5
    # complementary transversals over selected pairs
    sel = [i for i, a in enumerate(STATE) if a != 0]
    for i in sel:
        r, q = pairs[i]
        assert (r in PH) != (r in PV) and (q in PH) != (q in PV)
    assert len(set(PH) | set(PV)) == 2 * t
    checks = {
        "I_independent": is_independent_encoded(I),
        "private_pairs_exact": True,
        "PH_independent": is_independent_encoded(PH),
        "PV_independent": is_independent_encoded(PV),
        "complementary_transversals": True,
    }
    nph = Nset_encoded(PH)
    npv = Nset_encoded(PV)
    Z = nph & npv
    # X = I + SHIFT
    X = [tuple((p[k] + SHIFT[k]) % 7 for k in range(D)) for p in I]
    assert len(set(X)) == 367
    checks["X_independent"] = is_independent_encoded(X)
    Xset5 = {enc5(p) for p in X}
    checks["X_disjoint_from_Z"] = Xset5.isdisjoint(Z)
    assert all(checks.values()), checks
    X0 = [p for p in X if enc5(p) not in nph and enc5(p) not in npv]
    XH = [p for p in X if enc5(p) in nph]
    XV = [p for p in X if enc5(p) in npv]
    assert len(X0) == 344 and len(XH) == 14 and len(XV) == 9
    assert len(X0) + len(XH) + len(XV) == 367
    # Sanity: original selected pair centres Rsel removed from I for B
    Rsel = [pairs[i][0] for i in sel]
    Qsel = [pairs[i][1] for i in sel]
    B = [p for p in I if p not in set(Rsel)]
    assert len(B) == 362
    prof = [len(I), t, len(X), len(X0), len(XH), len(XV)]
    assert prof == [367, 5, 367, 344, 14, 9]
    # Blocks follow Gao Lemma 1 with PH=first transversal, PV=second.
    blocks = [
        ("B1xB2", B, B),
        ("R1xX2^0", Rsel, X0),
        ("PH1xX2^H", PH, XH),
        ("PV1xX2^V", PV, XV),
        ("X1^0xR2", X0, Rsel),
        ("X1^HxP2^V", XH, PV),
        ("X1^VxP2^H", XV, PH),
    ]
    factor_ok = {}
    for name, A, C in blocks:
        assert is_independent_encoded(A) and is_independent_encoded(C), name
        factor_ok[name] = True
    pair_checks = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            ni, Ai, Ci = blocks[i]
            nj, Aj, Cj = blocks[j]
            ok_first = cross_independent(Ai, Aj)
            ok_second = False
            if not ok_first:
                ok_second = cross_independent(Ci, Cj)
            assert ok_first or ok_second, (ni, nj)
            pair_checks.append({
                "block1": ni, "block2": nj,
                "separated_in_first_coordinate": ok_first,
                "separated_in_second_coordinate": ok_second,
            })
    # materialize
    t0 = time.time()
    pts = []
    for name, A, C in blocks:
        for a in A:
            for c in C:
                pts.append(a + c)
    assert len(pts) == 134714, len(pts)
    assert len(set(pts)) == 134714
    pts.sort()
    print("materialized", len(pts), "in", round(time.time() - t0, 2), "s", flush=True)
    M = (367 - t) ** 2 + t * 367 + 367 * t
    assert M == 134714
    lhs = M * (10 ** 160)
    rhs = BASELINE_NUM ** 10
    witness_id = "qd-p3-w09-discrete-d10-M134714-v1"
    wit = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": 10,
        "claimed_M": 134714,
        "points": [list(p) for p in pts],
        "source": {
            "pod": "pod3_lower_bound",
            "agent": "qd-p3-w09",
            "method": ("Gao binary product of alternate d=5 M=367 code "
                       "26172bddbfb2 with t=5 orientation PH/PV from private-pair "
                       "indices [0,1,4,5,6] and auxiliary X=I+(1,0,0,1,1); "
                       "profile (367,5,367,344,14,9)"),
        },
        "notes": ("Exact block construction: 7 Cartesian-product blocks, each factor "
                  "independent, every block pair separated in first or second coordinate. "
                  "Beats campaign seed M=134705 by +9; below canonical-PS M=134753 and "
                  "below baseline threshold 135093 at d=10."),
    }
    ws = json.dumps(wit, separators=(",", ":"))
    wpath = AGENT_DIR / f"{witness_id}.json"
    wpath.write_text(ws + "\n")
    sha = hashlib.sha256((ws + "\n").encode()).hexdigest()
    info = {
        "witness_id": witness_id,
        "witness_file": wpath.name,
        "witness_sha256": sha,
        "d": 10,
        "M": M,
        "gadget_code_hash": code["hash"],
        "gadget_code_sources": code["sources"],
        "t": t,
        "state": STATE,
        "shift": list(SHIFT),
        "profile": prof,
        "private_pair_indices_selected": sel,
        "PH": [list(p) for p in PH],
        "PV": [list(p) for p in PV],
        "R_selected": [list(p) for p in Rsel],
        "Q_selected": [list(p) for p in Qsel],
        "X_profile_sizes": {"X0": len(X0), "XH": len(XH), "XV": len(XV)},
        "gadget_checks": checks,
        "block_factor_independence": factor_ok,
        "block_pair_checks": pair_checks,
        "block_sizes": [{"name": n, "size": len(A) * len(C)} for n, A, C in blocks],
        "M_formula": "(367-5)^2 + 5*367 + 367*5 = 131044 + 3670 = 134714",
        "comparison": {
            "seed_M_134705": M - 134705,
            "canonical_PS_M_134753": M - 134753,
            "baseline_threshold_135093": M - 135093,
            "beats_baseline": bool(lhs > rhs),
            "lhs_M_times_10_pow_160": str(lhs),
            "rhs_baseline_num_pow_10": str(rhs),
        },
        "materialization_seconds": round(time.time() - t0, 2),
    }
    (AGENT_DIR / "best_witness_info.json").write_text(json.dumps(info, indent=1) + "\n")
    print("wrote", wpath.name, "sha256", sha, "M", M, "beats_baseline", lhs > rhs)


if __name__ == "__main__":
    main()

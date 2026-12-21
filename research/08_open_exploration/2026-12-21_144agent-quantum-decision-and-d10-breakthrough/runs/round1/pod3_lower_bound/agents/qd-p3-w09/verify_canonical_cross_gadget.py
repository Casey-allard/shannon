#!/usr/bin/env python3
"""Part (b)/(d) reference verification: the canonical Polak-Schrijver d=5 code
I5 with its strengthened auxiliary X5 (decoded in the READ-ONLY prior campaign
by lq-p3-w09 from public Lean data) forms a cross-code Gao gadget of profile
(367,8,367,322,26,19), giving d=10 M = 359^2 + 2*8*367 = 134753.

All conditions are rechecked here from the raw read-only prior coordinates with
exact integer set arithmetic (no floats).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_canonical_cross_gadget.py
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
PRIOR_ROOT = CAMPAIGN_ROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
BASE_DATA = PRIOR_ROOT / "runs/round1/pod3_blowup/agents/lq-p3-w09/base_data.json"
D = 5
OFFS5 = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=D)]


def Nset(ps):
    out = set()
    for p in ps:
        for e in OFFS5:
            out.add(tuple((int(p[k]) + e[k]) % 7 for k in range(D)))
    return out


def is_independent(ps):
    S = {tuple(int(x) for x in p) for p in ps}
    assert len(S) == len(ps)
    for p in S:
        for e in OFFS5:
            if e == (0, 0, 0, 0, 0):
                continue
            q = tuple((p[k] + e[k]) % 7 for k in range(D))
            if q in S:
                return False
    return True


def main():
    bd = json.loads(BASE_DATA.read_text())
    I = [tuple(int(x) for x in p) for p in bd["canonical_PS_I5"]]
    X = [tuple(int(x) for x in p) for p in bd["X5"]]
    PH = [tuple(int(x) for x in p) for p in bd["PH5"]]
    PV = [tuple(int(x) for x in p) for p in bd["PV5"]]
    pairs = [(tuple(int(x) for x in d["center"]), tuple(int(x) for x in d["private_neighbor"]))
             for d in bd["private_pairs"]]
    assert len(I) == len(set(I)) == 367
    assert len(X) == len(set(X)) == 367
    assert len(PH) == len(PV) == 8
    assert len(pairs) == 8
    # private pair condition
    for r, q in pairs:
        assert r in set(I) and q not in set(I)
        assert Nset([q]) & set(I) == {r}, (r, q)
    # complementary transversals
    allR = {r for r, q in pairs}
    allQ = {q for r, q in pairs}
    assert set(PH) | set(PV) == allR | allQ
    assert set(PH).isdisjoint(set(PV))
    for r, q in pairs:
        assert (r in PH) != (r in PV)
        assert (q in PH) != (q in PV)
    checks = {
        "I_independent": is_independent(I),
        "X_independent": is_independent(X),
        "PH_independent": is_independent(PH),
        "PV_independent": is_independent(PV),
        "private_pairs_exact": True,
        "complementary_transversals": True,
    }
    nph = Nset(PH)
    npv = Nset(PV)
    Z = nph & npv
    Xset = set(X)
    checks["X_disjoint_from_Z"] = Xset.isdisjoint(Z)
    assert all(checks.values()), checks
    X0 = Xset - nph - npv
    XH = Xset & nph
    XV = Xset & npv
    assert len(X0) + len(XH) + len(XV) == 367
    # compare with recorded partition
    assert X0 == {tuple(p) for p in bd["X05"]}
    assert XH == {tuple(p) for p in bd["XH5"]}
    assert XV == {tuple(p) for p in bd["XV5"]}
    t = 8
    profile = [367, t, 367, len(X0), len(XH), len(XV)]
    assert profile == [367, 8, 367, 322, 26, 19]
    M = (367 - t) ** 2 + t * 367 + 367 * t
    assert M == 134753
    M_baseline_threshold = 135093
    out = {
        "checks": checks,
        "profile": profile,
        "LHS_367_minus_t_sq": (367 - t) ** 2,
        "t_s_plus_s_t": t * 367 + 367 * t,
        "M_d10": M,
        "exceeds_seed_134705": M > 134705,
        "exceeds_by": M - 134705,
        "baseline_threshold_d10": M_baseline_threshold,
        "beats_baseline_threshold": M >= M_baseline_threshold,
        "shortfall_to_baseline": M_baseline_threshold - M,
        "source_files_read_only": [str(BASE_DATA)],
    }
    (AGENT_DIR / "canonical_cross_gadget_verification.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()

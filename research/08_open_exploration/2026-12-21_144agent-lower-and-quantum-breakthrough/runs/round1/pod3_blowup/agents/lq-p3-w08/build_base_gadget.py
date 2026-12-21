#!/usr/bin/env python3
"""Assemble the explicit seven-family BPZ base representation in C_7^{\\boxtimes 5}.

Data provenance
---------------
The raw coordinate data are the public repository artifact

  research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json

(public repository source outside the 2026-12-21 campaign, allowed by the Pod-3
protocol).  The artifact stores sets of Z_7^5 words as little-endian base-7
integers.  We decode them and derive/verify the seven BPZ families using the
correspondence of Table 2 of Tandon arXiv:2608.30273v1:

  F_B = B = I \\ R,  F_N = X^0,  F_A = X^V,  F_D = X^H,
  F_O = R,          F_H = P^H,  F_V = P^V.

The seed file seeds/d5_M367.txt is also parsed and checked.  It is a different
367-word code from the baseR5 artifact: under the exact private-pair definition
it has only 7 private-pair candidates (not 8), so it alone does not supply the
paper's base gadget.  The baseR5 artifact supplies an explicit independent
I of size 367 with 8 endpoint-disjoint private pairs and the paper's profile
w = (359, 322, 19, 26, 8, 8, 8); every property is re-verified from raw
coordinates by verify_base_gadget.py.

Output: base_gadget.json
"""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[7]
BASE_SRC = (REPO / "research/01_spectral_and_upper_atlas/c7_frontier_v2/"
            "stage5/track1b_q3/baseR5_data.json")
SEED5 = HERE.parents[4] / "seeds" / "d5_M367.txt"
LABELS = ["B", "N", "A", "D", "O", "H", "V"]


def dec5(idx):
    out = []
    for x in idx:
        v = []
        for _ in range(5):
            v.append(x % 7)
            x //= 7
        out.append(v)
    return out


def confusable(a, b):
    """u ~= v iff u=v or adjacent in every coordinate (closed C7 distance <= 1)."""
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


def load_seed(path):
    s = set()
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            s.add(tuple(int(t) for t in line.split()))
    return s


def sha256_file(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        h.update(f.read())
    return h.hexdigest()


def main():
    with BASE_SRC.open() as f:
        raw = json.load(f)
    sets = {k: set(map(tuple, dec5(v))) for k, v in raw.items()}

    families = {
        "B": sets["tB5"],
        "N": sets["tX05"],
        "A": sets["tXV5"],
        "D": sets["tXH5"],
        "O": sets["tS5"],
        "H": sets["tPH5"],
        "V": sets["tPV5"],
    }
    I = sets["I_tandon"]
    X = sets["X_tandon"]
    R = sets["tS5"]
    PH = sets["tPH5"]
    PV = sets["tPV5"]

    # Derive the 8 private pairs from R and the transversals.
    pairs = []
    for r in sorted(R):
        cands = [q for q in (PH | PV) if q not in I and confusable(r, q)]
        assert len(cands) == 1, (r, cands)
        q = cands[0]
        nb = [x for x in I if confusable(x, q)]
        assert nb == [r], (r, q, nb)
        pairs.append({
            "r": list(r), "q": list(q),
            "r_in_PH": r in PH, "r_in_PV": r in PV,
            "q_in_PH": q in PH, "q_in_PV": q in PV,
        })
    assert len(pairs) == 8
    for p in pairs:
        assert (p["r_in_PH"] + p["r_in_PV"]) == 1
        assert (p["q_in_PH"] + p["q_in_PV"]) == 1
        assert p["r_in_PH"] != p["q_in_PH"]

    # Seed-file private-pair audit.
    seed = load_seed(SEED5)
    offsets = [(a, b, c, d, e) for a in (0, 1, 6) for b in (0, 1, 6)
               for c in (0, 1, 6) for d in (0, 1, 6) for e in (0, 1, 6)]
    cnt = defaultdict(list)
    for p in sorted(seed):
        for o in offsets:
            q = tuple((p[j] + o[j]) % 7 for j in range(5))
            if q == p or q in seed:
                continue
            cnt[q].append(p)
    priv_seed = [(q, v[0]) for q, v in cnt.items() if len(v) == 1]
    seed_independent = not any(
        a != b and confusable(a, b)
        for i, a in enumerate(sorted(seed)) for b in sorted(seed)[i + 1:])

    fam_out = {lab: [list(p) for p in sorted(families[lab])] for lab in LABELS}
    payload = {
        "gadget_id": "lq-p3-w08-bpz-base-d5-v1",
        "kind": "bpz_seven_family_base",
        "graph": "C7^{\\boxtimes 5}",
        "dimension": 5,
        "labels": LABELS,
        "families": fam_out,
        "cardinality_vector": {lab: len(families[lab]) for lab in LABELS},
        "cardinality_tuple_BNADOHV": [len(families[lab]) for lab in LABELS],
        "sigma_cardinality_tuple": [len(families[lab]) for lab in
                                    ["B", "N", "D", "A", "O", "V", "H"]],
        "paper_conversion": {
            "gao_profile_pi_a_t_s_o_h_v": [367, 8, 367, 322, 26, 19],
            "w_BNADOHV": [359, 322, 19, 26, 8, 8, 8],
            "sigma_w_BNADOHV": [359, 322, 26, 19, 8, 8, 8],
        },
        "private_pairs": pairs,
        "transversals": {"P_H": [list(p) for p in sorted(PH)],
                         "P_V": [list(p) for p in sorted(PV)]},
        "auxiliary": {
            "X0_F_N": [list(p) for p in sorted(sets["tX05"])],
            "XH_F_D": [list(p) for p in sorted(sets["tXH5"])],
            "XV_F_A": [list(p) for p in sorted(sets["tXV5"])],
        },
        "gao_gadget_sets": {
            "I_B_union_O": [list(p) for p in sorted(I)],
            "X_N_union_A_union_D": [list(p) for p in sorted(X)],
        },
        "provenance": {
            "source_file_relative": str(BASE_SRC.relative_to(REPO)),
            "source_file_sha256": sha256_file(BASE_SRC),
            "encoding": "little-endian base-7 integers, coordinate j = digit j mod 7",
            "source_sets_used": ["tB5", "tS5", "tPH5", "tPV5", "tX05",
                                 "tXH5", "tXV5", "I_tandon", "X_tandon"],
            "note": ("Public repository source outside the 2026-12-21 campaign; "
                     "verified from raw coordinates by verify_base_gadget.py."),
        },
        "seed_d5_audit": {
            "seed_file_relative": str(SEED5.relative_to(REPO)),
            "seed_file_sha256": sha256_file(SEED5),
            "size": len(seed),
            "independent": seed_independent,
            "private_pair_candidate_count": len(priv_seed),
            "candidate_pairs_rq": [[list(r), list(q)] for q, r in
                                   sorted(priv_seed, key=lambda t: (t[1], t[0]))],
            "note": ("The campaign seed d5_M367.txt is not the BPZ base code: "
                     "it admits only 7 private-pair candidates in B7^5, whereas "
                     "the paper base needs 8.  We therefore use the explicit "
                     "public-repo seven-family base above, verified independently."),
        },
    }
    out = HERE / "base_gadget.json"
    with out.open("w") as f:
        json.dump(payload, f, indent=1)
        f.write("\n")
    print("wrote", out)
    print("cardinality B,N,A,D,O,H,V =", payload["cardinality_tuple_BNADOHV"])
    print("private pairs =", len(pairs), "seed private-pair candidates =", len(priv_seed))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""coset_claim_verify.py -- independent exact verification of the first-layer
coset structure claim for the d=10 M=134753 canonical-PS witness.

Decomposition: Z7^10 = Z7^5 (first-layer prefix c = x[0:5]) x Z7^5 (inner y = x[5:10]).
Fiber F_c = {y : (c,y) in W}.  All sets are exact integer/Boolean arrays over the
16807 inner words; no floats and no 2-D packed-mask indexing is used (so the
Round-1 `forbidden[W-1] &= mask_last` row/column bug cannot occur here).

Definitions (matching the Round-1 pod lead / w06 convention):
  N[F] = F + {-1,0,1}^5  (closed cyclic neighbourhood in C7^5)
  allowed(c) = Z7^5 \\ union_{c' in N(c), c' != c, c' occupied} N[F_c']   (neighbours only)
  addable(c) = Z7^5 \\ union_{c' in N(c), c' occupied} N[F_c']            (incl. own fiber)
A witness is maximal iff sum_c |addable(c)| = 0.

Claim checked: for the canonical-PS d10 M=134753 witness, the 32 cosets with
fiber size 367 have allowed(c) = 16807 (empty blocked set from neighbours).
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import z7_exact as zx  # noqa: E402

POW7_5 = 7 ** np.arange(5, dtype=np.int64)


def encode5(digits):
    return int((np.asarray(digits, dtype=np.int64) * POW7_5).sum())


def closed_neighbourhood_int(inner_codes):
    """Exact N[F] as a Python int bitset over the 16807 inner words (C-order cube)."""
    arr = np.zeros((7, 7, 7, 7, 7), dtype=bool)
    if inner_codes:
        flat = arr.reshape(-1)
        flat[np.asarray(inner_codes, dtype=np.int64)] = True
    for axis in range(5):
        arr = arr | np.roll(arr, 1, axis=axis) | np.roll(arr, -1, axis=axis)
    packed = np.packbits(arr.reshape(-1), bitorder="little")
    return int.from_bytes(packed.tobytes(), "little")


def analyse(witness_path, label=None, save_json=None):
    raw = Path(witness_path).read_bytes()
    raw_sha = zx.sha256_file(witness_path)
    obj = json.loads(raw.decode("utf-8"))
    pts = obj["points"]
    d = obj["d"]
    assert d == 10
    M = len(pts)
    arr = np.asarray(pts, dtype=np.int64)
    prefix = (arr[:, :5] * POW7_5[None, :]).sum(axis=1)
    inner = (arr[:, 5:] * POW7_5[None, :]).sum(axis=1)
    fibers = {}
    for c, y in zip(prefix.tolist(), inner.tolist()):
        fibers.setdefault(int(c), []).append(int(y))
    occ = sorted(fibers)
    hist = {}
    for c in occ:
        hist[len(fibers[c])] = hist.get(len(fibers[c]), 0) + 1

    # exact closed neighbourhood bitset (16807 bits) for every occupied coset
    Nmask = {}
    t0 = time.time()
    for c in occ:
        Nmask[c] = closed_neighbourhood_int(fibers[c])
    t_nb = time.time() - t0
    full = (1 << 16807) - 1

    # precompute prefix digits for occupied cosets
    digits = {c: np.array([(c // (7 ** t)) % 7 for t in range(5)], dtype=np.int64) for c in occ}
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    occ_set = set(occ)

    allowed = {}
    allowed_hist = {}
    allowed_by_fiber = {}
    for c in occ:
        nb = ((digits[c][None, :] + offs) % 7)
        nb_codes = (nb * POW7_5[None, :]).sum(axis=1)
        blocked = 0
        for c2 in nb_codes.tolist():
            if c2 == c or c2 not in occ_set:
                continue
            blocked |= Nmask[c2]
        a = 16807 - blocked.bit_count()
        allowed[c] = a
        allowed_hist[a] = allowed_hist.get(a, 0) + 1
        fs = len(fibers[c])
        e = allowed_by_fiber.setdefault(str(fs), {"count": 0, "min": 10 ** 9, "max": -1, "values": {}})
        e["count"] += 1
        e["min"] = min(e["min"], a)
        e["max"] = max(e["max"], a)
        e["values"][str(a)] = e["values"].get(str(a), 0) + 1

    # maximality: accumulate closed neighbourhoods over *all* 16807 cosets
    accum = [0] * 16807
    for c in occ:
        m = Nmask[c]
        nb = ((digits[c][None, :] + offs) % 7)
        nb_codes = (nb * POW7_5[None, :]).sum(axis=1)
        for c2 in nb_codes.tolist():
            accum[c2] |= m
    # per-coset addable counts (16807 - popcount(accum[c])); zero-length allowed for empty accum -> 16807 addable (impossible here)
    addable_total = 0
    addable_nonzero_cosets = 0
    for c in range(16807):
        a = 16807 - accum[c].bit_count()
        if a:
            addable_nonzero_cosets += 1
        addable_total += a

    size367 = [c for c in occ if len(fibers[c]) == 367]
    allowed367 = sorted({allowed[c] for c in size367})
    size367_all_16807 = all(allowed[c] == 16807 for c in size367)
    # explicit check of the Round-1 corrected column-mask fact: mask_last bits of
    # a full 16807-bit row.  In the corrected code `forbidden[:, W-1] &= mask_last`
    # applies to every coset row; here we simply record that for a full row all
    # 16807 bits are set and mask_last is the low (16807 % 64)=7 bits of word 262.
    W = (16807 + 63) // 64
    mask_last = (1 << (16807 - 64 * (W - 1))) - 1
    res = {
        "label": label or Path(witness_path).stem,
        "witness_path": str(witness_path),
        "witness_id": obj.get("witness_id"),
        "d": d, "M": M,
        "raw_sha256": raw_sha,
        "canonical_points_sha256": zx.canonical_sha256(pts, d),
        "occupied_first_layer_cosets": len(occ),
        "fiber_size_histogram": {str(k): v for k, v in sorted(hist.items())},
        "sum_fiber_sizes": int(sum(hist[k] * k for k in hist)),
        "allowed_histogram_neighbours_only": {str(k): v for k, v in sorted(allowed_hist.items())},
        "allowed_by_fiber_size": allowed_by_fiber,
        "claim_32_size367_cosets": {
            "n_size367_cosets": len(size367),
            "allowed_values": allowed367,
            "all_allowed_eq_16807": bool(size367_all_16807),
            "coset_ids": size367,
        },
        "total_single_point_addable": addable_total,
        "n_cosets_with_addable_points": addable_nonzero_cosets,
        "maximal": bool(addable_total == 0),
        "mask_layout_note": {"words_per_row": W, "last_word_valid_bits": int(mask_last.bit_length()),
                             "corrected_slice": "forbidden[:, W-1] &= mask_last",
                             "round1_bug_was": "forbidden[W-1] &= mask_last indexed row 262"},
        "timings_s": {"neighbourhood_bitsets": round(t_nb, 3)},
    }
    if save_json:
        Path(save_json).write_text(json.dumps(res, indent=1))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("witness", nargs="+")
    ap.add_argument("--json-out-dir", default=None)
    args = ap.parse_args()
    out = []
    for w in args.witness:
        r = analyse(w)
        out.append(r)
        print(json.dumps({k: r[k] for k in ("label", "d", "M", "raw_sha256", "occupied_first_layer_cosets",
                                            "fiber_size_histogram", "allowed_histogram_neighbours_only",
                                            "claim_32_size367_cosets", "total_single_point_addable", "maximal")},
                         indent=1))
        if args.json_out_dir:
            Path(args.json_out_dir).mkdir(parents=True, exist_ok=True)
            (Path(args.json_out_dir) / (r["label"] + ".json")).write_text(json.dumps(r, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())

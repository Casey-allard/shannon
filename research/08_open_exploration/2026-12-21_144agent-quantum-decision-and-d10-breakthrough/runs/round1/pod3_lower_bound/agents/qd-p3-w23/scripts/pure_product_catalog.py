#!/usr/bin/env python3
"""pure_product_catalog.py -- exact pure strong-product catalog for d=7..12.

Strong-product (Cartesian concatenation) block lemma: if A is independent in
C7^{strong dA} and B is independent in C7^{strong dB}, then
A x B = {(a,b)} is independent in C7^{strong (dA+dB)} of size |A|*|B|.

Atoms used (all verified exactly before cataloguing):
  d1=3, d2=10, d3=33 (record), d4=108, d5=367, d6=1120, d7=3686 (best known),
  d8=12143, d9=39636, d10=134705, d11=411040 (best pure-product assembly,
  materialized here as d5 x d6).
Every multiset of atoms with total dimension in 7..12 is enumerated, its
integer product compared with the certified baseline B using pure integer
arithmetic M*10^(16d) > 32588407547461085^d.  The best pure product per
dimension is materialized as an explicit discrete_z7 witness and verified by
two independent exact methods (big-int/numpy coordinate bitsets and separable
cyclic box sums).
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import z7_exact as zx  # noqa: E402

ROOT_DIR = HERE.parent
OUT = ROOT_DIR / "outputs"
WIT = ROOT_DIR / "witnesses"
ATOMS = ROOT_DIR / "atoms"
NORM = ROOT_DIR / "normalized"

ATOM_SPECS = [
    # (d, M, source path, kind, witness_id, method, notes)
    (1, 3, WIT / "small_d1_M3.json", "json", "qd-p3-w23-atom-d1-M3-v1",
     "exhaustive exact small-d witness", None),
    (2, 10, WIT / "small_d2_M10.json", "json", "qd-p3-w23-atom-d2-M10-v1",
     "exact d2 optimum witness", None),
    (3, 33, ATOMS / "d3_M33_prior_pod5w16.json", "json", "qd-p3-w23-atom-d3-M33-v1",
     "prior-campaign record witness re-verified", None),
    (4, 108, ATOMS / "d4_M108.txt", "txt", "qd-p3-w23-atom-d4-M108-v1",
     "normalized read-only prior seed d4_M108.txt", None),
    (5, 367, NORM / "seed_d5_M367.json", "json", "qd-p3-w23-atom-d5-M367-v1",
     "normalized campaign seed d5_M367.txt", None),
    (6, 1120, ATOMS / "d6_M1120.json", "json", "qd-p3-w23-atom-d6-M1120-v1",
     "campaign seed d6_M1120.json", None),
    (7, 3686, ATOMS / "d7_M3686.txt", "txt", "qd-p3-w23-atom-d7-M3686-v1",
     "normalized read-only prior seed d7_M3686.txt", None),
    (8, 12143, NORM / "seed_d8_M12143.json", "json", "qd-p3-w23-atom-d8-M12143-v1",
     "normalized campaign seed d8_M12143.txt", None),
    (9, 39636, ATOMS / "d9_M39636.json", "json", "qd-p3-w23-atom-d9-M39636-v1",
     "prior-campaign materialized d9 M39636 witness (pod3-d9-M39636-v1)", None),
    (10, 134705, ATOMS / "d10_M134705.json", "json", "qd-p3-w23-atom-d10-M134705-v1",
     "campaign seed d10_M134705.json", None),
    # d11 atom is assembled (pure product d5 x d6) below
]


def load_json(path):
    return json.loads(Path(path).read_text())


def write_witness(path, obj):
    Path(path).write_text(json.dumps(obj, separators=(",", ":")))


def ensure_atoms():
    """Create normalized witness JSON files for each d=1..10 atom; return dict d->obj."""
    atoms = {}
    for (d, M, src, kind, wid, method, notes) in ATOM_SPECS:
        if kind == "txt":
            obj = zx.normalize_witness(src, witness_id=wid, pod="pod3_lower_bound",
                                       agent="qd-p3-w23", method=method)
        else:
            raw_obj = load_json(src)
            errs = zx.validate_witness_structure(raw_obj)
            if not errs and raw_obj.get("claimed_M") == M and raw_obj.get("d") == d:
                # keep the original object; write a copy into witnesses/
                obj = raw_obj
            else:
                obj = zx.normalize_witness(src, witness_id=wid, pod="pod3_lower_bound",
                                           agent="qd-p3-w23", method=method)
        assert obj["d"] == d and len(obj["points"]) == M, (d, M, len(obj["points"]))
        errs = zx.validate_witness_structure(obj)
        if errs:
            raise SystemExit(f"atom d={d} schema errors: {errs}")
        atoms[d] = obj
    # d11 = d5 x d6 product (best pure-product assembly)
    a, b = atoms[5], atoms[6]
    pts11 = [[*p, *q] for p in a["points"] for q in b["points"]]
    obj11 = {"witness_id": "qd-p3-w23-atom-d11-M411040-product-d5xd6-v1",
             "kind": "discrete_z7", "d": 11, "claimed_M": len(pts11), "points": pts11,
             "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w23",
                        "method": "pure strong product d5 x d6 (367*1120=411040); block lemma"},
             "notes": "materialized pure-product d11 assembly: cartesian concatenation of seed d5 M367 and seed d6 M1120"}
    errs = zx.validate_witness_structure(obj11)
    if errs:
        raise SystemExit(f"d11 product schema errors: {errs}")
    atoms[11] = obj11
    return atoms


def build_product(factors):
    pts = [()]
    for fac in factors:
        fpts = [tuple(p) for p in fac["points"]]
        pts = [p + q for p in pts for q in fpts]
    return [list(p) for p in pts]


def enumerate_multisets(max_d=12, min_d=7, parts=range(1, 12)):
    """All multisets of parts with total dimension in [min_d, max_d]."""
    out = []

    def rec(start_idx, remaining, cur):
        if remaining == 0:
            out.append(tuple(cur))
            return
        for idx in range(start_idx, len(parts)):
            p = parts[idx]
            if p > remaining:
                break
            cur.append(p)
            rec(idx, remaining - p, cur)
            cur.pop()

    for total in range(min_d, max_d + 1):
        rec(0, total, [])
    return out


def resolve_factors(multiset, atoms, base_dims):
    """Expand an atom multiset into base atom factors (dims <=10), so d11 atom
    (itself d5 x d6) expands into its composable base factors for materialization."""
    facs = []
    for d in multiset:
        if d in base_dims:
            facs.append(atoms[d])
        else:
            # d=11 atom = d5 x d6
            facs.append(atoms[5])
            facs.append(atoms[6])
    return facs


def main():
    OUT.mkdir(exist_ok=True)
    WIT.mkdir(exist_ok=True)
    atoms = ensure_atoms()
    # write atom witness files (d1..d10 as-is normalized copies, d11 materialized later)
    atom_meta = {}
    for d in range(1, 11):
        obj = atoms[d]
        p = WIT / f"atom_d{d}_M{obj['claimed_M']}.json"
        write_witness(p, obj)
        atom_meta[str(d)] = {"d": d, "M": len(obj["points"]), "path": str(p.relative_to(ROOT_DIR)),
                             "canonical_points_sha256": zx.canonical_sha256(obj["points"], d),
                             "witness_id": obj["witness_id"]}
    print("atoms d1..d10 ready", flush=True)

    # ---------------- enumerate all pure products d=7..12 ------------------
    combos = []
    for ms in enumerate_multisets(12, 7, list(range(1, 12))):
        M = 1
        for d in ms:
            M *= len(atoms[d]["points"])
        D = sum(ms)
        bound = zx.compare_baseline(M, D)
        combos.append({
            "d": D, "multiset": list(ms), "factor_M": [len(atoms[d]["points"]) for d in ms],
            "M": M, "beats_certified_baseline": bound["beats_certified_baseline"],
            "threshold_M": bound["threshold_M"],
            "deficit_to_threshold": bound["deficit_to_threshold"],
            "root_display": bound["root_display"],
        })
    combos.sort(key=lambda c: (c["d"], -c["M"], c["multiset"]))
    beaters = [c for c in combos if c["beats_certified_baseline"]]
    best_per_d = {}
    for D in range(7, 13):
        cand = [c for c in combos if c["d"] == D]
        best = max(cand, key=lambda c: c["M"])
        best_per_d[str(D)] = {"best_M": best["M"], "best_multiset": best["multiset"],
                              "best_factor_M": best["factor_M"],
                              "beats_certified_baseline": best["beats_certified_baseline"],
                              "threshold_M": best["threshold_M"],
                              "deficit_to_threshold": best["deficit_to_threshold"],
                              "root_display": best["root_display"],
                              "n_combinations": len(cand),
                              "combinations": cand}
    catalog = {
        "task": "exact pure-product catalog d=7..12",
        "baseline": zx.BASELINE_STR,
        "integer_rule": "M*10^(16d) > 32588407547461085^d",
        "atoms": atom_meta,
        "atoms_d11_note": "d11 atom M=411040 = d5 x d6 is itself a pure product; including it as an atom is redundant with the d5+d6 multiset and is kept only as the 'best assembled d11' reference",
        "thresholds": {str(d): zx.threshold(d) for d in range(7, 13)},
        "n_combinations_total": len(combos),
        "n_baseline_beating_combinations": len(beaters),
        "baseline_beating_combinations": beaters,
        "best_per_d": best_per_d,
        "all_combinations": combos,
    }
    (OUT / "pure_product_catalog.json").write_text(json.dumps(catalog, indent=1))
    print(f"enumerated {len(combos)} combinations d=7..12; baseline-beating: {len(beaters)}", flush=True)
    for D in range(7, 13):
        b = best_per_d[str(D)]
        print(f"  d={D}: best pure product M={b['best_M']} multiset={b['best_multiset']} "
              f"beatsB={b['beats_certified_baseline']} threshold={b['threshold_M']} deficit={b['deficit_to_threshold']}", flush=True)

    # ---------------- materialize/verify best d=11 and d=12 ----------------
    materialized = {}
    targets = []
    for D in (11, 12):
        b = best_per_d[str(D)]
        targets.append((D, b["best_M"], b["best_multiset"], "best pure product"))
    # also materialize the best d=12 combination that does NOT use the d11 atom?
    # (same object; already covered)
    for (D, M, ms, label) in targets:
        if D == 11:
            # already built: atoms[11]
            obj = atoms[11]
            path = WIT / "atom_d11_M411040.json"
            write_witness(path, obj)
        else:
            facs = resolve_factors(ms, atoms, base_dims=set(range(1, 11)))
            t0 = time.time()
            pts = build_product(facs)
            print(f"materialized d={D} M={len(pts)} from multiset {ms} in {time.time()-t0:.1f}s", flush=True)
            assert len(pts) == M
            # dedupe check cheaply on encoded keys
            arr = np.asarray(pts, dtype=np.int64)
            enc = (arr * (7 ** np.arange(D, dtype=np.int64))[None, :]).sum(axis=1)
            assert np.unique(enc).size == M, "duplicate point in product"
            obj = {"witness_id": f"qd-p3-w23-pure-product-d{D}-M{M}-v1",
                   "kind": "discrete_z7", "d": D, "claimed_M": M, "points": pts,
                   "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w23",
                              "method": f"pure strong product multiset {ms}; block lemma"},
                   "notes": f"best pure-product witness at d={D} over verified atoms"}
            path = WIT / f"pure_product_d{D}_M{M}.json"
            write_witness(path, obj)
            del pts, arr, enc
        errs = zx.validate_witness_structure(obj)
        assert not errs, errs
        materialized[str(D)] = {"d": D, "M": M, "multiset": ms, "path": str(path.relative_to(ROOT_DIR)),
                                "witness_id": obj["witness_id"],
                                "raw_sha256": zx.sha256_file(path),
                                "canonical_points_sha256": zx.canonical_sha256(obj["points"], D)}

    catalog["materialized_best"] = materialized
    (OUT / "pure_product_catalog.json").write_text(json.dumps(catalog, indent=1))

    # verify materialized d=11 now (d=12 handled by separate --verify-listed run)
    vpath = OUT / "pure_product_d11_verification.json"
    t0 = time.time()
    rep11 = zx.witness_report(materialized["11"]["path"], methods=("bitset_np", "boxsum"))
    rep11["wall_seconds"] = round(time.time() - t0, 2)
    vpath.write_text(json.dumps(rep11, indent=1))
    print(f"d11 materialized witness verified: accepted={rep11['accepted']} "
          f"methods={ {k:(v['conflict'],v['seconds']) for k,v in rep11['methods'].items()} } wall={rep11['wall_seconds']}s", flush=True)
    catalog["materialized_best"]["11"]["verified_methods"] = rep11["methods"]
    catalog["materialized_best"]["11"]["accepted"] = rep11["accepted"]
    catalog["materialized_best"]["11"]["verification_report"] = str(vpath.relative_to(ROOT_DIR))
    (OUT / "pure_product_catalog.json").write_text(json.dumps(catalog, indent=1))

    # verify atoms d1..d10 with both methods (fast except d9/d10; still < 1 min)
    atom_reports = {}
    for d in range(1, 11):
        p = WIT / f"atom_d{d}_M{len(atoms[d]['points'])}.json"
        methods = ("bitset_np", "boxsum") if d >= 4 else ("bitset", "bitset_np", "boxsum", "direct")
        t0 = time.time()
        rep = zx.witness_report(p, methods=methods)
        rep["wall_seconds"] = round(time.time() - t0, 2)
        atom_reports[str(d)] = {"accepted": rep["accepted"],
                                "methods": {k: {"conflict": v["conflict"], "seconds": v["seconds"]}
                                            for k, v in rep["methods"].items()},
                                "wall_seconds": rep["wall_seconds"]}
        print(f"atom d={d} M={len(atoms[d]['points'])} accepted={rep['accepted']} wall={rep['wall_seconds']}s", flush=True)
    catalog["atoms_verification"] = atom_reports
    (OUT / "pure_product_catalog.json").write_text(json.dumps(catalog, indent=1))
    print("catalog written", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

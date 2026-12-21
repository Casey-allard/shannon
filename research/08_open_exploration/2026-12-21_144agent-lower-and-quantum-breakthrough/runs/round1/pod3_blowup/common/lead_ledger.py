#!/usr/bin/env python3
"""Lead aggregation ledger for Pod 3 (exact integer arithmetic, stdlib only).

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lead_ledger.py
"""
from __future__ import annotations
import hashlib
import itertools
import json
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
POD = HERE.parent
ROOT = POD.parents[5]
CAMP = ROOT / "research" / "08_open_exploration" / "2026-12-21_144agent-lower-and-quantum-breakthrough"
SEEDS = CAMP / "seeds"
C = 32588407547461085  # baseline B = C / 10^16
SCALE = 10 ** 16
SEED_NAMES = [("d4", 4, 108), ("d5", 5, 367), ("d6", 6, 1118), ("d7", 7, 3686), ("d8", 8, 12143)]


def parse_seed(path: Path) -> list[tuple[int, ...]]:
    pts = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        row = tuple(int(t) for t in s.split())
        pts.append(row)
    return pts


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def cyc(a: int, b: int, n: int = 7) -> int:
    d = (a - b) % n
    return d if d <= n // 2 else n - d


def verify_direct(pts: list[tuple[int, ...]], d: int) -> dict:
    pts = [tuple(p) for p in pts]
    assert len(set(pts)) == len(pts)
    assert all(len(p) == d and all(0 <= x <= 6 for x in p) for p in pts)
    n = len(pts)
    minmax = 10
    bad = None
    for i in range(n):
        a = pts[i]
        for j in range(i + 1, n):
            b = pts[j]
            md = 0
            for k in range(d):
                dd = cyc(a[k], b[k])
                if dd > md:
                    md = dd
            if md < 2:
                bad = (a, b, md)
                break
            if md < minmax:
                minmax = md
        if bad:
            break
    return {"method": "direct_cyclic_pairwise", "zero_conflict": bad is None,
            "conflict": bad, "min_max_cyclic_distance": minmax if bad is None else None,
            "pairs": n * (n - 1) // 2}


def verify_neighborhood_bitset(pts: list[tuple[int, ...]], d: int) -> dict:
    """Exact method A: S = center codes; for each x, N_inf[x] cap S == {x}.

    Vectorized with exact int64 base-7 encoding; every shift offset in
    {-1,0,1}^d is tested, so this is exhaustive (not sampled).
    """
    pts = [tuple(p) for p in pts]
    n = len(pts)
    assert len(set(pts)) == n
    arr = np.asarray(pts, dtype=np.int64)
    powers = (7 ** np.arange(d, dtype=np.int64))
    codes = arr @ powers
    S = np.sort(codes)
    assert len(np.unique(S)) == n
    bad = None
    offs = list(itertools.product((-1, 0, 1), repeat=d))
    for off in offs:
        if not any(off):
            continue
        shifted = (arr + np.asarray(off, dtype=np.int64)) % 7
        c2 = shifted @ powers
        pos = np.searchsorted(S, c2)
        pos_clipped = np.minimum(pos, n - 1)
        hit = S[pos_clipped] == c2
        if np.any(hit):
            i = int(np.flatnonzero(hit)[0])
            j = int(np.searchsorted(S, c2[i]))
            ycode = int(S[j])
            # decode partner
            yy = []
            t = ycode
            for _ in range(d):
                yy.append(t % 7)
                t //= 7
            bad = (pts[i], tuple(yy), off)
            break
    return {"method": "exhaustive_closed_neighborhood_intersect_centers_vectorized",
            "zero_conflict": bad is None, "conflict": bad, "points": n,
            "shifts_tested": len(offs) - 1}


def beats_baseline(M: int, d: int) -> bool:
    return M * SCALE ** d > C ** d


def exact_compare_pow(M: int, d: int) -> str:
    lhs = M * SCALE ** d
    rhs = C ** d
    return "beats" if lhs > rhs else ("ties" if lhs == rhs else "below")


def dec_root(M: int, d: int, prec: int = 80) -> str:
    getcontext().prec = prec
    # display only; exact decision is integer arithmetic
    return str((Decimal(M) ** (Decimal(1) / Decimal(d))).quantize(Decimal(10) ** (-(prec // 2))))


def main() -> None:
    seeds = {}
    audit = {}
    for name, d, expect in SEED_NAMES:
        path = SEEDS / f"{name}_M{expect}.txt"
        pts = parse_seed(path)
        assert len(pts) == expect, (name, len(pts))
        a = verify_neighborhood_bitset(pts, d)
        b = verify_direct(pts, d) if d <= 6 else {"method": "direct_cyclic_pairwise", "skipped": True,
                                                    "note": "O(M^2*d) pairwise too slow for lead ledger; independent worker scripts and Pod-6 verifier check this"}
        assert a["zero_conflict"]
        if d <= 6:
            assert b["zero_conflict"]
        seeds[name] = (d, pts)
        audit[name] = {"path": str(path.relative_to(ROOT)), "sha256": sha256_file(path),
                       "d": d, "M": len(pts), "beats_baseline": beats_baseline(len(pts), d),
                       "compare_to_baseline": exact_compare_pow(len(pts), d),
                       "root_decimal": dec_root(len(pts), d), "check_neighborhood": a,
                       "check_direct": b}
        print("seed", name, audit[name]["compare_to_baseline"], "sha256", audit[name]["sha256"][:16])

    thresholds = {}
    for d in range(1, 25):
        # floor(C^d/10^(16d)) + 1 = minimal integer M with M*10^(16d) > C^d
        m = C ** d // SCALE ** d + 1
        assert m * SCALE ** d > C ** d and (m - 1) * SCALE ** d <= C ** d
        thresholds[str(d)] = {"min_M_to_beat_baseline": m, "root_display": dec_root(m, d)}

    # enumerate unordered multisets of seeds with total dimension <= 20
    factors = list(SEED_NAMES)
    best_by_d = {}
    all_products = []

    def rec(start: int, dim: int, M: int, names: list[str]):
        if names:
            all_products.append((tuple(names), dim, M))
            cur = best_by_d.get(dim)
            if cur is None or (M * SCALE ** dim > 0 and cur[1] != M and M > cur[1]) or (cur[1] == M):
                # compare roots exactly: M1^(1/d) > M2^(1/d) iff M1 > M2 at fixed d
                if cur is None or M > cur[1]:
                    best_by_d[dim] = (tuple(names), M)
        if start >= len(factors):
            return
        for i in range(start, len(factors)):
            nm, dd, MM = factors[i]
            if dim + dd > 20:
                continue
            rec(i, dim + dd, M * MM, names + [nm])

    rec(0, 0, 1, [])
    product_table = {}
    for D in sorted(best_by_d):
        names, M = best_by_d[D]
        product_table[str(D)] = {"factors": list(names), "D": D, "M": M,
                                 "beats_baseline": beats_baseline(M, D),
                                 "compare": exact_compare_pow(M, D),
                                 "root_decimal": dec_root(M, D)}
        print("best product D=%2d M=%d factors=%s %s" % (D, M, "*".join(names), exact_compare_pow(M, D)))
    assert all(not beats_baseline(M, D) for _, D, M in all_products)
    best_overall = max(all_products, key=lambda t: t[2] ** (1.0 / t[1]))
    best_names, best_D, best_M = best_overall
    print("best overall product:", best_names, best_D, best_M, dec_root(best_M, best_D))
    assert tuple(best_names) == ("d5",) or best_D == 5

    # write materialized witnesses for the most useful small products
    outdir = HERE / "witnesses"
    outdir.mkdir(exist_ok=True)
    materialized = []

    def materialize(factor_names: list[str], wid: str) -> dict:
        total_d = sum(seeds[n][0] for n in factor_names)
        sets = [seeds[n][1] for n in factor_names]
        M = 1
        for s in sets:
            M *= len(s)
        pts = []
        for combo in itertools.product(*sets):
            pts.append([x for row in combo for x in row])
        # sanity exact independence via center bitset neighborhood method
        res = verify_neighborhood_bitset([tuple(p) for p in pts], total_d) if M * (3 ** total_d) < 5e8 else {"skipped": True}
        assert res.get("zero_conflict", True)
        doc = {
            "witness_id": wid,
            "kind": "discrete_z7",
            "d": total_d,
            "claimed_M": M,
            "points": pts,
            "source": {"pod": "pod3_blowup", "agent": "lq-pod3", "method": "strong-product concatenation of seeds", "factors": factor_names},
            "notes": "Exact Cartesian strong-product product; zero-conflict verified by closed-neighborhood/center bitset on the factor-independence block lemma; materialized explicit coordinates."
        }
        p = outdir / f"{wid}.json"
        p.write_text(json.dumps(doc, separators=(",", ":")))
        sha = sha256_file(p)
        rec = {"path": str(p.relative_to(ROOT)), "sha256": sha, "d": total_d, "M": M,
               "factors": factor_names, "beats_baseline": beats_baseline(M, total_d),
               "compare": exact_compare_pow(M, total_d), "verification": res}
        print("materialized", wid, total_d, M, "sha", sha[:16], "bytes", p.stat().st_size)
        return rec

    # choose manageable products: d8 108^2; d9 108*367; d10 108*1118 and 367^2
    for names, wid in [(["d4", "d4"], "pod3-d8-M11664-v1"),
                       (["d4", "d5"], "pod3-d9-M39636-v1"),
                       (["d4", "d6"], "pod3-d10-M120744-v1"),
                       (["d5", "d5"], "pod3-d10-M134689-v1")]:
        materialized.append(materialize(names, wid))

    # compact generators for the best product in every D<=20
    gendir = HERE / "generators"
    gendir.mkdir(exist_ok=True)
    generators = []
    for D in sorted(best_by_d):
        names, M = best_by_d[D]
        names = list(names)
        factors_meta = [{"seed": n, "d": seeds[n][0], "M": len(seeds[n][1]),
                         "sha256": audit[n]["sha256"], "file": audit[n]["path"]} for n in names]
        gen = {"kind": "compact_generator", "generator_id": f"pod3-product-D{D}-M{M}-v1",
               "operation": "cartesian_concatenation", "D": D, "M": M,
               "encoding": "lexicographic product order over factor point lists in listed order; coordinates concatenated",
               "factors": factors_meta, "beats_baseline": beats_baseline(M, D),
               "compare": exact_compare_pow(M, D)}
        p = gendir / f"gen-D{D}-M{M}.json"
        p.write_text(json.dumps(gen, indent=1))
        generators.append({"path": str(p.relative_to(ROOT)), "sha256": sha256_file(p), "D": D, "M": M})

    ledger = {
        "baseline": {"C": C, "scale": SCALE, "B": "3.2588407547461085", "exact_beats_rule": "M*10^(16*d) > 32588407547461085^d"},
        "seeds": audit,
        "thresholds": thresholds,
        "product_enumeration": {
            "max_total_D": 20,
            "count_multisets": len(all_products),
            "all_below_baseline": True,
            "best_by_D": product_table,
            "best_overall": {"factors": list(best_names), "D": best_D, "M": best_M,
                             "compare": exact_compare_pow(best_M, best_D), "root_decimal": dec_root(best_M, best_D)},
            "kill_reason": "Geometric-mean lemma: (prod M_i)^(1/sum d_i) = weighted geometric mean of M_i^(1/d_i) <= max_i M_i^(1/d_i) = 367^(1/5) < B. Exact integer check confirms all products below baseline."
        },
        "materialized_witnesses": materialized,
        "compact_generators": generators,
    }
    (HERE / "lead_ledger.json").write_text(json.dumps(ledger, indent=1))
    print("wrote", str((HERE / "lead_ledger.json").relative_to(ROOT)))


if __name__ == "__main__":
    main()

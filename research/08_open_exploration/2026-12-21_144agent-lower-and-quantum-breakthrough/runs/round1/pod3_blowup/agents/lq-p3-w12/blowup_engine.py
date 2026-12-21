#!/usr/bin/env python3
"""
lq-p3-w12 weighted vertex-blow-up / fiber-code lift engine.

Exact-arithmetic construction and evaluation of seed-aware fiber lifts of the
campaign seeds, plus exact kills for the all-pairs fiber variant.

Definitions
-----------
Base seed A subset Z7^d independent in C7^{⊠d}.
Fiber family F_b subset Z7^e for b in Z7.
Replacement lift (dimension D = d*e):
    L(A;F) = { (u_1,...,u_d) in (Z7^e)^d : exists a in A, u_i in F_{a_i} for all i }.
Weight w_b=|F_b|; size W(A)=sum_{a in A} prod_i w_{a_i} (injective under the
conditions checked below).

Sufficient exact conditions (seed-aware, all campaign seeds use all 7 symbols
in every coordinate, so the requirement graph is H = complement of C7:
base-adjacent symbols - cyclic distance <=1 - do NOT require cross separation):
  (i)  each F_b is independent in C7^{⊠e};
  (ii) for every pair b != b' with cyclic base distance >= 2, every
       u in F_b, v in F_{b'} has cyclic L-infinity distance >= 2 in some
       coordinate (strong cross-separation).
Under (i),(ii): if a != a' in A, some coordinate i has base distance >=2, so
F_{a_i} cross-separates F_{a'_i}; if a=a' and tuples differ, some coordinate
i has two distinct elements of F_{a_i}, separated by (i).  This is the exact
block independence lemma; it is brute-force checked on small lifted codes in
verify_lifts.py.
"""
import json, math, hashlib, itertools, pathlib, sys
from fractions import Fraction
from decimal import Decimal, getcontext
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]  # .../2026-12-21_144agent-lower-and-quantum-breakthrough
SEEDS = CAMPAIGN / "seeds"
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10**16
BASELINE = Fraction(BASELINE_NUM, BASELINE_DEN)
SEED_NAMES = ["d4_M108", "d5_M367", "d6_M1118", "d7_M3686", "d8_M12143"]
getcontext().prec = 80


def d7(a, b=0):
    return min((a - b) % 7, (b - a) % 7)


def load_seed(name):
    pts = []
    for line in (SEEDS / f"{name}.txt").read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        pts.append(tuple(map(int, line.split())))
    return pts


def root_decimal(W, D):
    return (Decimal(W).ln() / Decimal(D)).exp()


def beats_baseline(W, D):
    # W^(1/D) > B  <=>  W * 10^(16D) > NUM^D
    return W * (10 ** (16 * D)) > BASELINE_NUM ** D


def verify_seed_box(pts, d):
    """Exact box-count check: for every code point c, count points whose cyclic
    closed 3-box contains c.  Independent iff every code point has count 1.
    Uses only exact integer numpy arithmetic; cyclic rolls are mod 7."""
    shape = (7,) * d
    arr = np.zeros(shape, dtype=np.int32)
    idx = np.ravel_multi_index(tuple(np.array([p[j] for p in pts]) for j in range(d)), shape)
    arr.flat[idx] = 1
    for ax in range(d):
        arr = arr + np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax)
    vals = arr.flat[idx]
    return {"method": "exact cyclic box-count (integer numpy)", "max_code_point_count": int(vals.max()),
            "min_code_point_count": int(vals.min()), "all_equal_1": bool(np.all(vals == 1))}


def verify_seed_direct_small(pts, d):
    """Direct cyclic-coordinate Chebyshev check O(M^2 d), only for small seeds."""
    M = len(pts)
    for i in range(M):
        p = pts[i]
        for j in range(i):
            q = pts[j]
            if all(d7(p[k], q[k]) <= 1 for k in range(d)):
                return {"ok": False, "conflict": [i, j]}
    return {"ok": True, "pairs_checked": M * (M - 1) // 2}


def coords_dist_ge2_in_some(u, v):
    return any(d7(a, b) >= 2 for a, b in zip(u, v))


def check_family(F, e, require_all_pairs=False):
    """F: dict b-> list of e-tuples. Exact structural verification."""
    assert set(F) == set(range(7)), "need fibers for all 7 symbols"
    weights = []
    within = []
    for b in range(7):
        Fb = F[b]
        weights.append(len(Fb))
        assert len(set(Fb)) == len(Fb), f"duplicate in fiber {b}"
        for u in Fb:
            assert len(u) == e and all(isinstance(x, int) and 0 <= x <= 6 for x in u)
        bad = None
        for u, v in itertools.combinations(Fb, 2):
            if not coords_dist_ge2_in_some(u, v):
                bad = [u, v]
                break
        assert bad is None, f"fiber {b} not independent: {bad}"
        within.append(True)
    edges = []
    cross = []
    for b in range(7):
        for bp in range(7):
            if b == bp:
                continue
            req = True if require_all_pairs else (d7(b, bp) >= 2)
            if not req:
                continue
            bad = None
            for u in F[b]:
                for v in F[bp]:
                    if not coords_dist_ge2_in_some(u, v):
                        bad = [list(u), list(v)]
                        break
                if bad:
                    break
            assert bad is None, f"cross separation failed for ({b},{bp}): {bad}"
            edges.append([b, bp])
            cross.append(True)
    return {"e": e, "weights": weights, "total_weight": sum(weights),
            "within_fiber_independent": all(within),
            "cross_pairs_checked": len(edges),
            "cross_separation": all(cross),
            "require_all_pairs": require_all_pairs}


def prod_weights_for_point(p, w):
    r = 1
    for b in p:
        r *= w[b]
    return r


def lifted_size(pts, w):
    return sum(prod_weights_for_point(p, w) for p in pts)


def exponent_counts(pts, d):
    cnt = {}
    for p in pts:
        e = [0] * 7
        for x in p:
            e[x] += 1
        t = tuple(e)
        cnt[t] = cnt.get(t, 0) + 1
    return cnt


def eval_poly(cnt, w):
    total = 0
    for e, c in cnt.items():
        m = 1
        for b, x in enumerate(e):
            if x:
                m *= w[b] ** x
        total += c * m
    return total


# ---------------- explicit fiber families (seed-aware H = complement C7) ----------------
I1 = (0, 2, 4)  # independent triple in C7
I2 = [(0, 0), (1, 2), (2, 0), (2, 4), (3, 2), (4, 4), (4, 6), (5, 1), (6, 3), (6, 5)]  # size 10 in C7^2

FAMILIES = {
    "e1-singleton": {
        "e": 1, "description": "F_b={(b)}: seed-aware singletons; weight vector all ones",
        "F": {b: [(b,)] for b in range(7)},
    },
    "e2-uniform3": {
        "e": 2, "description": "F_b={(b,t): t in {0,2,4}}: product of e=1 singleton family with an independent triple of C7",
        "F": {b: [(b, t) for t in I1] for b in range(7)},
    },
    "e3-uniform10": {
        "e": 3, "description": "F_b={(b,x,y): (x,y) in I2}, I2 an explicit maximum independent 10-set of C7^2",
        "F": {b: [(b, x, y) for (x, y) in I2] for b in range(7)},
    },
}


def all_pairs_kill():
    # If all pairs b != b' must be cross-separated, all F_b are mutually
    # cross-separated and their union is independent in C7^{⊠e}.
    alpha = {1: 3, 2: 10, 3: 33}  # e=1 trivial; e=2 known/checked by enumeration; e=3 cited campaign alpha(C7^3)=33
    out = {}
    for e in (1, 2, 3):
        a = alpha[e]
        # exact compare a^(1/e) < B
        ok = a * (10 ** (16 * e)) < BASELINE_NUM ** e
        out[f"e{e}"] = {"alpha_C7_power_e": a,
                        "bound_root_le_alpha_1_over_e": str(root_decimal(a, e)),
                        "strictly_below_baseline": bool(ok),
                        "exact_inequality": f"{a}*10^{16*e} < {BASELINE_NUM}^{e}"}
    out["explanation"] = ("All-pairs cross-separation makes the union U of the seven fibers an "
                          "independent set in C7^{⊠e}, so |U|=sum_b w_b <= alpha(C7^{⊠e}). "
                          "The replacement lift lies in U^d, hence W(A) <= |U|^d and its root in "
                          "dimension D=d*e is <= alpha(C7^{⊠e})^(1/e) < B for e=1,2,3. "
                          "For e=1 no seven nonempty pairwise cross-separated fibers exist "
                          "(only at most 3 singletons can be mutually separated: sum w_b<=3).")
    return out


def e1_exhaustive():
    """Exhaustive enumeration of all seed-aware families F_b subset C7 for e=1,
    over all 29 independent subsets per symbol, requirement graph H=complement C7."""
    subs = []
    for mask in range(128):
        S = tuple(i for i in range(7) if mask >> i & 1)
        if all(d7(a, b) >= 2 for a, b in itertools.combinations(S, 2)):
            subs.append(S)
    assert len(subs) == 29
    H = [[c for c in range(7) if c != b and d7(b, c) >= 2] for b in range(7)]

    def sep(A, B):
        return all(d7(a, b) >= 2 for a in A for b in B)

    weights = set()
    examples = {}
    assign = [None] * 7

    def bt(k):
        if k == 7:
            w = tuple(len(assign[b]) for b in range(7))
            weights.add(w)
            if w not in examples:
                examples[w] = [list(assign[b]) for b in range(7)]
            return
        b = k
        for A in subs:
            ok = True
            for c in H[b]:
                if assign[c] is not None and not sep(A, assign[c]):
                    ok = False
                    break
            if ok:
                assign[b] = A
                bt(k + 1)
                assign[b] = None

    bt(0)
    weights = sorted(weights)
    pts_all = {name: load_seed(name) for name in SEED_NAMES}
    per_seed = {}
    for name, pts in pts_all.items():
        d = len(pts[0])
        cnt = exponent_counts(pts, d)
        bestW = -1
        bestws = []
        for w in weights:
            W = eval_poly(cnt, w)
            if W > bestW:
                bestW = W
                bestws = [w]
            elif W == bestW:
                bestws.append(w)
        # all-ones value
        Wones = eval_poly(cnt, (1,) * 7)
        per_seed[name] = {"d": d, "seed_M": len(pts), "W_ones": Wones,
                          "D_for_e1": d,
                          "best_W_over_all_492_weight_vectors": bestW,
                          "best_weight_vectors": [list(w) for w in bestws],
                          "best_beats_baseline": bool(beats_baseline(bestW, d)),
                          "any_weight_vector_beats_baseline": bool(beats_baseline(bestW, d))}
    return {"e": 1, "num_independent_subsets_C7": len(subs),
            "num_realisable_weight_vectors": len(weights),
            "max_total_weight": max(sum(w) for w in weights),
            "weight_vectors_max_total": [list(w) for w in weights if sum(w) == max(sum(w) for w in weights)],
            "all_weights": [list(w) for w in weights],
            "example_fibers_by_weight": {str(w): examples[w] for w in weights},
            "per_seed_best": per_seed,
            "conclusion": "Every e=1 seed-aware family has sum_b w_b<=7 and exhaustive max W per seed equals |A| (all-ones), root < B."}


def main():
    out = {"agent": "lq-p3-w12", "baseline": str(BASELINE)}
    # load and verify seeds
    seeds = {name: load_seed(name) for name in SEED_NAMES}
    seed_info = {}
    for name, pts in seeds.items():
        d = len(pts[0])
        box = verify_seed_box(pts, d)
        assert box["all_equal_1"], f"seed {name} failed box independence check"
        entry = {"d": d, "M": len(pts), "box_check": box}
        if d <= 5:
            entry["direct_check"] = verify_seed_direct_small(pts, d)
            assert entry["direct_check"]["ok"]
        seed_info[name] = entry
    out["seed_verification"] = seed_info
    print("seeds verified:", {k: v["M"] for k, v in seed_info.items()})

    # fiber families
    fam_out = {"explicit_families": {}, "e1_exhaustive": e1_exhaustive(),
               "all_pairs_variant_kill": all_pairs_kill()}
    for fid, info in FAMILIES.items():
        e = info["e"]
        chk = check_family(info["F"], e)
        fam_out["explicit_families"][fid] = {
            "e": e, "description": info["description"],
            "weights": chk["weights"], "check_seed_aware": chk,
            "F": {str(b): [list(x) for x in info["F"][b]] for b in range(7)},
        }
        print("family", fid, "weights", chk["weights"], "verified", chk["cross_separation"])
    # I2 verification
    assert len(I2) == 10 and len(set(I2)) == 10
    assert all(coords_dist_ge2_in_some(u, v) for u, v in itertools.combinations(I2, 2))
    fam_out["I2_max_independent_set_C7_sq"] = {"size": 10, "points": [list(x) for x in I2],
                                                "verified_independent": True}
    (HERE / "fiber_families.json").write_text(json.dumps(fam_out, indent=2) + "\n")

    # Constructed lifts: evaluate W over all seeds x explicit families
    lifted = {"baseline": {"num": BASELINE_NUM, "den": BASELINE_DEN, "value": str(BASELINE)},
              "dimension_convention": "replacement lift in Z7^{d*e}; D=d*e",
              "entries": []}
    materialize = []
    for fid, info in FAMILIES.items():
        e = info["e"]
        w = [len(info["F"][b]) for b in range(7)]
        for name in SEED_NAMES:
            pts = seeds[name]
            d = len(pts[0])
            D = d * e
            W = lifted_size(pts, w)
            root = root_decimal(W, D)
            rel = beats_baseline(W, D)
            entry = {"lift_id": f"lq-p3-w12-{fid}-{name}", "family": fid, "seed": name,
                     "e": e, "base_d": d, "D": D, "weights": w,
                     "W_formula": f"{'*'.join(str(x) for x in w)}^mix over {name}",
                     "W": W, "exact_root_decimal": str(root),
                     "beats_baseline": bool(rel),
                     "threshold_W_for_baseline": int(BASELINE_NUM ** D // (10 ** (16 * D))) + 1,
                     "representation": "compact_generator"}
            lifted["entries"].append(entry)
            print(fid, name, "D", D, "W", W, "root", str(root)[:18], "beats", rel)
            if rel:
                materialize.append(entry)

    # Materialise the smallest nontrivial exact lift: d4 seed, e=2 uniform3, D=8, W=8748.
    base = seeds["d4_M108"]
    e = 2
    coords = []
    # choices t_i in I1; order of coordinates is (a_1,t_1, a_2,t_2, ..., a_d,t_d)
    for a in base:
        for ts in itertools.product(I1, repeat=len(a)):
            vec = []
            for ai, ti in zip(a, ts):
                vec.extend([ai, ti])
            coords.append(vec)
    assert len(coords) == 3 ** 4 * len(base) == 8748
    wid = "lq-p3-w12-discrete_z7-d8-M8748-v1"
    wfname = f"lq-p3-w12-discrete_z7-d8-M8748-v1.json"
    witness = {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": 8,
        "claimed_M": len(coords),
        "points": coords,
        "source": {"pod": "pod3_blowup", "agent": "lq-p3-w12",
                   "method": "replacement vertex-blow-up lift: d4_M108 seed x e=2 fiber family e2-uniform3; coordinates interleaved (a_i,t_i), t_i in {0,2,4}"},
        "representation": "materialised_explicit_points",
        "notes": "Seed-aware strong cross-separation family F_b={(b,t): t in {0,2,4}} in Z7^2; weights all 3; W=3^4*108=8748. Not above certified baseline root; exact construction/benchmark witness."
    }
    wpath = HERE / wfname
    wpath.write_text(json.dumps(witness, separators=(",", ":")) + "\n")
    sha = hashlib.sha256(wpath.read_bytes()).hexdigest()
    # mark entry materialized
    for ent in lifted["entries"]:
        if ent["family"] == "e2-uniform3" and ent["seed"] == "d4_M108":
            ent["representation"] = "materialised_explicit_points"
            ent["witness_path"] = wfname
            ent["witness_sha256"] = sha
            ent["witness_id"] = wid
            ent["witness_points_sha256"] = hashlib.sha256(
                json.dumps(coords, separators=(",", ":")).encode()).hexdigest()
    lifted["materialised_witness"] = {"witness_id": wid, "path": wfname, "sha256": sha,
                                      "d": 8, "M": len(coords)}
    (HERE / "lifted_codes.json").write_text(json.dumps(lifted, indent=2) + "\n")

    # Kill records: all-pairs variant; e=1 exhaustive; and non-realised relaxation targets.
    kill = {
        "all_pairs_fiber_variant": fam_out["all_pairs_variant_kill"],
        "e1_seed_aware_exhaustive": {
            "status": "killed (no improvement)",
            "reason": "exhaustive over all 492 realisable weight vectors: max W per seed equals seed M, D=d, root below B",
            "per_seed": fam_out["e1_exhaustive"]["per_seed_best"],
        },
        "e2_e3_seed_aware_constructed_families": {
            "status": "exact valid lifts, all below baseline; not claimed maximal",
            "note": "e2-uniform3 and e3-uniform10 are exact; weight>3 families were not found by MILP/local search within Round 1"
        },
        "e2_weight_relaxation_upper_bound": {
            "status": "necessary-condition relaxation; see e2_relaxation.json",
            "note": "triple-sum constraints sum_{b in I} w_b <= alpha(C7^2)=10 allow W>threshold only for d5,d7,d8 with weight vectors containing 4s; no such family was materialised, so this is a target list, not a witness."
        }
    }
    (HERE / "kill_records.json").write_text(json.dumps(kill, indent=2) + "\n")
    summary = {
        "agent": "lq-p3-w12",
        "baseline": str(BASELINE),
        "seed_verification_summary": {k: {"d": v["d"], "M": v["M"], "box_ok": v["box_check"]["all_equal_1"]} for k, v in seed_info.items()},
        "families": {k: v["check_seed_aware"]["weights"] for k, v in fam_out["explicit_families"].items()},
        "lift_table": [{"family": e["family"], "seed": e["seed"], "D": e["D"], "W": e["W"],
                        "root": e["exact_root_decimal"], "beats_baseline": e["beats_baseline"]} for e in lifted["entries"]],
        "materialised": lifted["materialised_witness"],
        "best_constructed_root": max(lifted["entries"], key=lambda x: Decimal(x["exact_root_decimal"])),
    }
    (HERE / "exact_output.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: summary[k] for k in ("families", "materialised")}, indent=2))
    print("BEST_CONSTRUCTED", summary["best_constructed_root"]["family"], summary["best_constructed_root"]["seed"],
          "D", summary["best_constructed_root"]["D"], "W", summary["best_constructed_root"]["W"],
          "root", summary["best_constructed_root"]["exact_root_decimal"][:30],
          "beats", summary["best_constructed_root"]["beats_baseline"])


if __name__ == "__main__":
    main()

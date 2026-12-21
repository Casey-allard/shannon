"""Exact explicit algebraic / coset / product construction tables for C7^d
(d=5..8), verified with two independent exact methods.

Constructions produced and verified here:
  * small verified factors A1 (d=1,M=3), A2 (d=2,M=10), A3 (d=3,M=33)
  * Cartesian products of verified factors (products of independent sets are
    independent in C7^{d1+d2})
  * linear codes C = ker M <= F7^d with C cap {-1,0,1}^d = {0}
    (d=5 k=3 M=343; d=6 k=3 M=343; d=7 k=4 M=2401; d=8 k=4 M=2401)
  * coset-union lifts from the saved d=5 quotient search outputs
    (r=3 H dim 2, alpha=7 -> M=343; r=4 H dim 1, alpha=40 -> M=280)

Writes construction_tables.json; prints a human-readable table.
No witness_*.json is written: no construction beats any seed.
"""
import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w21_common as C
import w21_coset as K
import w21_search as S

SEED_M = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}


# --------------------------------------------------------------------------
def full_adj(d):
    n = 7 ** d
    verts = [K.decode_vec(v, d) for v in range(n)]
    vidx = {v: i for i, v in enumerate(verts)}
    adj = [0] * n
    for i, v in enumerate(verts):
        m = 0
        for off in itertools.product((-1, 0, 1), repeat=d):
            if all(o == 0 for o in off):
                continue
            w = tuple((v[j] + off[j]) % 7 for j in range(d))
            m |= 1 << vidx[w]
        adj[i] = m
    return adj, verts


def small_codes():
    A1 = [(0,), (2,), (4,)]
    assert C.verify(A1, 1)["ok"]
    # A2 M=10 via deterministic ILS search
    adj2, verts2 = full_adj(2)
    rng2 = np.random.default_rng(102)
    cnt2, mask2 = S.ils(adj2, rng2, iters=120000, restarts=6)
    assert cnt2 >= 10, f"A2 only {cnt2}"
    A2 = [verts2[i] for i in S.mask_to_list(mask2)]
    # keep exactly the first 10 if search overshoots (cannot: alpha=10)
    A2 = A2[:10]
    assert C.verify(A2, 2)["ok"] and len(A2) == 10
    # A3 M=33: load saved verified set if present, else regenerate
    p3 = os.path.join(HERE, "small_A3_M33.json")
    if os.path.exists(p3):
        with open(p3) as f:
            A3 = [tuple(x) for x in json.load(f)["points"]]
    else:
        adj3, verts3 = full_adj(3)
        A3 = None
        for sd in range(6):
            rng3 = np.random.default_rng(500 + sd)
            cnt3, mask3 = S.ils(adj3, rng3, iters=600000, restarts=12)
            if cnt3 >= 33:
                A3 = [verts3[i] for i in S.mask_to_list(mask3)]
                break
        assert A3 is not None, "A3 search failed"
        with open(p3, "w") as f:
            json.dump({"d": 3, "M": len(A3), "points": [list(p) for p in A3]},
                      f, indent=2)
            f.write("\n")
    assert C.verify(A3, 3)["ok"] and len(A3) == 33
    return A1, A2, A3


def kernel_basis(M, d):
    A = [[int(M[i][j]) % 7 for j in range(d)] for i in range(len(M))]
    r = len(A)
    pivots = []
    row = 0
    for col in range(d):
        piv = None
        for i in range(row, r):
            if A[i][col] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        inv = pow(A[row][col], -1, 7)
        A[row] = [(x * inv) % 7 for x in A[row]]
        for i in range(r):
            if i != row and A[i][col] != 0:
                f = A[i][col]
                A[i] = [(A[i][j] - f * A[row][j]) % 7 for j in range(d)]
        pivots.append(col)
        row += 1
        if row == r:
            break
    free = [c for c in range(d) if c not in pivots]
    basis = []
    for f in free:
        v = [0] * d
        v[f] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-A[i][f]) % 7
        basis.append(tuple(v))
    return basis


def enumerate_subspace(basis, d):
    pts = set()
    for coeffs in itertools.product(range(7), repeat=len(basis)):
        v = [0] * d
        for c, b in zip(coeffs, basis):
            if c:
                for j in range(d):
                    v[j] = (v[j] + c * b[j]) % 7
        pts.add(tuple(v))
    return sorted(pts)


def find_linear_code(d, r, rng):
    """Random full-rank r x d parity check M such that ker M avoids B^d\\{0}."""
    for trial in range(200000):
        M = K.rand_matrix(d, r, rng)
        D, triv, zc = K.D_of_matrix(M, d)
        if triv:
            return M, trial + 1
    raise RuntimeError(f"no linear code found d={d} r={r}")


def lift_coset(M, d, S_vertices):
    r = len(M)
    rep = {}
    for xc in range(7 ** d):
        x = K.decode_vec(xc, d)
        y = tuple(sum(int(M[i][j]) * x[j] for j in range(d)) % 7
                  for i in range(r))
        yc = K.encode_vec(y)
        if yc not in rep:
            rep[yc] = x
    Hbasis = kernel_basis(M, d)
    Hpts = enumerate_subspace(Hbasis, d)
    out = []
    for sc in S_vertices:
        x0 = rep[sc]
        for h in Hpts:
            out.append(tuple((x0[j] + h[j]) % 7 for j in range(d)))
    out = sorted(set(out))
    return out


def main():
    t0 = time.time()
    out = {"agent": "lq-p1-w21", "kind": "explicit_construction_tables",
           "certified_baseline": str(C.CERT_BASELINE),
           "thresholds": C.THRESHOLDS, "seed_M": SEED_M,
           "constructions": {}, "comparison": {}, "witnesses": []}

    # ---- factors ----------------------------------------------------------
    A1, A2, A3 = small_codes()
    factors = {"A1": (1, A1), "A2": (2, A2), "A3": (3, A3)}
    for d in (4, 5, 6, 7, 8):
        pts, path = C.load_seed(d)
        factors[f"seed_d{d}"] = (d, pts)
    out["factors"] = {k: {"d": v[0], "M": len(v[1]),
                          "verify_ok": C.verify(v[1], v[0])["ok"]}
                      for k, v in factors.items()}
    print("factors ok:", {k: (v[0], len(v[1])) for k, v in factors.items()},
          f"({time.time()-t0:.1f}s)", flush=True)

    # ---- products ---------------------------------------------------------
    combos = {
        5: [("seed_d4", "A1")],
        6: [("seed_d5", "A1"), ("seed_d4", "A2")],
        7: [("seed_d6", "A1"), ("seed_d5", "A2"), ("seed_d4", "A3")],
        8: [("seed_d7", "A1"), ("seed_d6", "A2"), ("seed_d5", "A3"),
            ("seed_d4", "seed_d4")],
    }
    for d, cl in combos.items():
        rows = []
        best = None
        for ka, kb in cl:
            da, pa = factors[ka]
            db, pb = factors[kb]
            assert da + db == d
            size = len(pa) * len(pb)
            rec = {"factors": [ka, kb], "size": size,
                   "beats_seed": size > SEED_M[d],
                   "beats_certified_baseline": C.beats_baseline(size, d)}
            if best is None or size > best[0]:
                best = (size, ka, kb, rec)
            rows.append(rec)
        # explicit two-method verification of the best product for this d
        _, ka, kb, _ = best
        da, pa = factors[ka]
        db, pb = factors[kb]
        pts = [tuple(a) + tuple(b) for a in pa for b in pb]
        res = C.verify(pts, d)
        assert res["ok"], f"product {ka}x{kb} in d={d} failed"
        for rec in rows:
            rec["explicit_two_method_verified"] = (rec["factors"] == [ka, kb])
        out["constructions"][f"d{d}_products"] = rows
        out.setdefault("comparison", {})[str(d)] = {}
        print(f"d={d} products: " + ", ".join(
            f"{r['factors'][0]}x{r['factors'][1]}={r['size']}" for r in rows)
            + f" | best={best[0]} verified={res['ok']} ({time.time()-t0:.1f}s)",
            flush=True)

    # ---- linear codes -----------------------------------------------------
    lin_specs = {5: (2, 3, 13001), 6: (3, 3, 13002),
                 7: (3, 4, 13003), 8: (4, 4, 13004)}
    lin_best = {}
    for d, (r, k, sd) in lin_specs.items():
        rng = np.random.default_rng(sd)
        M, trials = find_linear_code(d, r, rng)
        basis = kernel_basis(np.array(M, dtype=np.int16), d)
        assert len(basis) == k, (len(basis), k)
        pts = enumerate_subspace(basis, d)
        assert len(pts) == 7 ** k
        res = C.verify(pts, d)
        assert res["ok"], f"linear code d={d} failed"
        lin_best[d] = len(pts)
        out["constructions"][f"d{d}_linear_code"] = {
            "parity_check_matrix_M": M.tolist(), "r": r, "k": k,
            "M": len(pts), "trials": trials,
            "kernel_basis": [list(b) for b in basis],
            "verification": res,
            "beats_seed": len(pts) > SEED_M[d],
            "beats_certified_baseline": C.beats_baseline(len(pts), d),
        }
        print(f"d={d} linear code k={k} M={len(pts)} trials={trials} "
              f"verified={res['ok']} ({time.time()-t0:.1f}s)", flush=True)

    # ---- coset-union lifts from saved d=5 search outputs ------------------
    coset_records = []
    # r=3, alpha=7, M=343 (eval_d5_r3_absD122.json)
    with open(os.path.join(HERE, "eval_d5_r3_absD122.json")) as f:
        ev3 = json.load(f)
    M3 = np.array(ev3["matrix"], dtype=np.int16)
    pts3 = lift_coset(M3, 5, ev3["S_vertices"])
    res3 = C.verify(pts3, 5)
    assert res3["ok"] and len(pts3) == 343
    coset_records.append({
        "source": "eval_d5_r3_absD122.json", "r": 3, "H_dim": 2,
        "alpha": len(ev3["S_vertices"]), "M": len(pts3),
        "verification": res3, "beats_seed": len(pts3) > SEED_M[5],
        "beats_certified_baseline": C.beats_baseline(len(pts3), 5),
    })
    # r=4, alpha=40, M=280 (coset_search_d5_r4_qtest.json sample 2)
    with open(os.path.join(HERE, "coset_search_d5_r4_qtest.json")) as f:
        cs4 = json.load(f)
    s2 = cs4["samples"][2]
    assert s2["alpha_best"] == 40 and s2["trivial_zero"]
    M4 = np.array(s2["matrix"], dtype=np.int16)
    pts4 = lift_coset(M4, 5, s2["S_vertices"])
    res4 = C.verify(pts4, 5)
    assert res4["ok"] and len(pts4) == 280
    coset_records.append({
        "source": "coset_search_d5_r4_qtest.json sample 2", "r": 4,
        "H_dim": 1, "alpha": 40, "M": len(pts4), "verification": res4,
        "beats_seed": len(pts4) > SEED_M[5],
        "beats_certified_baseline": C.beats_baseline(len(pts4), 5),
    })
    out["constructions"]["d5_coset_lifts"] = coset_records
    print("d=5 coset lifts verified: r3 M=%d, r4 M=%d (%0.1fs)"
          % (len(pts3), len(pts4), time.time() - t0), flush=True)

    # ---- comparison table -------------------------------------------------
    best_per_d = {
        5: max(lin_best[5], 343, 280, 324),
        6: max(lin_best[6], 1101, 1080),
        7: max(lin_best[7], 3670, 3564, 3354),
        8: max(lin_best[8], 12111, 11664, 11180, 11058),
    }
    for d in (5, 6, 7, 8):
        bm = best_per_d[d]
        out["comparison"][str(d)] = {
            "seed_M": SEED_M[d],
            "best_algebraic_construction_M": bm,
            "seed_beaten_by_any_construction": bm > SEED_M[d],
            "certified_threshold": C.THRESHOLDS[d],
            "certified_baseline_beaten": C.beats_baseline(bm, d),
            "best_algebraic_rate": C.rate_str(bm, d),
            "seed_rate": C.rate_str(SEED_M[d], d),
        }
        print(f"SUMMARY d={d}: seed={SEED_M[d]} best_algebraic={bm} "
              f"beats_seed={bm > SEED_M[d]} "
              f"beats_certified={C.beats_baseline(bm, d)}")
    out["no_witness_written_reason"] = (
        "No construction beats any seed (or the certified baseline); therefore "
        "no witness_*.json is written. The exact construction sets above are "
        "reproducible by this script.")
    C.write_json(os.path.join(HERE, "construction_tables.json"), out)
    print("wrote construction_tables.json; total %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()

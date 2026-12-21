"""Scan constructive C7-fitting tensor families: exact flattening ranks, Schmidt
spectra, numerical CVZ moment-polytope lower bounds and flattening-rank upper bounds.

All exact ranks over Q use fraction-free integer elimination; modular ranks over F_p
for several p.  Numeric spectra use numpy SVD on the exact integer/rational entries
(no solver residuals are used as proof of anything).
"""
import sys
sys.dont_write_bytecode = True
import os, json, math
from fractions import Fraction
from itertools import product
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_tensors import (P, is_clique, allowed_tuples, flatten_matrix, flattening_ranks,
                         rank_mod, rank_Q, rank_int_bareiss, entropy, all_nontrivial_cuts)
from families import (clique_tensor, cover_tensor, symmetric_from_diag_edge,
                      random_symmetric_fitting, random_fitting3, edge_rank1_sum,
                      diagonal_lift_3to4, generic_symmetric_translation_invariant)

PRIMES = (2, 3, 5, 7, 11, 13, 29, 101)


def clean_json(o):
    if isinstance(o, dict):
        return {str(k): clean_json(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean_json(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, Fraction):
        return f"{o.numerator}/{o.denominator}"
    return o


def jval(x):
    if isinstance(x, Fraction):
        return f"{x.numerator}/{x.denominator}"
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return float(x)
    return x


def flatten_np(T, d, left):
    left = tuple(sorted(left))
    rest = tuple(i for i in range(d) if i not in left)
    A = np.asarray(T).astype(float)
    sh = A.shape
    rl = 1
    for i in left:
        rl *= sh[i]
    rr = 1
    for i in rest:
        rr *= sh[i]
    M = np.transpose(A, left + rest).reshape(rl, rr)
    return M


def cut_spectra(T, d):
    """For each canonical cut: singular values, entropy, rank support of spectrum."""
    out = {}
    for S in all_nontrivial_cuts(d):
        comp = tuple(i for i in range(d) if i not in S)
        key = S if len(S) <= len(comp) else comp
        if tuple(key) in out:
            continue
        M = flatten_np(T, d, key)
        sv = np.linalg.svd(M, compute_uv=False)
        lam = sv ** 2
        tot = lam.sum()
        lam = lam[lam > 1e-12 * max(1.0, tot)] / max(tot, 1e-300)
        H = float(-(lam * np.log2(lam)).sum())
        out[tuple(key)] = {
            "spectrum_sq_top": [float(x) for x in np.sort(lam)[::-1][:10]],
            "entropy_bits": H,
            "support": int((lam > 1e-10).sum()),
        }
    return out


def exact_ranks(T, d, q_method="bareiss", primes=PRIMES):
    A = np.asarray(T, dtype=object)
    out = {}
    for S in all_nontrivial_cuts(d):
        comp = tuple(i for i in range(d) if i not in S)
        key = S if len(S) <= len(comp) else comp
        if key in out:
            continue
        M = flatten_matrix(A, d, key)
        nz = any(M[i, j] != 0 for i in range(M.shape[0]) for j in range(M.shape[1]))
        if not nz:
            out[key] = {"Q": 0, "mod": {str(p): 0 for p in primes}}
            continue
        if q_method == "bareiss":
            rq = rank_int_bareiss(M)
        else:
            rq = rank_Q(M)
        modr = {str(p): int(rank_mod(M, p)) for p in primes}
        out[key] = {"Q": int(rq), "mod": modr}
    return out


def cvz_bounds(T, d, theta=None, n2=True):
    """Numerical lower bounds on F_theta from single-copy (n=1) and two-copy (n=2)
    reduced-density spectra; flattening-rank upper bound prod r_i^{theta_i}.
    T must be real/integer/rational (cast to float)."""
    A = np.asarray(T).astype(float)
    if theta is None:
        theta = [1.0 / d] * d
    # n=1 single-factor reductions
    Hs = []
    ranks = []
    for i in range(d):
        left = tuple(j for j in range(d) if j != i)
        M = flatten_np(A, d, left)   # P x P^(d-1)
        sv = np.linalg.svd(M, compute_uv=False)
        lam = sv ** 2
        lam = lam / lam.sum()
        lam = lam[lam > 1e-14]
        H = float(-(lam * np.log2(lam)).sum())
        Hs.append(H)
        ranks.append(int((lam > 1e-12).sum()))
    LB1 = 2.0 ** sum(t * h for t, h in zip(theta, Hs))
    res = {"theta": [float(t) for t in theta],
           "single_copy_entropies": Hs,
           "single_copy_LB": float(LB1),
           "flattening_ranks": ranks,
           "flattening_UB": float(np.prod([r ** t for r, t in zip(ranks, theta)]))}
    if n2:
        # T tensor T as d-tensor over V x V: vectorize as P^2 per factor
        A2 = np.einsum('ijk,lmn->iljmkn', A, A) if d == 3 else None
        if d == 3:
            A2 = A2.reshape(P * P, P * P, P * P)
            Hs2 = []
            for i in range(3):
                left = tuple(j for j in range(3) if j != i)
                M = flatten_np(A2, 3, left)
                sv = np.linalg.svd(M, compute_uv=False)
                lam = sv ** 2
                lam = lam / lam.sum()
                lam = lam[lam > 1e-14]
                Hs2.append(float(-(lam * np.log2(lam)).sum()))
            LB2 = 2.0 ** (sum(t * h for t, h in zip(theta, Hs2)) / 2.0)
            res["two_copy_entropies"] = Hs2
            res["two_copy_LB"] = float(LB2)
    return res


def summarize(name, T, d, do_cvz=True, q_method="bareiss", n2=True):
    fit = bool(np.all([T[(v,) * d] != 0 for v in range(P)]))
    # support check
    support_ok = True
    A = np.asarray(T, dtype=object)
    for t in product(range(P), repeat=d):
        if not is_clique(t) and A[t] != 0:
            support_ok = False
            break
    rec = {"name": name, "d": d, "fitting": bool(fit and support_ok),
           "nnz": int(sum(1 for t in product(range(P), repeat=d) if A[t] != 0))}
    if not rec["fitting"]:
        return rec
    rec["flattening_ranks"] = exact_ranks(A, d, q_method=q_method)
    rec["cut_spectra"] = cut_spectra(A.astype(float), d)
    if do_cvz:
        rec["cvz"] = cvz_bounds(A, d, n2=n2)
    return rec


def main():
    outdir = os.path.join(HERE, "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    records = []

    # ---- calibrations and classical tensors order 3
    for d in (3, 4, 5):
        rec = summarize(f"clique_ones_d{d}", clique_tensor(d), d, do_cvz=(d == 3), n2=(d == 3))
        records.append(rec)
        print(rec["name"], "ranks", {str(k): v["Q"] for k, v in rec.get("flattening_ranks", {}).items()},
              "cvz", rec.get("cvz", {}).get("single_copy_LB"), rec.get("cvz", {}).get("two_copy_LB"),
              rec.get("cvz", {}).get("flattening_UB"), flush=True)
        rec = summarize(f"cover_d{d}", cover_tensor(d), d, do_cvz=(d == 3), n2=(d == 3))
        records.append(rec)
        print(rec["name"], "ranks", {str(k): v["Q"] for k, v in rec.get("flattening_ranks", {}).items()},
              "cvz", rec.get("cvz", {}).get("single_copy_LB"), rec.get("cvz", {}).get("two_copy_LB"),
              rec.get("cvz", {}).get("flattening_UB"), flush=True)

    # ---- symmetric translation-invariant order-3 family T(q,r), diag=1
    grid = [0, 1, 2, -1, -2, Fraction(1, 2), Fraction(-1, 2), Fraction(3, 2)]
    seen = set()
    for q in grid:
        for r in grid:
            key = (q, r)
            T = symmetric_from_diag_edge([1] * P, [q] * P, [r] * P)
            rec = summarize(f"sym_trans_d3_q{q}_r{r}", T, 3, do_cvz=False)
            rec["params"] = {"q": jval(q), "r": jval(r)}
            records.append(rec)
    print("sym trans d3 grid done", flush=True)
    # CVZ for a few interesting symmetric trans tensors
    for (q, r) in [(1, 1), (Fraction(1, 2), Fraction(1, 2)), (0, 0), (1, 0), (0, 1),
                   (2, -1), (-1, 2), (Fraction(1, 2), Fraction(-1, 2)), (1, -1)]:
        T = symmetric_from_diag_edge([1] * P, [q] * P, [r] * P)
        rec = summarize(f"sym_trans_d3_q{q}_r{r}_cvz", T, 3, do_cvz=True, n2=True)
        records.append(rec)
        cv = rec["cvz"]
        print("CVZ", rec["name"], "H1", cv["single_copy_entropies"], "LB1", cv["single_copy_LB"],
              "LB2", cv.get("two_copy_LB"), "UB", cv["flattening_UB"], flush=True)

    # ---- edge rank-1 sums with constant (translation-invariant) alpha,beta
    for d in (3, 4, 5):
        for (a, b) in [(1, 1), (1, 2), (2, 1), (1, -1), (2, -1), (-1, 2), (Fraction(1, 2), Fraction(1, 2))]:
            T = edge_rank1_sum(d, [a] * P, [b] * P)
            rec = summarize(f"edge_rank1_d{d}_a{a}_b{b}", T, d, do_cvz=(d == 3), n2=(d == 3))
            records.append(rec)
            if d == 3 and "flattening_ranks" in rec:
                cv = rec.get("cvz", {})
                print("edge_rank1", rec["name"], "ranks", {str(k): v["Q"] for k, v in rec["flattening_ranks"].items()},
                      "LB1", cv.get("single_copy_LB"), "LB2", cv.get("two_copy_LB"), "UB", cv.get("flattening_UB"), flush=True)

    # ---- diagonal lifts of order-3 symmetric tensors to order 4
    for (q, r) in [(1, 1), (Fraction(1, 2), Fraction(1, 2)), (0, 0), (1, 0), (2, -1)]:
        T3 = symmetric_from_diag_edge([1] * P, [q] * P, [r] * P)
        T4 = diagonal_lift_3to4(T3)
        rec = summarize(f"diag_lift_d4_q{q}_r{r}", T4, 4, do_cvz=False)
        records.append(rec)
        print("diag_lift", rec["name"], "ranks", {str(k): v["Q"] for k, v in rec.get("flattening_ranks", {}).items()}, flush=True)

    # ---- D7-symmetric symmetric order-4/5 families (small integer params)
    # order 4: profiles k=1 (0,0,0,1), k=2 (0,0,1,1), diag=1 (reflection identifies k<->4-k)
    for p1 in [0, 1, -1, 2]:
        for p2 in [0, 1, -1, 2]:
            T = generic_symmetric_translation_invariant(4, {1: p1, 2: p2, 3: p1}, diag=1)
            rec = summarize(f"sym_trans_d4_p1_{p1}_p2_{p2}", T, 4, do_cvz=False)
            records.append(rec)
    print("sym trans d4 done", flush=True)
    for (p1, p2) in [(0, 0), (1, 0), (0, 1), (1, 1), (2, -1), (1, -1)]:
        T = generic_symmetric_translation_invariant(4, {1: p1, 2: p2, 3: p1}, diag=1)
        rec = summarize(f"sym_trans_d4_cvz_p1_{p1}_p2_{p2}", T, 4, do_cvz=True, n2=False)
        records.append(rec)
        cv = rec["cvz"]
        print("CVZ d4", rec["name"], "LB1", cv["single_copy_LB"], "UB", cv["flattening_UB"], flush=True)

    # order 5: reflection identifies k<->5-k: profiles k=1,2,3,4 with 1<->4, 2<->3
    for p1 in [0, 1, -1]:
        for p2 in [0, 1, -1]:
            T = generic_symmetric_translation_invariant(5, {1: p1, 2: p2, 3: p2, 4: p1}, diag=1)
            rec = summarize(f"sym_trans_d5_p1_{p1}_p2_{p2}", T, 5, do_cvz=False)
            records.append(rec)
    print("sym trans d5 done", flush=True)

    with open(os.path.join(outdir, "scan_basic.json"), "w") as f:
        json.dump(clean_json(records), f, indent=1)
    print("wrote", len(records), "records", flush=True)


if __name__ == "__main__":
    main()

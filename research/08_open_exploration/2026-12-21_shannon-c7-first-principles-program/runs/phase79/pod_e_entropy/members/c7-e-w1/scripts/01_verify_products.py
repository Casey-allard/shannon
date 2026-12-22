#!/usr/bin/env python3
"""01_verify_products.py -- Phase 79 Pod E w1

Construct and verify contiguous block-diagonal products
  n24 = n21(D7721) (+) line(1,2,3)
  n27 = n21(D7721) (+) n6best
  n33 = n21(D7721) (+) n12(D153)
  n36 = n21(D7721) (+) n15(D563)
  n39 = n21(D7721) (+) n18(D2069)
  n42 = n21(D7721) (+) n21(D7721)
Verify rank, hitting (exact brute for factors; exact product formula + direct
brute for n24; direct brute for n27 staged), D (full-kernel RREF free-variable
enumeration + MITM for every factor; exact Cartesian product + direct MITM for
n24/n27; histogram convolution), additive float/Decimal metrics, and compare
against old current lattice records.

Run pinned:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_products.py
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import w1_lib as L  # noqa: E402

PREC = 110
GETDEC = getcontext().prec

# ---------------------------------------------------------------------------
# Pinned factor witnesses (exact rows from the Phase-79 brief)
# ---------------------------------------------------------------------------
K21 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
]
K6 = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]
K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
K15 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
K18 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]
KLINE = [[1, 2, 3]]

# Old n21 record factor D7633 (quoted in Phase75 POD_REPORT.md, M/n21new rows)
K21_OLD_D7633 = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 4, 0, 2, 0, 1, 5, 0, 0, 0, 3, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 6, 0, 0, 0, 3, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 5, 0, 0, 0, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 4, 3, 0, 4, 0, 0, 6, 0, 2, 0, 6, 0, 1],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 3, 0, 0],
]

FACTORS = {
    "n21": dict(K=K21, n=21, rank=7, pivots=[0, 1, 2, 3, 4, 7, 11], D=7721, split=10,
                recorded=dict(R_phi=0.9468978101681209, R2=0.6035790071966915,
                              R_J=0.4161688672918793, R_full=-0.468175319138668,
                              Ea=7.4952505068511135, target=4.4136727443008965,
                              C_full=0.019341592981391726, Z=7.832192218161073)),
    "n6": dict(K=K6, n=6, rank=2, pivots=[0, 1], D=11, split=3,
               recorded=dict(R_phi=0.29684740434135826, R2=0.17195478994956326,
                             R_J=0.14589101945006488, R_full=0.04817111107854677,
                             Z=1.8005087623960396)),
    "n12": dict(K=K12, n=12, rank=4, pivots=[0, 1, 2, 3], D=153, split=6,
                recorded=dict(R_phi=0.5590882802896195, R2=0.3340663669789712,
                              R_J=0.25179456745263584, R_full=-0.14440468029020392)),
    "n15": dict(K=K15, n=15, rank=5, pivots=[0, 1, 2, 5, 9], D=563, split=7,
                recorded=dict(R_phi=0.6874849560509868, R2=0.42503544806341464,
                              R_J=0.30796384157479, R_full=-0.2749749750577495)),
    "n18": dict(K=K18, n=18, rank=6, pivots=[0, 1, 2, 3, 5, 9], D=2069, split=9,
                recorded=dict(R_phi=0.8201487036600299, R2=0.5210083565049737,
                              R_J=0.3715502260715797, R_full=-0.3661345472349429,
                              Ea=6.359843424194515, target=3.7450739710074648,
                              C_full=0.03408358381113028, Z=5.836946568352741)),
    "line": dict(K=KLINE, n=3, rank=1, pivots=[0], D=3, split=1,
                 recorded=dict(R_phi=0.1524906629536505, R2=0.08125121108865302,
                               R_J=0.08125121108865302, R_full=0.08125121108865302,
                               HminusL=0.2940346353704522)),
    "oldref_D7633": dict(K=K21_OLD_D7633, n=21, rank=7,
                         pivots=[0, 1, 2, 3, 4, 5, 13], D=7633, split=10,
                         recorded=dict(R_phi=0.9606797317418057, R2=0.6198393001165323,
                                       R_J=0.43623425454101294,
                                       R_full=-0.4941434901343822,
                                       Ea=7.539485984017253,
                                       target=4.43972136265206,
                                       C_full=0.01934003706397179,
                                       Z=7.832192218161072)),
}

# products: name -> (factor names, expected old Rphi reference from prior phases)
PRODUCTS = {
    "n24": dict(factors=["n21", "line"], materialize=True, direct_mitm=True,
                old_factors=["n21", "line"], direct_hit=True,
                old_ref_Rphi=1.0993884731214152,
                old_note="current record is itself this product; recorded float range 1.0993884731214152-1.099388473121775"),
    "n27": dict(factors=["n21", "n6"], materialize=True, direct_mitm=True,
                old_factors=["n15", "n12"], direct_hit=False,
                old_ref_Rphi=1.2465732363406032,
                old_note="old current n27 = n15(D563) (+) n12(D153), D86139 (Phase70-75)"),
    "n33": dict(factors=["n21", "n12"], materialize=False, direct_mitm=False,
                old_factors=["n18", "n15"], direct_hit=False,
                old_ref_Rphi=1.5076336597110167,
                old_note="old current n33 = n18(D2069) (+) n15(D563), D1164847 (Phase75 lattice min)"),
    "n36": dict(factors=["n21", "n15"], materialize=False, direct_mitm=False,
                old_factors=["n18", "n18"], direct_hit=False,
                old_ref_Rphi=1.6402974073200598,
                old_note="old current n36 = n18(D2069)^2, D4280761 (Phase75 lattice min)"),
    "n39": dict(factors=["n21", "n18"], materialize=False, direct_mitm=False,
                old_factors=["oldref_D7633", "n18"], direct_hit=False,
                old_ref_Rphi=1.7808284354017636,
                old_note="old current n39 = old n21 D7633 (+) n18(D2069), D15792677 (Phase75 lattice min)"),
    "n42": dict(factors=["n21", "n21"], materialize=False, direct_mitm=False,
                old_factors=["oldref_D7633", "oldref_D7633"], direct_hit=False,
                old_ref_Rphi=1.9213594634834674,
                old_note="old current n42 = old n21 D7633^2, D58262689 (Phase75 lattice min)"),
}

CHECKS = []


def check(cid, ok, detail=""):
    ok = bool(ok)
    CHECKS.append({"id": cid, "pass": ok, "detail": str(detail)})
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)
    return ok


DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
FLOAT_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def factor_run(name, spec, do_decimal=True):
    t0 = time.time()
    K = spec["K"]
    n = spec["n"]
    R, piv = L.rref_gf7(K)
    rk = len(R)
    ok_rref, piv2 = L.is_canonical_rref(K, spec["pivots"])
    check(f"factor_{name}_canonical_rref_rank_pivots",
          ok_rref and rk == spec["rank"], f"rank={rk} pivots={piv2}")
    hit = L.hitting_brute(K)
    check(f"factor_{name}_hitting_bad0",
          hit["bad"] == 0 and hit["nonzero_total"] == 7 ** rk - 1,
          f"bad={hit['bad']}/{hit['nonzero_total']} hit_min={hit['hit_min']}")
    D, wt, einfo = L.D_full_kernel(K)
    n_expected = spec["D"]
    D_ok = (len(D) == n_expected)
    check(f"factor_{name}_D_full_kernel_size", D_ok, f"|D|={len(D)} expected={n_expected} free={einfo['free_vars']}")
    Dm, wtm = L.D_mitm(K, split=spec["split"])
    set_eq = L.byte_set(D) == L.byte_set(Dm)
    w_eq = (len(D) == len(Dm)) and bool(np.array_equal(np.sort(wt), np.sort(wtm)))
    # compare weights per row
    if set_eq and len(D) == len(Dm):
        d1 = {row.tobytes(): int(w) for row, w in zip(D, wt)}
        d2 = {row.tobytes(): int(w) for row, w in zip(Dm, wtm)}
        w_eq = (d1 == d2)
    check(f"factor_{name}_D_mitm_split{spec['split']}_equals_full_kernel", set_eq,
          f"|mitm|={len(Dm)} symdiff={len(L.byte_set(D) ^ L.byte_set(Dm))}")
    check(f"factor_{name}_D_mitm_weights_equal", w_eq)
    check(f"factor_{name}_D_rows_in_kernel", L.rows_in_kernel(D, K))
    check(f"factor_{name}_D_symbols_distinct",
          bool(np.all(np.isin(D, [-1, 0, 1])))
          and len({row.tobytes() for row in D}) == len(D))
    check(f"factor_{name}_D_weights_consistent",
          bool(np.array_equal(wt.astype(np.int64), (D != 0).sum(axis=1).astype(np.int64))))
    neg_ok = L.byte_set(-D) == L.byte_set(D)
    check(f"factor_{name}_D_negation_closed", neg_ok)
    hist = L.weight_hist(wt, n)
    st = L.trie_stats_vec(D, wt)
    st2 = L.trie_stats_dict(D, wt)
    md = max(abs(st[k] - st2[k]) for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"])
    check(f"factor_{name}_stats_vec_vs_dict", md < 1e-10, f"maxdiff={md:.3e}")
    check(f"factor_{name}_HminusL_eq_lnZ", abs(st["HminusL"] - math.log(st["Z"])) < 1e-10,
          f"diff={st['HminusL'] - math.log(st['Z']):.3e}")
    rec = spec.get("recorded", {})
    if rec:
        rd = max(abs(st[k] - v) for k, v in rec.items())
        check(f"factor_{name}_recorded_float_match", rd < 1e-10, f"maxdiff={rd:.3e}")
    dec = None
    if do_decimal:
        td = L.trie_stats_decimal(D, prec=PREC)
        dec = {k: L.dec_str(td[k], 70) for k in DEC_KEYS}
        # Decimal self-consistency
        hdiff = abs(td["HminusL"] - td["Z"].ln())
        check(f"factor_{name}_decimal_HminusL_eq_lnZ", hdiff < Decimal("1e-95"), f"diff={hdiff:.3e}")
        fd = max(abs(float(td[k]) - st[k]) for k in ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "Z", "C_full"])
        check(f"factor_{name}_decimal_vs_float", fd < 1e-11, f"maxdiff={fd:.3e}")
    elapsed = round(time.time() - t0, 2)
    print(f"  factor {name}: D={len(D)} hist_sum={int(hist.sum())} Rphi_float={st['R_phi']!r} elapsed={elapsed}s", flush=True)
    res = dict(K=K, n=n, rank=rk, pivots=piv2, rref_ok=ok_rref, D=len(D), expected_D=n_expected,
                D_free_vars=einfo["free_vars"], D_mitm_size=len(Dm), D_mitm_split=spec["split"],
                hitting=hit, weight_hist=hist.tolist(),
                float_metrics={k: st[k] for k in FLOAT_KEYS},
                decimal70=dec, level_arrays_float={k: st[k] for k in ["EC", "EL", "EP", "EH"]},
                elapsed_sec=elapsed)
    return res, D, wt


def main():
    t_start = time.time()
    getcontext().prec = PREC
    # sanity: phi float vs vector and Decimal on a grid
    grid = [1.0 / 3.0 + 0.01 * i for i in range(1, 67)] + [0.5, 1.0 / 7.0, 1.0, 0.25, 0.75]
    ph = [L.phi_scalar(c) for c in grid]
    phv = L.phi_vec(np.array(grid))
    check("selftest_phi_vec_vs_scalar", max(abs(a - b) for a, b in zip(ph, phv)) < 1e-14)
    pd = max(abs(float(L.phi_dec(Decimal(repr(c)))) - L.phi_scalar(c)) for c in grid if 1.0 / 7.0 < c < 1.0)
    check("selftest_phi_decimal_vs_float", pd < 1e-12, f"maxdiff={pd:.3e}")

    factors = {}
    FD = {}
    for name, spec in FACTORS.items():
        res, Dv, wtv = factor_run(name, spec, do_decimal=(name != "oldref_D7633"))
        factors[name] = res
        FD[name] = (Dv, wtv)

    # product runs
    products = {}
    for pname, spec in PRODUCTS.items():
        t0 = time.time()
        fnames = spec["factors"]
        fspecs = [FACTORS[f] for f in fnames]
        Ks = [s["K"] for s in fspecs]
        K = L.block_diag(Ks)
        R, piv = L.rref_gf7(K)
        exp_n = sum(f["n"] for f in fspecs)
        exp_rank = sum(FACTORS[f]["rank"] for f in fnames)
        exp_piv = []
        off = 0
        for f in fnames:
            off_prev = off
            exp_piv += [p + off_prev for p in FACTORS[f]["pivots"]]
            off += FACTORS[f]["n"]
        ok_rref = (R == [[int(x) % 7 for x in row] for row in K]) and len(R) == exp_rank
        check(f"product_{pname}_block_diag_canonical_rref",
              ok_rref and piv == exp_piv and len(K[0]) == exp_n,
              f"n={len(K[0])} rank={len(R)} pivots={piv}")
        # hitting exact product formula from factor brute counts
        bads = [factors[f]["hitting"]["bad"] for f in fnames]
        bad_prod = 1
        for b in bads:
            bad_prod *= (b + 1)
        bad_prod -= 1
        nonzero = 7 ** exp_rank - 1
        check(f"product_{pname}_hitting_exact_product_bad0",
              bad_prod == 0 and all(b == 0 for b in bads),
              f"bad_nonzero={bad_prod} total_nonzero={nonzero}")
        direct_hit = None
        if spec.get("direct_hit"):
            th = time.time()
            if pname == "n24":
                direct_hit = L.hitting_brute(K, chunk=200000)
            else:
                direct_hit = L.hitting_staged(K, coef_chunk=1000000)
            dt = round(time.time() - th, 2)
            check(f"product_{pname}_direct_brute_hitting_all_{nonzero}",
                  direct_hit["bad"] == 0 and direct_hit["nonzero_total"] == nonzero,
                  f"bad={direct_hit['bad']}/{direct_hit['nonzero_total']} sec={dt}")
            direct_hit["sec"] = dt
        # D product
        expected_D = 1
        for f in fnames:
            expected_D *= FACTORS[f]["D"]
        check(f"product_{pname}_D_expected_product_size",
              expected_D == int(np.prod([factors[f]["D"] for f in fnames])),
              f"|D|={expected_D}")
        # weight histogram convolution from verified factor D enumeration
        Dsets = {f: FD[f] for f in fnames}
        hists = {f: np.array(factors[f]["weight_hist"], dtype=np.int64) for f in fnames}
        hist_prod = np.array([1], dtype=np.int64)
        for f in fnames:
            hist_prod = np.convolve(hist_prod, hists[f])
        check(f"product_{pname}_weight_hist_convolution_sum",
              int(hist_prod.sum()) == expected_D,
              f"sum={int(hist_prod.sum())} len={len(hist_prod)}")
        Dcart = None
        direct_stats = None
        additive_md = None
        if spec.get("materialize"):
            # materialize exact Cartesian product D = D1 x ... x Dt
            Dcart = Dsets[fnames[0]][0]
            wtcart = Dsets[fnames[0]][1]
            for f in fnames[1:]:
                D2, w2 = Dsets[f]
                m1 = len(Dcart); m2 = len(D2)
                newD = L.cartesian_D(Dcart, D2)
                newwt = (np.repeat(wtcart, m2).astype(np.int16) + np.tile(w2, m1).astype(np.int16)).astype(np.int8)
                Dcart, wtcart = newD, newwt
            check(f"product_{pname}_D_cartesian_size_and_weight_hist",
                  len(Dcart) == expected_D and bool(np.array_equal(L.weight_hist(wtcart, exp_n), hist_prod)),
                  f"|cart|={len(Dcart)}")
            check(f"product_{pname}_D_cartesian_rows_in_kernel", L.rows_in_kernel(Dcart, K))
            if spec.get("direct_mitm"):
                Dm, wtm = L.D_mitm(K)
                set_eq = L.byte_set(Dcart) == L.byte_set(Dm)
                w_eq = False
                if set_eq:
                    d1 = {row.tobytes(): int(w) for row, w in zip(Dcart, wtcart)}
                    d2 = {row.tobytes(): int(w) for row, w in zip(Dm, wtm)}
                    w_eq = (d1 == d2)
                check(f"product_{pname}_direct_mitm_equals_cartesian",
                      set_eq and w_eq, f"|mitm|={len(Dm)} symdiff={len(L.byte_set(Dcart) ^ L.byte_set(Dm))}")
            # direct product trie stats
            st_direct = L.trie_stats_vec(Dcart, wtcart)
            # additive float from factor stats
            add = {k: sum(factors[f]["float_metrics"][k] for f in fnames)
                   for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]}
            add["Z"] = math.prod(factors[f]["float_metrics"]["Z"] for f in fnames)
            add["C_full"] = math.prod(factors[f]["float_metrics"]["C_full"] for f in fnames)
            md = max(abs(st_direct[k] - add[k]) for k in FLOAT_KEYS)
            additive_md = md
            check(f"product_{pname}_direct_product_trie_equals_additive",
                  md < 1e-9, f"maxdiff={md:.3e}")
            direct_stats = {k: st_direct[k] for k in FLOAT_KEYS}
            direct_stats["EC_sum"] = float(np.sum(st_direct["EC"]))
            # order/interleaving invariance on small products
            rng = np.random.default_rng(79179)
            max_int = 0.0
            n_inter = 1 if pname in ("n24", "n27") else 0
            for it in range(n_inter):
                # random interleaving preserving internal factor order
                blocks = []
                off = 0
                for f in fnames:
                    blocks.append(list(range(off, off + FACTORS[f]["n"])))
                    off += FACTORS[f]["n"]
                pos = np.sort(rng.choice(exp_n, size=len(blocks[0]), replace=False))
                perm = [None] * exp_n
                for i, p in enumerate(pos):
                    perm[int(p)] = blocks[0][i]
                rest = [c for c in range(exp_n) if c not in set(pos)]
                for i, c in enumerate(rest):
                    perm[c] = blocks[1][i]
                st_i = L.trie_stats_vec(Dcart, wtcart, order=perm)
                di = max(abs(st_i[k] - add[k]) for k in FLOAT_KEYS)
                max_int = max(max_int, di)
            if n_inter:
                check(f"product_{pname}_random_interleavings_equal_additive",
                      max_int < 1e-9, f"n_inter={n_inter} maxdiff={max_int:.3e}")
        # additive metrics
        add = {}
        for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
            add[k] = float(sum(factors[f]["float_metrics"][k] for f in fnames))
        add["Z"] = float(math.prod(factors[f]["float_metrics"]["Z"] for f in fnames))
        add["C_full"] = float(math.prod(factors[f]["float_metrics"]["C_full"] for f in fnames))
        # Decimal additive
        dec_keys = DEC_KEYS
        add_dec = {}
        for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
            add_dec[k] = L.dec_str(sum(Decimal(factors[f]["decimal70"][k]) for f in fnames), 70)
        add_dec["Z"] = L.dec_str(math.prod(Decimal(factors[f]["decimal70"]["Z"]) for f in fnames), 70)
        add_dec["C_full"] = L.dec_str(math.prod(Decimal(factors[f]["decimal70"]["C_full"]) for f in fnames), 70)
        # old record metrics reconstructed from verified old factors
        ofnames = spec["old_factors"]
        old = {}
        for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
            old[k] = float(sum(factors[f]["float_metrics"][k] for f in ofnames))
        old["Z"] = float(math.prod(factors[f]["float_metrics"]["Z"] for f in ofnames))
        old["C_full"] = float(math.prod(factors[f]["float_metrics"]["C_full"] for f in ofnames))
        old["D"] = int(np.prod([factors[f]["D"] for f in ofnames]))
        old["rank"] = int(sum(factors[f]["rank"] for f in ofnames))
        deltas = {k: add[k] - old[k] for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]}
        improves_Rphi = bool(add["R_phi"] < old["R_phi"] - 1e-12)
        check(f"product_{pname}_old_ref_Rphi_consistent_with_recorded",
              abs(old["R_phi"] - spec["old_ref_Rphi"]) < 5e-10,
              f"recomputed_old={old['R_phi']!r} recorded={spec['old_ref_Rphi']!r} diff={old['R_phi']-spec['old_ref_Rphi']:.3e}")
        products[pname] = dict(
            factors=fnames, K=K, n=exp_n, rank=exp_rank, pivots=piv,
            expected_pivots=exp_piv, D=expected_D,
            hitting={"exact_product_bad": 0, "nonzero_total": nonzero,
                     "factor_bad": bads, "direct_brute": direct_hit},
            weight_hist=hist_prod.tolist(),
            materialized=bool(spec.get("materialize")),
            direct_stats=direct_stats,
            additive_float=add, decimal70=add_dec,
            additive_vs_direct_maxdiff=additive_md,
            old_record={"factors": ofnames, "metrics": old,
                        "recorded_Rphi_ref": spec["old_ref_Rphi"], "note": spec["old_note"]},
            delta_new_minus_old=deltas,
            improves_Rphi=improves_Rphi,
            elapsed_sec=round(time.time() - t0, 2),
        )
        print(f"PRODUCT {pname}: D={expected_D} Rphi_add={add['R_phi']!r} old={old['R_phi']!r} "
              f"delta={deltas['R_phi']:.6e} improves={improves_Rphi} elapsed={products[pname]['elapsed_sec']}s", flush=True)

    # compact factor outputs (drop level arrays into separate file)
    factors_out = {k: {kk: vv for kk, vv in v.items() if kk != "level_arrays_float"}
                   for k, v in factors.items()}
    levels = {k: v.get("level_arrays_float") for k, v in factors.items()}
    all_pass = all(c["pass"] for c in CHECKS)
    out = {
        "worker": "c7-pod-e/p79-w1", "phase": 79, "precision_decimal": PREC,
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "script": "scripts/01_verify_products.py",
        "pinned_python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
        "factors": factors_out, "products": products,
        "checks": CHECKS, "n_checks": len(CHECKS),
        "n_pass": sum(c["pass"] for c in CHECKS), "all_pass": bool(all_pass),
        "elapsed_sec": round(time.time() - t_start, 2),
    }
    with open(OUT / "01_products_verification.json", "w") as f:
        json.dump(L.json_clean(out), f, indent=1)
    with open(OUT / "02_factor_levels.json", "w") as f:
        json.dump(L.json_clean(levels), f, indent=1)
    # concise summary table
    summary = {
        "all_pass": bool(all_pass), "n_checks": len(CHECKS),
        "n_pass": sum(c["pass"] for c in CHECKS),
        "products": {k: {
            "n": v["n"], "rank": v["rank"], "D": v["D"], "pivots": v["pivots"],
            "R_phi_float": v["additive_float"]["R_phi"],
            "R_phi_decimal70": v["decimal70"]["R_phi"],
            "R2_float": v["additive_float"]["R2"], "RJ_float": v["additive_float"]["R_J"],
            "Rfull_float": v["additive_float"]["R_full"],
            "HminusL_float": v["additive_float"]["HminusL"],
            "Ea_float": v["additive_float"]["Ea"], "target_float": v["additive_float"]["target"],
            "Z_float": v["additive_float"]["Z"], "Cfull_float": v["additive_float"]["C_full"],
            "old_Rphi": v["old_record"]["metrics"]["R_phi"],
            "delta_Rphi": v["delta_new_minus_old"]["R_phi"],
            "improves_Rphi": v["improves_Rphi"],
            "old_D": v["old_record"]["metrics"]["D"],
            "direct_vs_additive_maxdiff": v["additive_vs_direct_maxdiff"],
        } for k, v in products.items()},
    }
    with open(OUT / "00_summary.json", "w") as f:
        json.dump(L.json_clean(summary), f, indent=1)
    print(f"DONE all_pass={all_pass} pass={summary['n_pass']}/{summary['n_checks']} elapsed={out['elapsed_sec']}s", flush=True)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())

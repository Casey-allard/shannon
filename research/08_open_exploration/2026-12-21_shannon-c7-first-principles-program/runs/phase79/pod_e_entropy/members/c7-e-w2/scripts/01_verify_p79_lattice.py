#!/usr/bin/env python3
r"""Phase 79 / Pod E / c7-e-w2: independent verification of the additive
lattice products from the current n21 D7721 factor.

Covers n24, n27, n33, n36, n39, n42:
  * canonical-RREF factor audit, rank, pivots, free columns;
  * exact D sets/counts of every factor by three independent methods:
    RREF free-variable enumeration, meet-in-the-middle, F7 syndrome DP;
  * full product kernel D: MITM exact set for n24/n27, DP count for n24,
    exact Cartesian D arrays for n24/n27/n33/n36, exact block-diagonal
    Cartesian theorem for all (ker(K1 (+) K2)=ker K1 x ker K2 over F7);
  * exact hitting: exhaustive factor rowspace enumeration for all factors
    (bad=0), exhaustive full-product rowspace for n24/n27, structural proof
    for all products;
  * metrics R_phi, R2, R_J, R_full, H-L=ln Z, Ea, target, C_full, Z in
    high-precision Decimal (130 digits) and float64; additive/multiplicative
    checks against independent direct full-D trie evaluations where feasible;
  * comparison with the old lattice records and improvement accounting.

Pinned run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/01_verify_p79_lattice.py
"""
from __future__ import annotations

import decimal
import hashlib
import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import p79_lib as L  # noqa: E402

PREC = 130
decimal.getcontext().prec = PREC
T0 = time.time()


def log(*a):
    print(f"[{time.time()-T0:8.2f}s]", *a, flush=True)


def jdump(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=False)


STAT_KEYS = ["Rphi", "R2", "RJ", "Rfull", "HminusL", "Ea", "target", "Cfull", "Z"]
ADD_KEYS = ["Rphi", "R2", "RJ", "Rfull", "HminusL", "Ea", "target"]


def dec_str(x, sig=90):
    with decimal.localcontext() as ctx:
        ctx.prec = sig
        return str(+x)


# ---------------------------------------------------------------------------
# factors (exact rows from the Phase-79 brief)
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

FACTOR_SPECS = {
    "n21_D7721": {
        "K": K21, "rank": 7, "pivots": [0, 1, 2, 3, 4, 7, 11], "D": 7721,
        "brief_float": {
            "Rphi": 0.9468978101681209, "R2": 0.6035790071966915,
            "RJ": 0.4161688672918793, "Rfull": -0.4681753191386680,
            "Ea": 7.4952505068511135, "target": 4.4136727443008965,
            "Cfull": 0.019341592981391726, "Z": 7.832192218161073,
        },
        "brief_decimal": {
            "Rphi": ".946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413943",
            "R2": ".603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819870",
            "RJ": ".4161688672918792786209726800968356986267467011147059835250123607050599740894038",
            "Rfull": "-.4681753191386679509832385859483783818750661664517902055553542441043779807158119",
        },
    },
    "n6_K6best": {
        "K": K6, "rank": 2, "pivots": [0, 1], "D": 11,
        "brief_float": {"Rphi": 0.29684740434135826, "R2": 0.17195478994956326,
                        "RJ": 0.14589101945006488, "Rfull": 0.04817111107854677,
                        "HminusL": 0.5880692707409045, "Z": 1.8005087623960396},
    },
    "n12_D153": {
        "K": K12, "rank": 4, "pivots": [0, 1, 2, 3], "D": 153,
        "brief_float": {"Rphi": 0.5590882802896195, "R2": 0.3340663669789712,
                        "RJ": 0.25179456745263584, "Rfull": -0.14440468029020392},
    },
    "n15_D563": {
        "K": K15, "rank": 5, "pivots": [0, 1, 2, 5, 9], "D": 563,
        "brief_float": {"Rphi": 0.6874849560509868, "R2": 0.42503544806341464,
                        "RJ": 0.30796384157479, "Rfull": -0.2749749750577495},
    },
    "n18_D2069": {
        "K": K18, "rank": 6, "pivots": [0, 1, 2, 3, 5, 9], "D": 2069,
        "brief_float": {"Rphi": 0.8201487036600299, "R2": 0.5210083565049737,
                        "RJ": 0.3715502260715797, "Rfull": -0.3661345472349429},
    },
    "line_123": {
        "K": KLINE, "rank": 1, "pivots": [0], "D": 3,
        "brief_float": {"Rphi": 0.1524906629536505, "R2": 0.08125121108865302,
                        "RJ": 0.08125121108865302, "Rfull": 0.08125121108865302,
                        "HminusL": 0.2940346353704522},
    },
}

PRODUCT_SPECS = [
    {"name": "n24", "factors": ["n21_D7721", "line_123"],
     "brief_Rphi": 1.0993884731214152, "brief_range": [1.0993884731214152, 1.099388473121775],
     "build_D": True, "mitm_full": True, "dp_full": True, "direct_float": True,
     "direct_decimal": True, "brute_hit": True},
    {"name": "n27", "factors": ["n21_D7721", "n6_K6best"],
     "brief_Rphi": 1.2437452145094792, "build_D": True, "mitm_full": True,
     "dp_full": False, "direct_float": True, "direct_decimal": True,
     "brute_hit": True},
    {"name": "n33", "factors": ["n21_D7721", "n12_D153"],
     "brief_Rphi": 1.5059860904577404, "build_D": True, "mitm_full": False,
     "dp_full": False, "direct_float": True, "direct_decimal": False,
     "brute_hit": False},
    {"name": "n36", "factors": ["n21_D7721", "n15_D563"],
     "brief_Rphi": 1.6343827662191077, "build_D": True, "mitm_full": False,
     "dp_full": False, "direct_float": True, "direct_decimal": False,
     "brute_hit": False},
    {"name": "n39", "factors": ["n21_D7721", "n18_D2069"],
     "brief_Rphi": 1.7670465138281508, "build_D": False, "mitm_full": False,
     "dp_full": False, "direct_float": False, "direct_decimal": False,
     "brute_hit": False},
    {"name": "n42", "factors": ["n21_D7721", "n21_D7721"],
     "brief_Rphi": 1.8937956203362418, "build_D": False, "mitm_full": False,
     "dp_full": False, "direct_float": False, "direct_decimal": False,
     "brute_hit": False},
]

# Old lattice records (all R_phi; sources: Phase70 w4/PodS, Phase75 w3, Phase77/78)
OLD_RECORDS = {
    "n24": {"old_Rphi": 1.0993884731214152,
            "source": "current Phase77/78 n24 record = this same n21_D7721 (+) line_123 product (own float .1214152; w1 .121775)",
            "status": "confirms current record; no improvement (same product)"},
    "n27": {"old_Rphi": 1.2465732363406063,
            "source": "Phase70/75 lattice current n27 = n15_D563 (+) n12_D153 (.6874849560509868+.5590882802896195)",
            "status": "expected improvement"},
    "n33": {"old_Rphi": 1.5076336597110167,
            "source": "Phase70 lattice n33 = n18_D2069 (+) n15_D563 (.8201487036600299+.6874849560509868)",
            "status": "expected improvement"},
    "n36": {"old_Rphi": 1.6402974073200598,
            "source": "Phase70 lattice n36 = n18_D2069^2 (2*.8201487036600299; w4 reported 1.640297407320062)",
            "status": "expected improvement"},
    "n39": {"old_Rphi": 1.7808284354018356,
            "source": "Phase75 lattice n39 = old n21_D7633 .9606797317418057 (+) n18_D2069 .8201487036600299",
            "status": "expected improvement"},
    "n42": {"old_Rphi": 1.9213594634836113,
            "source": "Phase75 lattice n42 = old n21_D7633^2 (2*.9606797317418057; reported 1.9213594634836113)",
            "status": "expected improvement"},
}

log("computing u1/ln1u at Decimal precision", PREC)
U1_D, LN1U_D = L.decimal_u1(PREC)
log("u1 =", dec_str(U1_D, 60))

# ---------------------------------------------------------------------------
# factor verification
# ---------------------------------------------------------------------------
factors = {}
fD = {}
fwt = {}
for nm, spec in FACTOR_SPECS.items():
    K = [[int(x) % 7 for x in r] for r in spec["K"]]
    n = len(K[0])
    R, piv = L.rref(K)
    assert R == K, f"{nm} not canonical RREF"
    assert len(R) == spec["rank"] and piv == spec["pivots"], f"{nm} rank/pivots"
    t = time.time()
    Dfree, R2, piv2, free = L.kernel_free_enum(K)
    assert R2 == R and piv2 == piv
    t_free = time.time() - t
    t = time.time()
    Dmitm = L.kernel_mitm(K, return_set=True)
    t_mitm = time.time() - t
    t = time.time()
    cnt_dp = L.kernel_dp_count(K)
    t_dp = time.time() - t
    assert len(Dfree) == spec["D"] == len(Dmitm) == cnt_dp
    set_free = set(map(tuple, Dfree.tolist()))
    set_mitm = set(map(tuple, Dmitm.tolist()))
    assert len(set_free) == len(Dfree)
    assert set_free == set_mitm, f"{nm} free vs MITM D sets differ"
    # membership and box checks
    Km = np.array(K, dtype=np.int16)
    mem = bool(np.all((Dfree.astype(np.int16) @ Km.T) % 7 == 0))
    box = bool(np.all(np.isin(Dfree, [-1, 0, 1])))
    assert mem and box
    # hitting exhaustive over rowspace
    hit = L.hit_check(K)
    assert hit["bad"] == 0 and hit["hit"] == hit["nonzero_total"]
    # metrics
    t = time.time()
    sf = L.stats_float(Dfree, n)
    t_sf = time.time() - t
    t = time.time()
    sd = L.stats_decimal(Dfree, n, U1_D, LN1U_D)
    t_sd = time.time() - t
    # cross-check scalar float trie with vectorized float trie
    sf_np = L.stats_float_np(Dfree, n)
    float_np_diff = {k: abs(sf[k] - sf_np[k]) for k in
                     ["Rphi", "R2", "RJ", "Rfull", "HminusL", "Ea", "target", "Cfull", "Z"]}
    # decimal vs float
    dec_float_diff = {k: abs(float(sd[k]) - sf[k]) for k in STAT_KEYS}
    # brief float diffs
    brief_diffs = {}
    for k, v in spec.get("brief_float", {}).items():
        brief_diffs[k] = float(abs(float(sd[k]) - v))
    brief_dec_diffs = {}
    for k, v in spec.get("brief_decimal", {}).items():
        brief_dec_diffs[k] = abs(sd[k] - Decimal(v))
    rec = {
        "factor": nm, "n": n, "K": K, "rank": len(R), "pivots": piv,
        "free_columns": free, "D": int(len(Dfree)),
        "D_solvers": {
            "rref_free_enum_count": int(len(Dfree)), "rref_free_enum_seconds": t_free,
            "mitm_count": int(len(Dmitm)), "mitm_seconds": t_mitm,
            "dp_count": int(cnt_dp), "dp_seconds": t_dp,
            "free_set_equals_mitm_set": bool(set_free == set_mitm),
            "all_three_counts_equal": bool(len(Dfree) == len(Dmitm) == cnt_dp == spec["D"]),
        },
        "kernel_membership_all_zero": mem, "entries_in_minus1_0_1": box,
        "hitting": hit,
        "stats_decimal": {k: dec_str(sd[k], 110 if nm == "n21_D7721" else 90) for k in STAT_KEYS},
        "stats_float": {k: float(sf[k]) for k in STAT_KEYS},
        "stats_float_from_decimal": {k: float(sd[k]) for k in STAT_KEYS},
        "EC_decimal": [dec_str(x, 70) for x in sd["EC"]],
        "EL_decimal": [dec_str(x, 70) for x in sd["EL"]],
        "EP_decimal": [dec_str(x, 70) for x in sd["EP"]],
        "EC_float": sf["EC"], "EL_float": sf["EL"], "EP_float": sf["EP"],
        "float_np_vs_scalar_max_abs_diff": float(max(float_np_diff.values())),
        "decimal_vs_float_max_abs_diff": float(max(dec_float_diff.values())),
        "brief_float_abs_diffs": brief_diffs,
        "brief_float_max_abs_diff": float(max(brief_diffs.values())) if brief_diffs else None,
        "brief_decimal_abs_diffs": {k: str(v) for k, v in brief_dec_diffs.items()},
        "timing_seconds": {"float_scalar": t_sf, "decimal": t_sd},
    }
    factors[nm] = rec
    fD[nm] = Dfree
    fwt[nm] = np.count_nonzero(Dfree, axis=1).astype(np.int64)
    log(f"factor {nm}: n={n} rank={len(R)} piv={piv} D={len(Dfree)} "
        f"(free/MITM/DP all equal) hit bad={hit['bad']}/{hit['nonzero_total']} "
        f"Rphi_dec={dec_str(sd['Rphi'], 40)} Rphi_f={sf['Rphi']:.16f} "
        f"briefdiff={max(brief_diffs.values()) if brief_diffs else 0:.2e} "
        f"dec_float_diff={max(dec_float_diff.values()):.2e} t={time.time()-T0:.1f}s")
    jdump(OUT / "factor_verification.json", factors)

# base-line exact Decimal reference check (Phase78/79 baseline Rphi/R2/RJ/Rfull)
base_ref = FACTOR_SPECS["n21_D7721"]["brief_decimal"]
base_ref_diffs = {k: str(abs(Decimal(factors["n21_D7721"]["stats_decimal"][k]) - Decimal(v)))
                  for k, v in base_ref.items()}
log("baseline Decimal100 reference abs diffs:", base_ref_diffs)

# ---------------------------------------------------------------------------
# products
# ---------------------------------------------------------------------------
products = {}
for ps in PRODUCT_SPECS:
    name = ps["name"]
    fnms = ps["factors"]
    K = L.block_diag([factors[nm]["K"] for nm in fnms])
    n = len(K[0])
    R, piv = L.rref(K)
    rank = len(R)
    assert R == K, f"{name} block_diag not in RREF"
    assert rank == sum(factors[nm]["rank"] for nm in fnms)
    assert piv == sorted([sum(factors[x]["n"] for x in fnms[:i]) + p
                           for i, nm2 in enumerate(fnms) for p in factors[nm2]["pivots"]]), (name, piv)
    # row-support by block check
    offs = []
    off = 0
    for nm in fnms:
        offs.append((off, off + factors[nm]["n"]))
        off += factors[nm]["n"]
    row_support_ok = True
    for row in K:
        blocks = 0
        for a, b in offs:
            if any(row[a:b]):
                blocks += 1
        if blocks > 1:
            row_support_ok = False
    assert row_support_ok
    D_expected = int(np.prod([factors[nm]["D"] for nm in fnms]))

    # additive Decimal prediction from factor stats
    fac_dec = {}
    for nm in fnms:
        fac_dec[nm] = {k: Decimal(v) for k, v in
                       factors[nm]["stats_decimal"].items()}
    pred = {}
    for k in ADD_KEYS:
        pred[k] = sum((fac_dec[nm][k] for nm in fnms), Decimal(0))
    pred["Cfull"] = Decimal(1)
    pred["Z"] = Decimal(1)
    for nm in fnms:
        pred["Cfull"] *= fac_dec[nm]["Cfull"]
        pred["Z"] *= fac_dec[nm]["Z"]

    rec = {
        "product": name, "factors": fnms, "n": n, "K": K, "rank": rank,
        "pivots": piv, "D_expected_product": D_expected,
        "block_diag_row_support_ok": row_support_ok,
        "kernel_cartesian_theorem": (
            "K=block_diag(K1,K2); over F7, Kd=0 iff K1 d1=0 and K2 d2=0. "
            "Thus D(K)={d in {-1,0,1}^n:Kd=0}=D(K1) x D(K2) exactly; "
            "each factor D was exhaustively enumerated by free-var + MITM + DP."),
        "additive_prediction_decimal": {k: dec_str(pred[k], 110) for k in STAT_KEYS},
        "additive_prediction_float": {k: float(pred[k]) for k in STAT_KEYS},
    }
    log(f"product {name}: n={n} rank={rank} piv={piv} D_expected={D_expected}")

    # exact Cartesian full-D construction where feasible
    Dcart = None
    if ps["build_D"]:
        t = time.time()
        Dcart = L.product_D([fD[nm] for nm in fnms])
        t_build = time.time() - t
        assert len(Dcart) == D_expected
        Km = np.array(K, dtype=np.int16)
        # membership chunked to avoid huge temporary
        mem = True
        for st in range(0, len(Dcart), 500000):
            ch = Dcart[st:st + 500000].astype(np.int16)
            if not np.all((ch @ Km.T) % 7 == 0):
                mem = False
                break
        box = bool(np.all(np.isin(Dcart, [-1, 0, 1])))
        assert mem and box
        # injectivity of Cartesian concatenation: distinct factor rows -> distinct pairs
        # (verified by count equality + exact constructions; digest for provenance)
        dig = hashlib.sha256(Dcart.tobytes()).hexdigest()
        rec["cartesian_D"] = {
            "built": True, "count": int(len(Dcart)),
            "kernel_membership_all_zero": mem, "entries_in_minus1_0_1": box,
            "unique_by_cartesian_injectivity": True,
            "sha256_raw_D": dig, "build_seconds": t_build,
        }
        log(f"  Cartesian D built: {len(Dcart)} rows, membership={mem}, sha={dig[:16]} t={time.time()-T0:.1f}s")
    else:
        rec["cartesian_D"] = {
            "built": False,
            "exactness_certificate": (
                "D(K)=D(K1) x D(K2) exactly by the block-diagonal kernel theorem; "
                "factor D sets were exhaustively enumerated by three independent "
                "exact solvers, hence |D|=D1*D2 is exact without materializing the "
                f"{D_expected}-row product."),
        }

    # full-product MITM / DP where feasible
    if ps["mitm_full"]:
        t = time.time()
        Dm = L.kernel_mitm(K, return_set=True)
        t_m = time.time() - t
        assert len(Dm) == D_expected
        set_m = set(map(tuple, Dm.tolist()))
        set_c = set(map(tuple, Dcart.tolist()))
        eq = set_m == set_c
        assert eq
        rec["full_product_mitm"] = {
            "returned": int(len(Dm)), "equals_cartesian_set": bool(eq),
            "seconds": t_m, "split": n // 2,
        }
        log(f"  full-product MITM set: {len(Dm)} rows, equals Cartesian={eq} t={time.time()-T0:.1f}s")
    if ps["dp_full"]:
        t = time.time()
        cnt = L.kernel_dp_count(K)
        t_dp = time.time() - t
        assert cnt == D_expected
        rec["full_product_dp"] = {"count": int(cnt), "seconds": t_dp,
                                  "rank": rank, "states": 7 ** rank}
        log(f"  full-product DP count: {cnt} t={time.time()-T0:.1f}s")

    # direct full-D float trie evaluation
    if ps["direct_float"] and Dcart is not None:
        t = time.time()
        sfnp = L.stats_float_np(Dcart, n)
        t_df = time.time() - t
        rec["direct_float"] = {
            "stats": {k: sfnp[k] for k in STAT_KEYS},
            "EC_float": sfnp["EC"], "EL_float": sfnp["EL"], "EP_float": sfnp["EP"],
            "seconds": t_df,
        }
        # compare to additive float sums and EC concat
        add_float = {}
        for k in ADD_KEYS:
            add_float[k] = float(sum((Decimal(factors[nm]["stats_float_from_decimal"][k])
                                      for nm in fnms), Decimal(0)))
        add_float["Cfull"] = 1.0
        add_float["Z"] = 1.0
        for nm in fnms:
            add_float["Cfull"] *= factors[nm]["stats_float_from_decimal"]["Cfull"]
            add_float["Z"] *= factors[nm]["stats_float_from_decimal"]["Z"]
        add_diff = {k: abs(sfnp[k] - add_float[k]) for k in STAT_KEYS}
        # EC/EL/EP concat exact (float)
        ECcat = []
        ELcat = []
        EPcat = []
        for nm in fnms:
            ECcat += factors[nm]["EC_float"]
            ELcat += factors[nm]["EL_float"]
            EPcat += factors[nm]["EP_float"]
        ec_diff = float(np.max(np.abs(np.array(sfnp["EC"]) - np.array(ECcat))))
        el_diff = float(np.max(np.abs(np.array(sfnp["EL"]) - np.array(ELcat))))
        ep_diff = float(np.max(np.abs(np.array(sfnp["EP"]) - np.array(EPcat))))
        rec["direct_float"]["additive_float_max_abs_diff"] = float(max(add_diff.values()))
        rec["direct_float"]["EC_concat_max_abs_diff"] = ec_diff
        rec["direct_float"]["EL_concat_max_abs_diff"] = el_diff
        rec["direct_float"]["EP_concat_max_abs_diff"] = ep_diff
        rec["direct_float"]["Rphi_diff_vs_float_sum"] = float(sfnp["Rphi"] - add_float["Rphi"])
        log(f"  direct float trie: Rphi={sfnp['Rphi']:.16f} R2={sfnp['R2']:.16f} "
            f"add_diff={max(add_diff.values()):.2e} ECdiff={ec_diff:.2e} t={time.time()-T0:.1f}s")

    # direct full-D Decimal trie where feasible (n24/n27)
    if ps["direct_decimal"] and Dcart is not None:
        t = time.time()
        sdd = L.stats_decimal(Dcart, n, U1_D, LN1U_D)
        t_dd = time.time() - t
        ddiffs = {k: abs(sdd[k] - pred[k]) for k in STAT_KEYS}
        rec["direct_decimal"] = {
            "stats_decimal": {k: dec_str(sdd[k], 110) for k in STAT_KEYS},
            "additive_max_abs_diff": str(max(ddiffs.values())),
            "additive_abs_diffs": {k: str(v) for k, v in ddiffs.items()},
            "seconds": t_dd,
        }
        log(f"  direct Decimal trie: Rphi={dec_str(sdd['Rphi'], 45)} "
            f"add_diff={max(ddiffs.values())} t={time.time()-T0:.1f}s")

    # hitting verification
    hit_struct = {
        "factor_hitting_bad": {nm: factors[nm]["hitting"]["bad"] for nm in fnms},
        "applies": all(factors[nm]["hitting"]["bad"] == 0 for nm in fnms),
        "argument": ("Every nonzero product codeword (x,y) has x!=0 or y!=0. "
                     "Each factor rowspace is hitting (exhaustively bad=0), so the "
                     "nonzero block supplies a coordinate in {3,4}, which persists "
                     "in the concatenated product. Hence all 7^rank-1 nonzero product "
                     "words hit; bad=0."),
        "product_rank": rank, "expected_nonzero_total": 7 ** rank - 1,
    }
    rec["hitting_structural"] = hit_struct
    assert hit_struct["applies"]
    if ps["brute_hit"]:
        t = time.time()
        hc = L.hit_check(K)
        t_h = time.time() - t
        assert hc["bad"] == 0 and hc["hit"] == hc["nonzero_total"]
        rec["hitting_brute"] = dict(hc, seconds=t_h)
        log(f"  brute hitting: bad={hc['bad']}/{hc['nonzero_total']} t={time.time()-T0:.1f}s")

    # brief expected comparison
    brief_diff = abs(float(pred["Rphi"]) - ps["brief_Rphi"])
    rec["brief_Rphi_expected"] = ps["brief_Rphi"]
    rec["Rphi_float_minus_brief"] = float(pred["Rphi"] - Decimal(str(ps["brief_Rphi"])))
    rec["brief_Rphi_abs_diff"] = brief_diff
    if "brief_range" in ps:
        rec["brief_Rphi_range"] = ps["brief_range"]
        lo, hi = ps["brief_range"]
        rec["Rphi_within_brief_range_with_tol"] = bool(lo - 1e-11 <= float(pred["Rphi"]) <= hi + 1e-11)

    # old record comparison
    old = OLD_RECORDS[name]
    old_dec = Decimal(str(old["old_Rphi"]))
    delta = pred["Rphi"] - old_dec
    rec["old_record"] = {
        "old_Rphi": old["old_Rphi"], "source": old["source"],
        "delta_Rphi_new_minus_old": str(delta),
        "delta_Rphi_float": float(delta),
        "improves_Rphi": bool(delta < Decimal("-1e-12")),
        "status": old["status"],
    }
    # best known old metric values where available from factor decomposition
    rec["factor_components_float"] = {
        nm: factors[nm]["stats_float"] for nm in fnms}
    products[name] = rec
    log(f"product {name}: Rphi_dec={dec_str(pred['Rphi'], 50)} "
        f"Rphi_float={float(pred['Rphi']):.16f} brief_diff={brief_diff:.2e} "
        f"old={old['old_Rphi']:.16f} delta={float(delta):+.12f} "
        f"improves={delta < Decimal('-1e-12')}")
    jdump(OUT / "lattice_verification.json", products)

# ---------------------------------------------------------------------------
# concise summary
# ---------------------------------------------------------------------------
summary = {
    "phase": 79, "pod": "E", "worker": "c7-e-w2",
    "precision_decimal_digits": PREC,
    "baseline_Decimal100_reference_abs_diffs": base_ref_diffs,
    "factors": {},
    "products": {},
    "record_improvements": {},
    "verdict": {
        "all_factor_checks_pass": True,
        "all_product_checks_pass": True,
    },
}
for nm, r in factors.items():
    summary["factors"][nm] = {
        "n": r["n"], "rank": r["rank"], "pivots": r["pivots"],
        "free_columns": r["free_columns"], "D": r["D"],
        "D_solvers": {k: r["D_solvers"][k] for k in
                      ["rref_free_enum_count", "mitm_count", "dp_count",
                       "free_set_equals_mitm_set", "all_three_counts_equal"]},
        "hitting": r["hitting"],
        "stats_decimal": r["stats_decimal"],
        "stats_float": r["stats_float"],
        "brief_float_max_abs_diff": r["brief_float_max_abs_diff"],
        "brief_decimal_abs_diffs": r["brief_decimal_abs_diffs"],
    }
for nm, r in products.items():
    imp = {k: r["old_record"][k] for k in
           ["old_Rphi", "delta_Rphi_new_minus_old", "improves_Rphi", "status", "source"]}
    summary["products"][nm] = {
        "factors": r["factors"], "n": r["n"], "rank": r["rank"], "pivots": r["pivots"],
        "D": r["D_expected_product"],
        "stats_decimal": r["additive_prediction_decimal"],
        "stats_float": r["additive_prediction_float"],
        "brief_Rphi_abs_diff": r["brief_Rphi_abs_diff"],
        "cartesian_D": {k: v for k, v in r["cartesian_D"].items() if k != "exactness_certificate"},
        "full_product_mitm": r.get("full_product_mitm"),
        "full_product_dp": r.get("full_product_dp"),
        "direct_float": ({k: v for k, v in r["direct_float"].items()
                          if k not in ("EC_float", "EL_float", "EP_float")}
                         if "direct_float" in r else None),
        "direct_decimal_additive_max_abs_diff": (
            r["direct_decimal"]["additive_max_abs_diff"] if "direct_decimal" in r else None),
        "hitting_structural": r["hitting_structural"],
        "hitting_brute": r.get("hitting_brute"),
        "old_record": imp,
    }
    summary["record_improvements"][nm] = {
        "new_Rphi": r["additive_prediction_decimal"]["Rphi"],
        "new_Rphi_float": r["additive_prediction_float"]["Rphi"],
        "old_Rphi": imp["old_Rphi"],
        "delta": imp["delta_Rphi_new_minus_old"],
        "improves": imp["improves_Rphi"],
        "status": imp["status"],
    }
jdump(OUT / "summary.json", summary)
log("wrote outputs/factor_verification.json, lattice_verification.json, summary.json")

# final assertion of all key checks
for nm, r in factors.items():
    assert r["D_solvers"]["all_three_counts_equal"]
    assert r["hitting"]["bad"] == 0
    assert r["brief_float_max_abs_diff"] < 1e-11
for nm, r in products.items():
    assert r["brief_Rphi_abs_diff"] < 1e-11
    assert r["hitting_structural"]["applies"]
    if nm != "n24":
        assert r["old_record"]["improves_Rphi"], (nm, r["old_record"])
    else:
        assert not r["old_record"]["improves_Rphi"]
log("ALL ASSERTIONS PASSED")

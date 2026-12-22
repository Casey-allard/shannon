#!/usr/bin/env python3
"""Phase 94 c7-e-w5 pinned baseline / record constants and fast helpers.

K30 = blockdiag(K21_D7721, K9_KORDER_D47), pinned in PHASE94_BRIEF.
All constants are read-only references; the independent audit recomputes
everything from the pinned rows / factor rows.
"""
from __future__ import annotations

import numpy as np

# ---- pinned n30 K30 rows (PHASE94_BRIEF line 8-10) -----------------------
K21_ROWS = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
]

K9_KORDER_ROWS = [
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]

K30_ROWS = ([r + [0] * 9 for r in K21_ROWS]
            + [[0] * 21 + r for r in K9_KORDER_ROWS])

# ---- pinned claims (PHASE94_BRIEF) ---------------------------------------
CLAIMS = {
    "n": 30, "rank": 10,
    "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 23, 25],
    "D": 362887, "nonzero_words": 282475248, "bad": 0,
    "R_phi_prefix": "1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774112931",
    "R2_prefix": "0.74633557298904251316943523856821236773962419485877234394266931589585567224557010704874142100868705194096096787520384449085505432455153847215833413105581984609153265506411091945744",
    "R_J_prefix": "0.50337832100497335686849575435897692431976772713105579715851206427060358212118026790121164052017756874584860233999591792497150846471590444335655681210082006809145734675828363601896",
    "R_full_prefix": "-0.59269856197434649972474005178229465257900835623812719941882079768815351726750977927873042183774958743023175682937880381771722450296956972676364201753188500921057719727197499812433",
    "HminusL_prefix": "2.94034635370452191066314219371390987833471469544154107382444513779084173140105972347518518532551716389929531942223751717563249437237040150551201415540488798539366939080428829813275",
    "D_digest": "b804b2de81b56d5147dc3bc70998f31a31d03e47309c2d2e4f9304027168ea71",
}

F21_CLAIMS = {"n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 4, 7, 11], "D": 7721,
              "nonzero_words": 823542, "bad": 0,
              "R_phi_prefix": "0.94689781016811920848"}
F9_CLAIMS = {"n": 9, "rank": 3, "pivots": [0, 2, 4], "D": 47,
             "nonzero_words": 342, "bad": 0,
             "R_phi_prefix": "0.4189652872167109784",
             "R2_prefix": "0.14275656579235101056"}

# ---- records / propagation references ------------------------------------
N30_RECORD_DEC = (
    "1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774112931"
)
N51_RECORD_DEC = (
    "2.31276090755294939537313375949984678384275532814367914926508748444973806208703612124732605854061991402406532767942718619737214755356422455930392345401570881690221254551992573318685"
)
N48_RECORD_DEC = (
    "2.18601180104485835274682174521658027509676337614494616938991587022745599721356165278794758623331734857394790313547209080269093831428902549143231955655789047717800981289333253827099"
)
N54_RECORD_DEC = (
    "2.45288390062585362263123239790223567807751675570838280005952385895102617922422868464578661389961037298034290995196848799900937736104157236900684326513677580337299265769486313752935"
)
N57_BEST_ADDITIVE_DEC = (
    "2.58128057638722473635953378886216823448059347208837979835612744053116954547643746212806979370034432937990569575785684366142179717671577219130146808751935051627217650687226134368922"
)
N60_BEST_ADDITIVE_DEC = (
    "2.71394432399626658282592769728667565193120710833610710208968905703510515168921762281733313019993905125075662046178574374698976906497153353720056810021867122580059932895410078125676"
)

# n30 target composed with basic blocks (threshold analysis values)
BASIC_BLOCKS = (3, 6, 9, 12, 15, 18, 21)


def box_chunk(start, end, nn):
    """Return rows start..end-1 of the {-1,0,1}^nn box in base-3 order."""
    idx = np.arange(start, end, dtype=np.int64)
    x = idx.copy()
    out = np.empty((end - start, nn), dtype=np.int8)
    for j in range(nn - 1, -1, -1):
        out[:, j] = (x % 3).astype(np.int8) - 1
        x //= 3
    return out


def _base7_int32(S):
    r = S.shape[1]
    codes = np.zeros(S.shape[0], dtype=np.int64)
    for j in range(r):
        codes = codes * 7 + S[:, j]
    return codes.astype(np.int32)


def build_D_mitm_fast(K, split_left=None, chunk=1_000_000):
    """Exact D via meet-in-the-middle syndrome matching on {-1,0,1}^n.

    Memory-efficient chunked version: stores only right-syndrome base-7
    codes (int32) and an argsort order; left/right box vectors are generated
    chunk-wise.  Float32 BLAS matmul is exact here because all products and
    partial sums are small integers (<= 90 < 2**24).
    """
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    nl = n // 2 if split_left is None else int(split_left)
    nr = n - nl
    assert 0 < nl < n
    total_R = 3 ** nr
    codes_R = np.empty(total_R, dtype=np.int32)
    Kr = K[:, nl:].astype(np.float32)
    for st in range(0, total_R, chunk):
        en = min(st + chunk, total_R)
        DR = box_chunk(st, en, nr)
        sR = (DR.astype(np.float32) @ Kr.T).astype(np.int64) % 7
        codes_R[st:en] = _base7_int32(sR)
    order = np.argsort(codes_R, kind="stable")
    sorted_R = codes_R[order]
    total_L = 3 ** nl
    Kl = K[:, :nl].astype(np.float32)
    out_blocks = []
    for st in range(0, total_L, chunk):
        en = min(st + chunk, total_L)
        DL = box_chunk(st, en, nl)
        sL = (DL.astype(np.float32) @ Kl.T).astype(np.int64) % 7
        tL = _base7_int32((7 - sL) % 7)
        lo = np.searchsorted(sorted_R, tL, side="left")
        hi = np.searchsorted(sorted_R, tL, side="right")
        cnt = hi - lo
        ii = np.nonzero(cnt > 0)[0]
        if len(ii) == 0:
            continue
        c = cnt[ii]
        total = int(c.sum())
        left_i = np.repeat(ii, c)
        right_pos = np.repeat(lo[ii], c)
        offs = np.repeat(np.cumsum(c) - c, c)
        right_pos = right_pos + (np.arange(total, dtype=np.int64) - offs)
        right_j = order[right_pos]
        # decode right indices in base 3
        x = right_j.astype(np.int64).copy()
        RV = np.empty((total, nr), dtype=np.int8)
        for j in range(nr - 1, -1, -1):
            RV[:, j] = (x % 3).astype(np.int8) - 1
            x //= 3
        block = np.empty((total, n), dtype=np.int8)
        block[:, :nl] = DL[left_i]
        block[:, nl:] = RV
        out_blocks.append(block)
    if not out_blocks:
        return np.zeros((0, n), dtype=np.int8)
    return np.vstack(out_blocks)


def hitting_full_n30(R, chunk=500_000):
    """Direct exhaustive hitting over all F7^10 coefficient words against K30.

    Vectorized base-7 digit enumeration + float32 BLAS codeword evaluation
    (exact: products/sums bounded by 6*30=180 << 2**24).
    """
    R = np.asarray(R, dtype=np.int64)
    r, n = R.shape
    A = R.astype(np.float32)
    total = 7 ** r
    bad_nz = 0
    bad_all = 0
    hit_words = 0
    for start in range(0, total, chunk):
        end = min(start + chunk, total)
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        dig = np.empty((end - start, r), dtype=np.int8)
        for j in range(r - 1, -1, -1):
            dig[:, j] = (x % 7).astype(np.int8)
            x //= 7
        V = (dig.astype(np.float32) @ A).astype(np.int64) % 7
        hit = np.any((V == 3) | (V == 4), axis=1)
        nh = int(np.sum(hit))
        hit_words += nh
        bad_all += (end - start) - nh
        bad_nz += int(np.sum((~hit) & (idx != 0)))
    return {
        "method": "full_base7_digits_vectorized_K30",
        "rank": r, "n": n, "total_words": int(total),
        "nonzero_words": int(total - 1), "hit_nonzero": int(hit_words),
        "bad_nonzero": int(bad_nz), "bad_including_zero": int(bad_all),
        "hitting_ok": bad_nz == 0, "exhaustive": True,
    }

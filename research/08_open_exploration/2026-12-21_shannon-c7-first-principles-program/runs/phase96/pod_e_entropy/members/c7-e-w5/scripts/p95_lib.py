#!/usr/bin/env python3
"""Phase 95 c7-e-w5 pinned baseline / record constants and fast helpers.

Targets audited in Phase 95 (c7-e-w5):
  * CURRENT n27 record = n18 D2069 (+) n9 KORDER (direct sum, natural order)
    rank 9, pivots [0,1,2,3,5,9,18,20,22], D = 97243 = 2069*47,
    R_phi = 1.23911399087673914426274184135993288820436368936666614206829564647499...
  * NEW n30 baseline (Phase94 F2 coset-mixing record)
    K30_new = [[U, K21], [K9, 0]]  (y-first: 9 K9 coords then 21 K21 coords)
    U (7x9) supported only in column 5: U[:,5] = -t*, t* = (0,0,3,0,0,6,0),
    rank 10, pivots [0,2,4,5,9,10,11,12,13,20], D = 355543 = 11*7721 + 36*7517,
    R_phi = 1.36563321956745005411152613144783130934270477276549451682642752121184...

All constants are read-only references; the independent audit recomputes
everything from the pinned rows.
"""
from __future__ import annotations

import numpy as np

P = 7

# ---- pinned factor rows (PHASE95_BRIEF lines 7-8) -----------------------
K9_KORDER_ROWS = [
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]

K18_D2069_ROWS = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]

# n21 D7721 rows (Phase94 pinned; identical to Phase94_brief / audit).
K21_ROWS = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
]

TSTAR = (0, 0, 3, 0, 0, 6, 0)

U_BASELINE = [[0] * 9 for _ in range(7)]
for _j, _v in enumerate([0, 0, 4, 0, 0, 1, 0]):  # -t* mod 7
    U_BASELINE[_j][5] = _v

# y-first: 9 K9 coords then 21 K21 coords
K30_NEW_ROWS = (
    [[int(v) % P for v in (U_BASELINE[i] + K21_ROWS[i])] for i in range(7)]
    + [[int(v) % P for v in (K9_KORDER_ROWS[i] + [0] * 21)] for i in range(3)]
)

K27_CURRENT_ROWS = (
    [[int(v) % P for v in (K18_D2069_ROWS[i] + [0] * 9)] for i in range(6)]
    + [[int(v) % P for v in ([0] * 18 + K9_KORDER_ROWS[i])] for i in range(3)]
)


def blockdiag(mats):
    ncols = sum(len(m[0]) for m in mats)
    out = []
    off = 0
    for m in mats:
        for row in m:
            nr = [0] * ncols
            for j, v in enumerate(row):
                nr[off + j] = int(v) % P
            out.append(nr)
        off += len(m[0])
    return out


# ---- pinned claims (PHASE95_BRIEF lines 10-11) --------------------------
N27_CLAIMS = {
    "n": 27, "rank": 9,
    "pivots": [0, 1, 2, 3, 5, 9, 18, 20, 22],
    "D": 97243, "nonzero_words": 40353606, "bad": 0,
    "R_phi_prefix": "1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146681108880061221287344795640826222399906062200307579236643454621346368408035713056644135701239402934061994506060708904505574060475687977207500390366935067614116044005876422544785050104350",
}

N30_CLAIMS = {
    "n": 30, "rank": 10,
    "pivots": [0, 2, 4, 5, 9, 10, 11, 12, 13, 20],
    "D": 355543, "nonzero_words": 282475248, "bad": 0,
    "R_phi_prefix": "1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050906680662375217734313214606605392728556886601059",
    "R2_prefix": "0.756864098830163511350240949342598714724486021605236537051072362727437438798250253802612186373600188084960915029788547886845733994164938773734328347968338237638277983631897491279674452150808926062024966101508851346932588312942",
    "R_J_prefix": "0.50649238214025995803303501210070057570429087302626795387546273591363018093537627017322972681476545630454026275367737146760380195205509350889257784402971175661627546216143009830260851819226445306043182974308552524778631844084",
    "R_full_prefix": "-0.69079841438736540524675871261862888878903939433306774737217802958335488295939611629522402028133248301089457699006327041305373950658946263037663961648101254827623009984830447497360049699284705082292006655898877981215574193731",
    "Ea_prefix": "10.7398897575399092313371895644663450059587481830591067605232689391532694303104039803900598948193870496852821211948100338488794861523003020437271755552636828870486719030479214298793935431323699607988149045260756626807356452480",
    "target_prefix": "6.32431946821812569187679235535320581805355192457612396216418983469520962214651496108185794280504710653918737786831377069498722480369903913721472878644526338386568137791177202817744705167546083989398756014547138892538420056819",
    "Z_prefix": "18.922399020411323030148533499400959568905055262424668702201229941672696663758977300438559431117571589751073616811351510523305613064876156301950492010439974430029923424547365459452521553917459664613241",
    "C_full_prefix": "0.003575961979598349840146957899179031230722081032943172154081568103802341349792",
    "D_digest": "e4940adf60cb58d2ecd210037235c29a6b0fb619b699c8cb4612a0d7efa02aa8",
    "RREF_key16": "d267cbd65cbf2497",
}

# ---- records / propagation references ------------------------------------
N27_RECORD_DEC = N27_CLAIMS["R_phi_prefix"]
N30_RECORD_DEC = N30_CLAIMS["R_phi_prefix"]
N30_R2_DEC = N30_CLAIMS["R2_prefix"]

# current n48 = n21 D7721 (+) n27 current  (brief line 19)
N48_CURRENT_DEC = (
    "2.186011801044858352746821745216580275096763376144946169389915870227455997213561652787947586233317348573947903"
)
# current n51 = n21^2 (+) n9 (Phase94 baseline record, brief line 19)
N51_CURRENT_DEC = (
    "2.31253102973556926259560603530447869623510445954377454414804774496430975237751971991437770683621539273458084266640698974825082141796608061605121400282109962106846630427506256879993318209765841816587049511206201656629"
)
# current n57 = n21^2 (+) n15
N57_CURRENT_DEC = (
    "2.58128057638722473635953378886216823448059347208837979835612744053116954547643746212806979370034432937990569575785684366142179717671577219130146808751935051627217650687226134368922"
)
# current n60 = n21^2 (+) n18
N60_CURRENT_DEC = (
    "2.71394432399626658282592769728667565193120710833610710208968905703510515168921762281733313019993905125075662046178574374698976906497153353720056810021867122580059932895410078125676"
)
# current n24 = ? (from additive DP: n24 = n15+n9 or n18+n6; exact value from
# the additive DP in propagation script). Reference prefix from Phase94
# propagation output: n54 = 2.452883900625... = n30_old(1.365863097384830187)
# + n24 -> n24 = 1.086...; exact value recomputed by DP.
N54_CURRENT_DEC = (
    "2.45288390062585362263123239790223567807751675570838280005952385895102617922422868464578661389961037298034290995196848799900937736104157236900684326513677580337299265769486313752935"
)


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
    """Exact D = {d in {-1,0,1}^n : K d^T = 0 mod 7} via chunked MITM.

    Float32 BLAS matmul is exact here: all products/partial sums are small
    integers (<= 6*31 << 2^24).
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


def build_coset_mitm(K, target, split_left=10, chunk=1_000_000):
    """All x in {-1,0,1}^n with K x^T = target (mod 7), via MITM."""
    K = np.asarray(K, dtype=np.int64) % 7
    target = np.asarray(target, dtype=np.int64) % 7
    r, n = K.shape
    nl = int(split_left)
    nr = n - nl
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
        need_arr = (target[None, :] - sL) % 7
        need = _base7_int32(need_arr)
        lo = np.searchsorted(sorted_R, need, side="left")
        hi = np.searchsorted(sorted_R, need, side="right")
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


def hitting_full(K, chunk=500_000, method="full_base7_digits_vectorized"):
    """Direct exhaustive hitting over all F7^r coefficient words against K.

    Vectorized base-7 digit enumeration + float32 BLAS codeword evaluation
    (exact: products/sums bounded by 6*n << 2^24).
    """
    R = np.asarray(K, dtype=np.int64) % 7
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
        "method": method,
        "rank": int(r), "n": int(n), "total_words": int(total),
        "nonzero_words": int(total - 1), "hit_nonzero": int(hit_words),
        "bad_nonzero": int(bad_nz), "bad_including_zero": int(bad_all),
        "hitting_ok": bad_nz == 0, "exhaustive": True,
    }


def weight_hist_cartesian(ha, hb):
    out = {}
    for wa, ca in ha.items():
        for wb, cb in hb.items():
            out[wa + wb] = out.get(wa + wb, 0) + ca * cb
    return dict(sorted(out.items()))

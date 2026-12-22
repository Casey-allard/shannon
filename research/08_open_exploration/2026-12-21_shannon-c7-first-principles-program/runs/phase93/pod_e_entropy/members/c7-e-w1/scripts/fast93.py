#!/usr/bin/env python3
"""Phase 93 w1: exact factor-aware fast evaluators for n27 F1/F2 mixing families
and reusable exact tools (fresh code; independently checks against full trie).

F1: K' = [[K18, 0],[W, K9]], W 3x18 over F7
    D' = {(dA,dB): dA in D18, dB in T9, K9 dB = W dA}
F2: K' = [[K18, U],[0, K9]], U 6x9 over F7
    D' = {(dA,dB): dB in D9, dA in T18, K18 dA = -U dB}

R_phi(u-weight trie) factor formulas:
order A(18 coords) then B(9 coords) for F1:
  wA'(dA)=u^{wtA} Z9[W dA]; trie over D18 with weights wA' yields costs at
  levels 0..17; remaining 9-level costs average per-syndrome coset trie costs.
order B(9 coords) then A(18 coords) for F2:
  wB'(dB)=u^{wtB} Z18[-U dB]; trie over D9 (levels 0..8); remaining costs
  average per-target coset trie costs of K18 dA = t.
This is exact (up to float64 rounding) and verified against direct full-D
stats_D in 01_fast_verify93.py.
"""
from __future__ import annotations
import itertools, math, time
import numpy as np
import n27_lib91 as L

P7 = 7
U = L.U
LN1U = L.LN1U
K18 = L.K18_NP.astype(np.int64)
K9 = L.K9_NP.astype(np.int64)
D18, WT18 = L.build_D_rref(K18, 18, 6)
D9, WT9 = L.build_D_rref(K9, 9, 3)
WT18 = WT18.astype(np.int32)
WT9 = WT9.astype(np.int32)
UWT18 = (U ** WT18.astype(np.float64))
UWT9 = (U ** WT9.astype(np.float64))
B18 = float(UWT18.sum())
B9 = float(UWT9.sum())
BASE_RPHI18 = float(L.stats_D(D18, WT18, n=18)["R_phi"])
BASE_RPHI9 = float(L.stats_D(D9, WT9, n=9)["R_phi"])
BASE_RPHI27_FACTOR = BASE_RPHI18 + BASE_RPHI9

T9 = np.array(list(itertools.product((-1, 0, 1), repeat=9)), dtype=np.int8)
T9_WT = (T9 != 0).sum(axis=1).astype(np.int16)
T9_U = (U ** T9_WT.astype(np.float64))
# syndromes under K9: 3-vector -> code base7
S9 = (T9.astype(np.int16) @ K9.T.astype(np.int16)) % 7
CODE9 = (S9[:, 0].astype(np.int32) + 7 * S9[:, 1].astype(np.int32) + 49 * S9[:, 2].astype(np.int32))
ORD9 = np.argsort(CODE9, kind='stable')
SC9 = CODE9[ORD9]
CNT9 = np.bincount(CODE9, minlength=343).astype(np.int64)
ST9 = np.concatenate([[0], np.cumsum(CNT9)[:-1]]).astype(np.int64)


def enc_mod7(V):
    """Encode rows of V (m x r) over F7 into int64 codes little-endian base 7."""
    V = np.asarray(V, dtype=np.int64) % 7
    out = np.zeros(len(V), dtype=np.int64)
    mul = 1
    for j in range(V.shape[1]):
        out += V[:, j] * mul
        mul *= 7
    return out


# ---------------------------------------------------------------- generic trie
class OrderA:
    """Precomputed per-order (A/B) coset tries for F1 (9-coord cosets by K9)
    and F2 (18-coord cosets by K18)."""
    def __init__(self, oA=None, oB=None):
        self.oA = list(range(18)) if oA is None else list(oA)
        self.oB = list(range(9)) if oB is None else list(oB)
        self._build_B9()
        self._build_A18_mitm()
        self._cache_A18 = {}

    # ---- 9-coordinate cosets of K9 (for F1 B-block trie)
    def _build_B9(self):
        oB = np.asarray(self.oB, dtype=np.int64)
        T9o = T9[:, oB]
        self.Z9 = np.zeros(343)
        self.Ea9 = np.zeros(343)
        self.EP9 = np.zeros(343)
        self.EL9 = np.zeros(343)
        self.EC9 = np.zeros(343)
        self.EC9v = np.zeros((343, 9))
        self.EH9 = np.zeros(343)
        self.C2_9 = np.zeros(343)
        # For all syndromes 0..342 (some may be empty only for non-hitting C;
        # K9 is hitting so every syndrome has at least one ternary preimage? no,
        # only those in image; empty ones get Z=0 and are never referenced if
        # K9 hits -> every c has a hit coordinate, hence every syndrome has a
        # preimage in T9 because hitting implies map T9->F7^3 surjective).
        for s in range(343):
            idx = ORD9[SC9 == s] if False else ORD9[ST9[s]:ST9[s] + CNT9[s]]
            rows = T9o[idx]
            wt = T9_WT[idx]
            r = L.stats_D(rows, wt, n=9, want_levels=True)
            self.Z9[s] = r['Z']
            self.Ea9[s] = r['Ea']
            self.EP9[s] = float(np.sum(r['EP']))
            self.EL9[s] = float(np.sum(r['EL']))
            self.EC9[s] = float(np.sum(r['EC']))
            self.EC9v[s] = np.asarray(r['EC'], dtype=np.float64)
            self.EH9[s] = float(np.sum(r['EH']))
            self.C2_9[s] = r['C_full']
        assert np.all(self.Z9 > 0)

    # ---- 18-coordinate cosets of K18: MITM split 9+9
    def _build_A18_mitm(self):
        TA = np.array(list(itertools.product((-1, 0, 1), repeat=9)), dtype=np.int8)
        self.TA = TA
        SL = (TA.astype(np.int16) @ K18[:, :9].T.astype(np.int16)) % 7
        SR = (TA.astype(np.int16) @ K18[:, 9:].T.astype(np.int16)) % 7
        self.SL = SL.astype(np.int16)
        self.SR = SR.astype(np.int16)
        self.kSL = enc_mod7(SL)
        self.ordL = np.argsort(self.kSL, kind='stable')
        self.skSL = self.kSL[self.ordL]
        self.kSR = enc_mod7(SR)
        self.pow6 = np.array([7 ** i for i in range(6)], dtype=np.int64)
        self.oA_np = np.asarray(self.oA, dtype=np.int64)
        self.WTA = (TA != 0).sum(axis=1).astype(np.int32)

    def coset_A(self, tcode):
        """All ternary dA (ordered by oA) with K18 dA = t. Returns (rows, wt)."""
        tcode = int(tcode)
        tvec = np.array([(tcode // 7 ** i) % 7 for i in range(6)], dtype=np.int16)
        need = (tvec[None, :] - self.SR) % 7
        need_key = enc_mod7(need)
        lo = np.searchsorted(self.skSL, need_key, 'left')
        hi = np.searchsorted(self.skSL, need_key, 'right')
        cnt = (hi - lo).astype(np.int64)
        sel = np.nonzero(cnt > 0)[0]
        if len(sel) == 0:
            return np.zeros((0, 18), dtype=np.int8), np.zeros(0, dtype=np.int32)
        counts = cnt[sel]
        total = int(counts.sum())
        rep_r = np.repeat(sel, counts)
        starts = np.repeat(lo[sel], counts)
        cum = np.cumsum(counts) - counts
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
        left_idx = self.ordL[starts + within]
        rows = np.empty((total, 18), dtype=np.int8)
        rows[:, :9] = self.TA[left_idx]
        rows[:, 9:] = self.TA[rep_r]
        if not np.array_equal(self.oA_np, np.arange(18)):
            rows = rows[:, self.oA_np]
        wt = (self.WTA[left_idx] + self.WTA[rep_r]).astype(np.int32)
        return rows, wt

    def summary_A(self, tcode):
        """Cached normalized 18-coord coset metrics for target code."""
        s = self._cache_A18.get(tcode)
        if s is not None:
            return s
        rows, wt = self.coset_A(tcode)
        if len(rows) == 0:
            s = None
        else:
            r = L.stats_D(rows, wt, n=18, want_levels=True)
            s = dict(n=int(len(rows)), Z=float(r['Z']), Ea=float(r['Ea']),
                     EP=float(np.sum(r['EP'])), EL=float(np.sum(r['EL'])),
                     EC=float(np.sum(r['EC'])), ECv=np.asarray(r['EC'], dtype=np.float64),
                     EH=float(np.sum(r['EH'])), C2=float(r['C_full']))
        self._cache_A18[tcode] = s
        return s


_GLOBAL_ORDERS = {}


def get_order(oA=None, oB=None):
    key = (tuple(range(18)) if oA is None else tuple(oA),
           tuple(range(9)) if oB is None else tuple(oB))
    obj = _GLOBAL_ORDERS.get(key)
    if obj is None:
        obj = OrderA(key[0], key[1])
        _GLOBAL_ORDERS[key] = obj
        if len(_GLOBAL_ORDERS) > 32:
            # keep cache bounded
            for k in list(_GLOBAL_ORDERS)[:-16]:
                _GLOBAL_ORDERS.pop(k, None)
    return obj


# ---------------------------------------------------------------- F1 evaluator
def eval_F1_fast(W, orderA=None, orderB=None, want_extra=True):
    """Exact factor-aware R_phi etc for F1 mixing W (3x18)."""
    W = (np.asarray(W, dtype=np.int64) % 7)
    if W.shape != (3, 18):
        raise ValueError('W must be 3x18')
    O = get_order(orderA, orderB)
    # syndrome code s(dA) in 0..342
    S = (D18.astype(np.int64) @ W.T) % 7
    s = (S[:, 0] + 7 * S[:, 1] + 49 * S[:, 2]).astype(np.int32)
    wA = UWT18 * O.Z9[s]
    Z = float(wA.sum())
    D18o = D18[:, np.asarray(O.oA, dtype=np.int64)]
    # stats_D recomputes weights U^wt from wt, so implement trie on D18o with custom weights
    levelsA = _trie_levels(D18o, WT18, wA, 18)
    P_s = np.bincount(s, weights=wA, minlength=343) / Z
    EP = float(np.sum(levelsA['EP'])) + float(P_s @ O.EP9)
    EL = float(np.sum(levelsA['EL'])) + float(P_s @ O.EL9)
    ECfull = np.concatenate([levelsA['EC'], P_s @ O.EC9v])
    EH = float(np.sum(levelsA['EH'])) + float(P_s @ O.EH9)
    Ea = float((wA @ WT18.astype(np.float64)).sum() / Z + P_s @ O.Ea9)
    target = Ea * LN1U
    C_full = float(np.sum((wA / Z) ** 2 * O.C2_9[s]))
    out = dict(R_phi=EP - target, R2=EL - target, Ea=Ea, target=target,
               Z=Z, C_full=C_full, R_full=-math.log(C_full) - target,
               R_J=-float(np.sum(np.log(np.maximum(ECfull, 1e-300)))) - target,
               HminusL=EH - target, D_size=int(np.sum(CNT9[s])))
    return out


def _trie_levels(D, wt, weights_unnorm, n):
    """Trie level costs for rows D (m x n) with nonneg unnormalized weights.
    Mirrors stats_D formulas after normalizing by sum(weights)."""
    D = np.asarray(D, dtype=np.int8)
    w = np.asarray(weights_unnorm, dtype=np.float64)
    Z = float(w.sum())
    p = w / Z
    cat = D.astype(np.int32) + 1
    pow3 = np.array([3 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
    full = cat.astype(np.int64) @ pow3
    perm = np.argsort(full, kind='stable')
    codes = full[perm]
    rw = p[perm]
    m = len(codes)
    EP = np.zeros(n); EL = np.zeros(n); EC = np.zeros(n); EH = np.zeros(n)
    nodes = np.zeros(n, dtype=np.int64)
    div = np.array([3 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
    for lev in range(n):
        c = codes // div[lev]
        if m > 1:
            chg = np.flatnonzero(c[1:] != c[:-1]) + 1
            starts = np.concatenate(([0], chg)).astype(np.int64)
        else:
            starts = np.array([0], dtype=np.int64)
        child_codes = c[starts]
        mc = np.add.reduceat(rw, starts)
        pc = child_codes // 3
        if len(pc) > 1:
            pchg = np.flatnonzero(pc[1:] != pc[:-1]) + 1
            pstarts = np.concatenate(([0], pchg)).astype(np.int64)
        else:
            pstarts = np.array([0], dtype=np.int64)
        pidx = np.zeros(len(pc), dtype=np.int64)
        if len(pstarts) > 1:
            pidx[pstarts[1:]] = 1
        pidx = np.cumsum(pidx)
        mp = np.add.reduceat(mc, pstarts)
        ratio = mc / mp[pidx]
        Cp = np.add.reduceat(ratio * ratio, pstarts)
        Cc = np.clip(Cp, 1.0 / 7.0, 1.0)
        EP[lev] = float(np.sum(mp * L.phi_fast(Cc)))
        EL[lev] = float(np.sum(mp * (-np.log(Cc))))
        EC[lev] = float(np.sum(mp * Cc))
        with np.errstate(divide='ignore', invalid='ignore'):
            EH[lev] = float(np.sum(mc * (-np.log(np.maximum(ratio, 1e-300)))))
        nodes[lev] = len(child_codes)
    return dict(EP=EP, EL=EL, EC=EC, EH=EH, nodes=nodes, Z=Z)


# ---------------------------------------------------------------- F2 evaluator
def eval_F2_fast(Umat, orderA=None, orderB=None):
    """Exact factor-aware R_phi etc for F2 mixing U (6x9)."""
    Umat = (np.asarray(Umat, dtype=np.int64) % 7)
    if Umat.shape != (6, 9):
        raise ValueError('U must be 6x9')
    O = get_order(orderA, orderB)
    # per-dB target code: t = -U dB
    tgt = (-(D9.astype(np.int64) @ Umat.T)) % 7   # (47,6)
    tcode = enc_mod7(tgt)
    sums = []
    for tc in tcode.tolist():
        sums.append(O.summary_A(tc))
    # some targets empty -> Z18=0
    Z18 = np.array([0.0 if ss is None else ss['Z'] for ss in sums])
    wB = UWT9 * Z18
    Z = float(wB.sum())
    if Z <= 0:
        return None
    D9o = D9[:, np.asarray(O.oB, dtype=np.int64)]
    levelsB = _trie_levels(D9o, WT9, wB, 9)
    pB = wB / Z
    EP = float(np.sum(levelsB['EP'])); EL = float(np.sum(levelsB['EL']))
    ECvA = np.zeros(18); EH = float(np.sum(levelsB['EH']))
    C2 = 0.0
    Ea = float(pB @ WT9.astype(np.float64))
    for i, ss in enumerate(sums):
        if ss is None or pB[i] == 0.0:
            continue
        EP += pB[i] * ss['EP']; EL += pB[i] * ss['EL']
        ECvA += pB[i] * ss['ECv']; EH += pB[i] * ss['EH']
        Ea += pB[i] * ss['Ea']
        C2 += pB[i] ** 2 * ss['C2']
    ECfull = np.concatenate([levelsB['EC'], ECvA])
    target = Ea * LN1U
    out = dict(R_phi=EP - target, R2=EL - target, Ea=Ea, target=target,
               Z=Z, C_full=C2, R_full=(-math.log(C2) - target) if C2 > 0 else float('nan'),
               R_J=-float(np.sum(np.log(np.maximum(ECfull, 1e-300)))) - target,
               HminusL=EH - target,
               D_size=int(sum(0 if ss is None else ss['n'] for ss in sums)))
    return out


def eval_F2_full(Umat, order=None):
    """Independent full-D rebuild via MITM + stats_D (slow reference)."""
    Umat = (np.asarray(Umat, dtype=np.int64) % 7)
    # use phase91 mix91 semantics via direct enumeration for testing small
    import mix91 as M
    B = M.BaseMaps()
    r, D, wt = B.eval_F2(Umat, order=order)
    return r, D, wt


# ================================================================ optimized plan
FREE18 = [c for c in range(18) if c not in set(L.PIV18)]
FREE9 = [c for c in range(9) if c not in set(L.PIV9)]
D18_FREE = np.ascontiguousarray(D18[:, FREE18].astype(np.int64))  # (2069,12)
D9_FREE = np.ascontiguousarray(D9[:, FREE9].astype(np.int64))     # (47,6)


class TriePlan:
    """Precomputed trie grouping for fixed rows X and fixed coordinate order."""
    def __init__(self, X, order=None):
        X = np.asarray(X, dtype=np.int8)
        m, d = X.shape
        self.m, self.d = m, d
        if order is not None:
            X = X[:, np.asarray(order, dtype=np.int64)]
        cat = X.astype(np.int32) + 1
        pow3 = np.array([3 ** (d - 1 - i) for i in range(d)], dtype=np.int64)
        full = cat.astype(np.int64) @ pow3
        perm = np.argsort(full, kind='stable')
        codes = full[perm]
        self.perm = perm
        self.levels = []
        div = pow3
        for lev in range(d):
            c = codes // div[lev]
            if m > 1:
                chg = np.flatnonzero(c[1:] != c[:-1]) + 1
                starts = np.concatenate(([0], chg)).astype(np.int64)
            else:
                starts = np.array([0], dtype=np.int64)
            child_codes = c[starts]
            pc = child_codes // 3
            if len(pc) > 1:
                pchg = np.flatnonzero(pc[1:] != pc[:-1]) + 1
                pstarts = np.concatenate(([0], pchg)).astype(np.int64)
            else:
                pstarts = np.array([0], dtype=np.int64)
            pidx = np.zeros(len(pc), dtype=np.int64)
            if len(pstarts) > 1:
                pidx[pstarts[1:]] = 1
            pidx = np.cumsum(pidx)
            self.levels.append((starts, pstarts, pidx))

    def costs(self, w_perm, want_all=False):
        """w_perm: weights already in permuted row order (unnormalized ok).
        Returns (EP, EL, EC_levels, EH) where EP/EL/EH sum over d levels,
        EC_levels array len d, all linear in weights (i.e. multiplied by Z)."""
        EP = 0.0; EL = 0.0; EH = 0.0
        ECv = np.empty(self.d)
        for lev, (starts, pstarts, pidx) in enumerate(self.levels):
            mc = np.add.reduceat(w_perm, starts)
            mp = np.add.reduceat(mc, pstarts)
            ratio = mc / mp[pidx]
            Cp = np.add.reduceat(ratio * ratio, pstarts)
            Cc = np.clip(Cp, 1.0 / 7.0, 1.0)
            EP += float(np.sum(mp * L.phi_fast(Cc)))
            EL += float(np.sum(mp * (-np.log(Cc))))
            ECv[lev] = float(np.sum(mp * Cc))
            with np.errstate(divide='ignore', invalid='ignore'):
                EH += float(np.sum(mc * (-np.log(np.maximum(ratio, 1e-300)))))
        if want_all:
            return EP, EL, ECv, EH
        return EP


class F1Engine:
    """Fast canonical F1 evaluator: P (3x12) on A's free columns."""
    def __init__(self, oA=None, oB=None):
        self.O = get_order(oA, oB)
        oA = self.O.oA; oB = self.O.oB
        self.plan = TriePlan(D18, oA)
        self.oA = oA; self.oB = oB
        self.Z9 = self.O.Z9
        self.EP9 = self.O.EP9; self.EL9 = self.O.EL9
        self.EH9 = self.O.EH9; self.EC9v = self.O.EC9v
        self.Ea9 = self.O.Ea9
        self.wt_perm = WT18.astype(np.float64)[self.plan.perm]

    def eval(self, P, extra=False):
        P = np.asarray(P, dtype=np.int64) % 7
        S = (P @ D18_FREE.T) % 7
        s = (S[0] + 7 * S[1] + 49 * S[2]).astype(np.int32)
        wA = UWT18 * self.Z9[s]
        wp = wA[self.plan.perm]
        Z = float(wA.sum())
        if not extra:
            EP = self.plan.costs(wp) / Z
            P_s = np.bincount(s, weights=wA, minlength=343) / Z
            Ea = float(wA @ WT18.astype(np.float64)) / Z + float(P_s @ self.Ea9)
            target = Ea * LN1U
            return EP + float(P_s @ self.EP9) - target
        EP, EL, ECvA, EH = self.plan.costs(wp, want_all=True)
        P_s = np.bincount(s, weights=wA, minlength=343) / Z
        EP = EP / Z + float(P_s @ self.EP9)
        EL = EL / Z + float(P_s @ self.EL9)
        EH = EH / Z + float(P_s @ self.EH9)
        ECfull = np.concatenate([ECvA / Z, P_s @ self.EC9v])
        Ea = float(wA @ WT18.astype(np.float64)) / Z + float(P_s @ self.Ea9)
        target = Ea * LN1U
        C_full = float(np.sum((wA / Z) ** 2 * self.O.C2_9[s]))
        return dict(R_phi=EP - target, R2=EL - target, Ea=Ea, target=target,
                    Z=Z, C_full=C_full, R_full=-math.log(C_full) - target,
                    R_J=-float(np.sum(np.log(np.maximum(ECfull, 1e-300)))) - target,
                    HminusL=EH - target, D_size=int(np.sum(CNT9[s])))


class F2Engine:
    """Fast canonical F2 evaluator: U (6x6) on C's free columns."""
    def __init__(self, oA=None, oB=None):
        self.O = get_order(oA, oB)
        self.oA = self.O.oA; self.oB = self.O.oB
        self.plan = TriePlan(D9, self.oB)
        self.wt_perm = WT9.astype(np.float64)[self.plan.perm]
        self.B9_EP = self.O.EC9v  # placeholder not used

    def eval(self, P6, extra=False):
        P6 = np.asarray(P6, dtype=np.int64) % 7
        # target t per dB: -(D9_FREE @ P6^T)
        T = (-(D9_FREE @ P6.T)) % 7
        tcode = enc_mod7(T)
        sums = [self.O.summary_A(int(tc)) for tc in tcode.tolist()]
        Z18 = np.array([0.0 if ss is None else ss['Z'] for ss in sums])
        wB = UWT9 * Z18
        Z = float(wB.sum())
        if Z <= 0:
            return None
        wp = wB[self.plan.perm]
        if not extra:
            EP = self.plan.costs(wp) / Z
            pB = wB / Z
            Ea = float(pB @ WT9.astype(np.float64))
            EPs = 0.0
            for i, ss in enumerate(sums):
                if ss is not None and pB[i] != 0.0:
                    EPs += pB[i] * ss['EP']
                    Ea += pB[i] * ss['Ea']
            return EP + EPs - Ea * LN1U
        EP, EL, ECvB, EH = self.plan.costs(wp, want_all=True)
        pB = wB / Z
        EP = EP / Z; EL = EL / Z; EH = EH / Z
        ECvA = np.zeros(18)
        Ea = float(pB @ WT9.astype(np.float64))
        C2 = 0.0
        for i, ss in enumerate(sums):
            if ss is None or pB[i] == 0.0:
                continue
            EP += pB[i] * ss['EP']; EL += pB[i] * ss['EL']
            ECvA += pB[i] * ss['ECv']; EH += pB[i] * ss['EH']
            Ea += pB[i] * ss['Ea']
            C2 += pB[i] ** 2 * ss['C2']
        ECfull = np.concatenate([ECvB / Z, ECvA])
        target = Ea * LN1U
        return dict(R_phi=EP - target, R2=EL - target, Ea=Ea, target=target,
                    Z=Z, C_full=C2, R_full=(-math.log(C2) - target) if C2 > 0 else float('nan'),
                    R_J=-float(np.sum(np.log(np.maximum(ECfull, 1e-300)))) - target,
                    HminusL=EH - target,
                    D_size=int(sum(0 if ss is None else ss['n'] for ss in sums)))


# ================================================================ 11-dim effective F1
# Exact relation on D18: free coordinate 9 equals free coordinate 5 for every
# ternary kernel row (rank(span D18_free)=11 not 12).  Hence W column free9 is
# redundant; absorb it into free5 and search Q in F7^{3x11}.
FREE18_RED = [FREE18[j] for j in [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11]]
D18_RED = np.ascontiguousarray(D18_FREE[:, [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11]])
assert np.array_equal(D18_FREE[:, 9], D18_FREE[:, 5])


def P12_from_Q11(Q):
    Q = np.asarray(Q, dtype=np.int64) % 7
    P = np.zeros((3, 12), dtype=np.int64)
    cols = [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11]
    P[:, cols] = Q
    # Original P with P5 such that sum P5+P9 = Q5: choose P9=0, P5=Q5
    return P


class F1Engine11:
    """F1 evaluator over effective 11 free columns Q (3x11)."""
    def __init__(self, oA=None, oB=None):
        self.O = get_order(oA, oB)
        self.plan = TriePlan(D18, self.O.oA)
        self.oA = self.O.oA; self.oB = self.O.oB
        self.Z9 = self.O.Z9; self.EP9 = self.O.EP9; self.EL9 = self.O.EL9
        self.EH9 = self.O.EH9; self.EC9v = self.O.EC9v; self.Ea9 = self.O.Ea9

    def eval(self, Q, extra=False):
        Q = np.asarray(Q, dtype=np.int64) % 7
        S = (Q @ D18_RED.T) % 7
        s = (S[0] + 7 * S[1] + 49 * S[2]).astype(np.int32)
        wA = UWT18 * self.Z9[s]
        wp = wA[self.plan.perm]
        Z = float(wA.sum())
        P_s = np.bincount(s, weights=wA, minlength=343) / Z
        Ea = float(wA @ WT18.astype(np.float64)) / Z + float(P_s @ self.Ea9)
        target = Ea * LN1U
        if not extra:
            EP = self.plan.costs(wp) / Z
            return EP + float(P_s @ self.EP9) - target
        EP, EL, ECvA, EH = self.plan.costs(wp, want_all=True)
        EP = EP / Z + float(P_s @ self.EP9)
        EL = EL / Z + float(P_s @ self.EL9)
        EH = EH / Z + float(P_s @ self.EH9)
        ECfull = np.concatenate([ECvA / Z, P_s @ self.EC9v])
        C_full = float(np.sum((wA / Z) ** 2 * self.O.C2_9[s]))
        return dict(R_phi=EP - target, R2=EL - target, Ea=Ea, target=target,
                    Z=Z, C_full=C_full, R_full=-math.log(C_full) - target,
                    R_J=-float(np.sum(np.log(np.maximum(ECfull, 1e-300)))) - target,
                    HminusL=EH - target, D_size=int(np.sum(CNT9[s])))

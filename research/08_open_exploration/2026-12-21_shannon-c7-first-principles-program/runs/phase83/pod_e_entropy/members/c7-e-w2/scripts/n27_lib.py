"""n27_lib.py -- fast exact evaluator for rank-9 hitting subspaces K <= F_7^27.

D(K) = {d in {-1,0,1}^27 : d K^T = 0 mod 7}  (entries 0,1,6 stored as uint8).
Hitting: every nonzero codeword has a coordinate in {3,4} mod 7.
R_phi, R2, R_J, R_full, HminusL definitions as in Phase82 n24_lib.
C++ helpers in libn27fast.dylib (compiled from n27fast.cpp).
"""
from __future__ import annotations
import ctypes, itertools, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
P = 7
N = 27
RANK = 9
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
LN7 = math.log(7.0)
U_POW = np.array([U1 ** k for k in range(N + 1)], dtype=np.float64)

K21 = np.array([
 [1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
 [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
 [0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
 [0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
 [0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
 [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]], dtype=np.int64)
K6 = np.array([
 [1,0,3,4,6,2],
 [0,1,0,3,2,0]], dtype=np.int64)
K27_BASELINE = np.zeros((9, 27), dtype=np.int64)
K27_BASELINE[:7, :21] = K21
K27_BASELINE[7:, 21:] = K6
BASELINE_PIV = [0,1,2,3,4,7,11,21,22]
BASELINE_RPHI_FLOAT = 1.2437452145094772
BASELINE_D = 84931
BASELINE_RPHI_DEC = ("1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728")

# ---------------- C++ library ----------------
lib = ctypes.CDLL(str(HERE / "libn27fast.dylib"))
lib.n27_build_D.restype = ctypes.c_longlong
lib.n27_build_D.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                            ctypes.c_void_p, ctypes.c_longlong]
lib.n27_hitting_bad_pivot.restype = ctypes.c_longlong
lib.n27_hitting_bad_pivot.argtypes = [ctypes.c_void_p]
lib.n27_hitting_bad_full.restype = ctypes.c_longlong
lib.n27_hitting_bad_full.argtypes = [ctypes.c_void_p]
lib.order_eval.restype = ctypes.c_double
lib.order_eval.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int, ctypes.c_int,
                           ctypes.c_void_p, ctypes.c_double, ctypes.c_int, ctypes.c_void_p]

_D_CAP = 4000000
_out_D = np.empty((_D_CAP, N), dtype=np.int8)
_out_wt = np.empty(_D_CAP, dtype=np.int8)
_work_bufs = {}


def _rref_np(M):
    M = np.array(M, dtype=np.int64) % 7
    nr, nc = M.shape
    piv = []
    r = 0
    for c in range(nc):
        nz = np.flatnonzero(M[r:, c])
        if len(nz) == 0:
            continue
        pr = r + int(nz[0])
        if pr != r:
            M[[r, pr]] = M[[pr, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        col = M[:, c].copy(); col[r] = 0
        M = (M - col[:, None] * M[r][None, :]) % 7
        piv.append(c); r += 1
        if r == nr:
            break
    if r != nr:
        return None
    return M, tuple(int(x) for x in piv)


def rref_mod7(K):
    return _rref_np(K)


def canonical(K):
    K = np.asarray(K, dtype=np.int64) % 7
    if K.shape != (RANK, N):
        return None
    return _rref_np(K)


def hitting_bad(K):
    rr = canonical(K)
    if rr is None:
        return -1
    R, piv = rr
    return int(lib.n27_hitting_bad_pivot(R.astype(np.int8).ctypes.data_as(ctypes.c_void_p)))


def hitting_bad_full(K):
    R, piv = canonical(K)
    return int(lib.n27_hitting_bad_full(R.astype(np.int8).ctypes.data_as(ctypes.c_void_p)))


def build_D(K, piv=None, cap=_D_CAP):
    """Return (D uint8 (m,27) values 0,1,6; wt int8). K must be RREF."""
    if piv is None:
        rr = canonical(K)
        if rr is None:
            return None, None
        R, piv = rr
    else:
        R = np.asarray(K, dtype=np.int64) % 7
    Rb = np.ascontiguousarray(R, dtype=np.int8)
    pb = np.ascontiguousarray(np.array(piv, dtype=np.int32))
    m = lib.n27_build_D(Rb.ctypes.data_as(ctypes.c_void_p),
                        pb.ctypes.data_as(ctypes.c_void_p),
                        _out_D.ctypes.data_as(ctypes.c_void_p),
                        _out_wt.ctypes.data_as(ctypes.c_void_p), int(cap))
    if m < 0:
        return None, None
    return _out_D[:int(m)].copy(), _out_wt[:int(m)].copy()


def _phi_loop(C, ms):
    best = np.full(C.shape, np.inf)
    for m in ms:
        for k in range(1, m):
            l = m - k
            v = m * C - 1.0
            ok = v >= -1e-14
            d = np.sqrt(np.maximum(v, 0.0) / (k * l))
            a = (1.0 - k * d) / m
            b = a + d
            ok = ok & (a >= -1e-12) & (b <= 1.0 + 1e-12)
            aa = np.maximum(a, 0.0)
            bb = np.minimum(b, 1.0)
            H = np.where(bb > 0, -k * bb * np.log(np.where(bb > 0, bb, 1.0)), 0.0)
            H = H + np.where(aa > 0, -l * aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            best = np.minimum(best, np.where(ok, H, np.inf))
    return best


def phi7(C):
    C = np.asarray(C, dtype=np.float64)
    out = np.empty(C.shape, dtype=np.float64)
    hi = C >= 1.0 / 3.0 - 1e-12
    if hi.any():
        out[hi] = _phi_loop(C[hi], (2, 3))
    lo = ~hi
    if lo.any():
        out[lo] = _phi_loop(C[lo], (2, 3, 4, 5, 6, 7))
    out = np.where(C <= 1.0 / 7.0 + 1e-15, LN7, out)
    out = np.where(C >= 1.0 - 1e-15, 0.0, out)
    return out


def stats_from_D(D, wt, perm=None):
    D = np.asarray(D)
    wt = np.asarray(wt).astype(np.int64)
    n = D.shape[1]
    m = len(D)
    if m == 0:
        return None
    w = U_POW[wt]
    Z = float(w.sum())
    r = w / Z
    Ea = float(np.sum(r * wt))
    target = Ea * LN1U
    Cfull = float(np.sum(r * r))
    cols = range(n) if perm is None else perm
    gid_prev = np.zeros(m, dtype=np.int64)
    gm = np.array([1.0], dtype=np.float64)
    EC = np.empty(n, dtype=np.float64)
    Ephi = np.empty(n, dtype=np.float64)
    Eneg = np.empty(n, dtype=np.float64)
    EH = np.empty(n, dtype=np.float64)
    for i, ci in enumerate(cols):
        key = gid_prev * 7 + D[:, ci].astype(np.int64)
        uniq, inv = np.unique(key, return_inverse=True)
        cw = np.bincount(inv, weights=r, minlength=len(uniq))
        par = uniq // 7
        sumsq = np.bincount(par, weights=cw * cw, minlength=len(gm))
        C = sumsq / (gm * gm)
        EC[i] = float(np.sum(gm * C))
        Eneg[i] = float(np.sum(gm * (-np.log(C))))
        Ephi[i] = float(np.sum(gm * phi7(C)))
        ratio = cw / gm[par]
        hh = np.where(ratio > 0, -ratio * np.log(np.where(ratio > 0, ratio, 1.0)), 0.0)
        hpar = np.bincount(par, weights=hh, minlength=len(gm))
        EH[i] = float(np.sum(gm * hpar))
        gid_prev = inv
        gm = cw
    return {
        'D': int(m), 'Z': Z, 'E_a': Ea, 'target': target, 'C_full': Cfull,
        'R_phi': float(np.sum(Ephi) - target),
        'R2': float(np.sum(Eneg) - target),
        'R_J': float(-np.sum(np.log(EC)) - target),
        'R_full': float(-math.log(Cfull) - target),
        'HminusL': float(np.sum(EH) - target),
        'EC': EC.tolist(), 'Ephi': Ephi.tolist(), 'Eneg': Eneg.tolist(),
        'EH': EH.tolist(),
    }


class FastOrder:
    def __init__(self, D, wt):
        D = np.asarray(D)
        # map {0,1,6} -> {0,1,2}
        self.Dsig = np.ascontiguousarray(np.where(D == 1, 2, np.where(D == 0, 1, 0)).astype(np.uint8))
        w = U_POW[np.asarray(wt, dtype=np.int64)]
        Z = float(w.sum())
        p = np.ascontiguousarray((w / Z).astype(np.float64))
        self.m, self.n = D.shape
        self.target = float(np.sum(p * np.asarray(wt, dtype=np.float64))) * LN1U
        self._Dsig_ptr = self.Dsig.ctypes.data_as(ctypes.c_void_p)
        self._p_ptr = p.ctypes.data_as(ctypes.c_void_p)
        self._p = p
        self.neval = 0

    def rphi(self, perm):
        oa = np.ascontiguousarray(perm, dtype=np.int32)
        self.neval += 1
        return float(lib.order_eval(self._Dsig_ptr, self._p_ptr, self.m, self.n,
                                    oa.ctypes.data_as(ctypes.c_void_p), self.target, 0, None))

    def rphi_r2(self, perm):
        oa = np.ascontiguousarray(perm, dtype=np.int32)
        out = ctypes.c_double(0.0)
        self.neval += 1
        v = float(lib.order_eval(self._Dsig_ptr, self._p_ptr, self.m, self.n,
                                 oa.ctypes.data_as(ctypes.c_void_p), self.target, 1,
                                 ctypes.byref(out)))
        return v, float(out.value)


IDENT = list(range(N))


def evaluate(K, check_hitting=True, full_stats=False, want_rphi=True):
    """Canonicalize, test rank9+hitting, build D and evaluate. Returns rec or None."""
    K = np.asarray(K, dtype=np.int64) % 7
    rr = canonical(K)
    if rr is None:
        return None
    R, piv = rr
    if check_hitting:
        if hitting_bad(R) != 0:
            return None
    D, wt = build_D(R, piv)
    if D is None or len(D) == 0:
        return None
    fo = FastOrder(D, wt)
    rphi = fo.rphi(IDENT) if want_rphi else None
    rec = {"K": R, "piv": list(piv), "D": D, "wt": wt, "fo": fo, "rphi": rphi,
           "nD": int(len(D))}
    if full_stats:
        st = stats_from_D(D, wt)
        rec["stats"] = st
    return rec


if __name__ == "__main__":
    import time
    t0 = time.time()
    rr = canonical(K27_BASELINE)
    print("rref", rr[1] if rr else None, "t", round(time.time() - t0, 3))
    R, piv = rr
    print("K equals RREF:", np.array_equal(R, K27_BASELINE))
    t0 = time.time(); bad = hitting_bad(R); print("hitting_bad_pivot", bad, "t", round(time.time() - t0, 3))
    t0 = time.time(); D, wt = build_D(R, piv); print("D", len(D), "t", round(time.time() - t0, 3))
    t0 = time.time(); fo = FastOrder(D, wt); print("rphi", repr(fo.rphi(IDENT)), "t", round(time.time() - t0, 3))
    t0 = time.time(); st = stats_from_D(D, wt); print("stats Rphi", repr(st["R_phi"]), "t", round(time.time() - t0, 3))

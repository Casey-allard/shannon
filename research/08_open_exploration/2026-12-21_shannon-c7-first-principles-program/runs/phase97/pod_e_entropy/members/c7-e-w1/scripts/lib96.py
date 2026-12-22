#!/usr/bin/env python3
"""Phase 96 c7-e-w1 library.

Reuses the Phase95 w1 verified library (lib95.py / lib94_copy.py) and the
Phase95 full spectra arrays.  Provides:

  * factor tables D_B / weights p_B(y) for all source blocks B,
  * exact scalar rank1 coset tables R_A(c t_A), c in F7,
  * rank1 functional objective  R(a) = R_B + sum_y p_B(y) R_A((a.y) t_A),
  * general U objective  R(U) = R_B + sum_y p_B(y) R_A((-U y)),
  * exhaustive Fourier optimizer over rank1 functionals for small span rank,
  * SA / ILS / local search over rank1 functionals (any nB),
  * general rank>=2 U evaluators and search.

All writes stay under this member directory.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
P95_W1 = HERE.parents[4] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1"
P95_W1_SCRIPTS = P95_W1 / "scripts"
P95_W1_OUT = P95_W1 / "outputs"
for p in (str(P95_W1_SCRIPTS),):
    if p not in sys.path:
        sys.path.insert(0, p)
import lib95 as M
import lib94_copy as L

P = 7
U = M.U
LN1U = M.LN1U
INV7 = np.array([0, 1, 4, 5, 2, 3, 6], dtype=np.int64)

TSTAR = {
    "n12": np.array([0, 0, 0, 5], dtype=np.int64),
    "n21": np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64),
}
RA = {12: 4, 21: 7}
CODES = {}
for _nm, _t in TSTAR.items():
    CODES[_nm] = int(L.encode_mod7(_t[None, :])[0])

# current Phase95 records (exact Rphi strings from w5/Phase95 results)
RECORDS95 = {
    24: "1.099236811613770282729227409438451878214052738885295547012678211797675434855873073866306718943173703746947748188511376437882259838435466981788347171691673715575332454803",
    33: "1.504221318887649889550562208096387966389204024887701430791149250175029843969852140729550532782284079679035129527723664395021532412125894261332352472990163372582574532385",
    36: "1.634095866649245593978524175750015617241059005022723801679061042452737201910489889631428538762032323493454511401167967150136035461463366632162281306168954129470014327701",
    39: "1.766750718926957515076567881875835350335270889031803700876619498004572581010609984638732661643397598724132535727240391259182973424760268513087513893866527468511340905063",
    42: "1.893499825435048557702879896159101859081262841030536680751791112226854645884084453098111133950700164174249960271195486653864182664035467580959117791324345808235543637689",
    45: "2.045990488388698881737000077151825020981509334824850166685661722841760175715176741286839928446632782823478276893398405401630872865839503532590594921681485444331156725671",
    48: "2.185716006143668493481541833662387360393226843618922795498466534949385832055851378368250985179189768280948500069507018028774468775493338002343322682764576575063685409529",
    51: "2.312227294866506188968957224048261383927872886367061677688204653316284462765780662870645176250659711216554848135524032608636979571072553039420798229434718308386666594502",
}
RECORD33_SECONDARY = "1.5057158741844476"  # A=n21,B=n12 (w5 full string in 06_decimal_candidates)

# The eight Phase95 records / pairings to search around, plus secondary.
TASKS = [
    dict(tag="n24_A21_B3", Aname="n21", Bname="n3", nout=24, j=0, record=RECORDS95[24]),
    dict(tag="n33_A12_B21", Aname="n12", Bname="n21", nout=33, j=10, record=RECORDS95[33]),
    dict(tag="n36_A21_B15", Aname="n21", Bname="n15", nout=36, j=8, record=RECORDS95[36]),
    dict(tag="n39_A21_B18", Aname="n21", Bname="n18", nout=39, j=16, record=RECORDS95[39]),
    dict(tag="n42_A21_B21", Aname="n21", Bname="n21", nout=42, j=10, record=RECORDS95[42]),
    dict(tag="n45_A21_B24", Aname="n21", Bname="n24", nout=45, j=10, record=RECORDS95[45]),
    dict(tag="n48_A21_B27", Aname="n21", Bname="n27", nout=48, j=16, record=RECORDS95[48]),
    dict(tag="n51_A21_B30new", Aname="n21", Bname="n30new", nout=51, j=22, record=RECORDS95[51]),
    dict(tag="n33_A21_B12_secondary", Aname="n21", Bname="n12", nout=33, j=10,
         record=RECORD33_SECONDARY),
]

_SPECTRA = {}
_COMPLEX = {}


def spectrum(n):
    if n not in _SPECTRA:
        _SPECTRA[n] = {
            "Rphi": np.load(P95_W1_OUT / f"spectrum_n{n}_Rphi.npy"),
            "R2": np.load(P95_W1_OUT / f"spectrum_n{n}_R2.npy"),
            "RJ": np.load(P95_W1_OUT / f"spectrum_n{n}_RJ.npy"),
            "Rfull": np.load(P95_W1_OUT / f"spectrum_n{n}_Rfull.npy"),
            "Ea": np.load(P95_W1_OUT / f"spectrum_n{n}_Ea.npy"),
            "target": np.load(P95_W1_OUT / f"spectrum_n{n}_target.npy"),
        }
    return _SPECTRA[n]


def scalar_coset_table(Aname):
    """R_A(c t_A) for c in 0..6 plus delta/loss summary."""
    n = int(Aname[1:])
    R = spectrum(n)["Rphi"]
    t = TSTAR[Aname]
    vals = []
    for c in range(7):
        code = int(L.encode_mod7(((c * t) % 7)[None, :])[0])
        vals.append(float(R[code]))
    vals = np.asarray(vals)
    return vals


def coset_summary(Aname):
    n = int(Aname[1:])
    R = spectrum(n)["Rphi"]
    R0 = float(R[0])
    below = np.flatnonzero(R < R0 - 1e-15)
    above = R[R > R0 + 1e-15]
    tab = scalar_coset_table(Aname)
    return dict(n=n, R0=R0, size=int(R.size), below=[int(x) for x in below],
                below_vals=[float(R[int(x)]) for x in below],
                next_above=float(above.min()),
                loss_min=float(above.min() - R0),
                delta=float(R0 - R[below[0]]) if len(below) else 0.0,
                scalar_table=[float(x) for x in tab])


_B = {}


def build_B(name, verbose=False):
    """Build source factor D_B / weights / stats; cached in-process."""
    if name in _B:
        return _B[name]
    t0 = time.time()
    f = M.build_factor_D(name)
    n = f["n"]
    st = L.stats_D(f["D"], f["wt"], n=n)
    w = U ** f["wt"].astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    # span rank + pivot injection (over F7) for FFT optimization
    Dm = (f["D"].astype(np.int64)) % 7
    d_eff, piv = rank_rows(Dm)
    rec = dict(name=name, n=n, K=f["K"], D=f["D"], wt=f["wt"], r=f["r"],
               p=p, Z=Z, stats=st, R_phi=float(st["R_phi"]),
               R2=float(st["R2"]), RJ=float(st["R_J"]),
               Rfull=float(st["R_full"]), Ea=float(st["Ea"]),
               target=float(st["target"]), Cfull=float(st["C_full"]),
               d_eff=int(d_eff), piv=[int(x) for x in piv],
               build_sec=round(time.time() - t0, 3))
    if verbose:
        print(f"build_B {name}: n={n} |D|={len(f['D'])} d_eff={d_eff} "
              f"Rphi={rec['R_phi']:.15f} sec={rec['build_sec']}", flush=True)
    _B[name] = rec
    return rec


def rank_rows(D):
    """Row-space rank and pivot columns of D (M x n) over F7, vectorized."""
    A = (np.asarray(D, dtype=np.int64) % 7).copy()
    M_, n = A.shape
    r = 0
    piv = []
    for c in range(n):
        if r >= M_:
            break
        idx = np.nonzero(A[r:, c])[0]
        if len(idx) == 0:
            continue
        pr = r + int(idx[0])
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        inv = int(INV7[int(A[r, c])])
        if inv != 1:
            A[r] = (A[r] * inv) % 7
        rows = np.nonzero(A[r + 1:, c])[0] + r + 1
        if len(rows):
            A[rows] = (A[rows] - A[rows, c, None] * A[r][None, :]) % 7
        piv.append(c)
        r += 1
    return r, piv


def quantize_z(Btab):
    """Projected coordinates z = pivot columns of D_B as int8 (N x d_eff)."""
    return np.ascontiguousarray(Btab["D"][:, Btab["piv"]].astype(np.int8))


def max_coordinate_pnz(Btab):
    D, p = Btab["D"], Btab["p"]
    out = []
    for j in range(D.shape[1]):
        yj = D[:, j]
        out.append(dict(j=j, pnz=float(p[yj != 0].sum()),
                        pp=float(p[yj == 1].sum()),
                        pm=float(p[yj == -1].sum()),
                        p0=float(p[yj == 0].sum())))
    best = max(out, key=lambda r: r["pnz"])
    return best, out


def eval_rank1(Btab, tab, a):
    """R = R_B + sum_y p(y) tab[(a.y) mod 7]; tab indexed by c in 0..6."""
    a = np.asarray(a, dtype=np.int64) % 7
    c = (Btab["D"].astype(np.int16) @ a.astype(np.int16)) % 7
    c = c.astype(np.int64)
    R = float(Btab["R_phi"] + Btab["p"] @ tab[c])
    return R, c


def rank1_mass(Btab, a):
    c = (Btab["D"].astype(np.int16) @ (np.asarray(a, dtype=np.int64) % 7).astype(np.int16)) % 7
    p = Btab["p"]
    mass = np.zeros(7)
    for v in range(7):
        mass[v] = float(p[c == v].sum())
    return mass


def eval_U(Btab, R_A, Umat):
    """General U (rA x nB): R = R_B + p @ R_A[encode(-U y)]."""
    Umat = np.asarray(Umat, dtype=np.int64) % 7
    tgt = (-(Btab["D"].astype(np.int64) @ Umat.T)) % 7
    codes = L.encode_mod7(tgt)
    R = float(Btab["R_phi"] + Btab["p"] @ R_A[codes])
    return R, codes, tgt


def eval_rank1_tab_only(tab, Btab, a):
    return eval_rank1(Btab, tab, a)


def fourier_objective_all(Btab, wvec):
    """Exact F(a) = sum_y p(y) w[(a.y) mod 7] for ALL a in F7^{d_eff}.

    Btab['D'] is projected injectively onto pivot coords z (N x d).
    Returns float64 array F indexed by little-endian code of a.
    Complexity: one complex FFT of size 7^d.
    """
    d = Btab["d_eff"]
    z = quantize_z(Btab)
    N = 7 ** d
    p = Btab["p"]
    codes = np.zeros(len(z), dtype=np.int64)
    for i in range(d):
        codes += (z[:, i].astype(np.int64) % 7) * (7 ** i)
    h = np.zeros(N, dtype=np.float64)
    np.add.at(h, codes, p)
    H = np.fft.fftn(h.reshape((7,) * d)).ravel()  # H[k]=sum_z h(z) omega^{k.z}
    # F(a) = (1/7) sum_{c=0}^6 What(c) * H(c a), What(c)=sum_v w(v) omega^{-c v}
    # sign convention: H[k]=sum h(z) e^{-2pi i k.z/7} in numpy fft; then
    # sum_v w(v) P(a.z=v) = (1/7) sum_c What(c) H[c a], What(c)=sum_v w(v) e^{+2pi i c v/7}
    om = np.exp(2j * np.pi / 7.0)
    W = np.array([sum(wvec[v] * (om ** (c * v)) for v in range(7))
                  for c in range(7)])
    F = np.zeros(N, dtype=np.complex128)
    allc = np.arange(N, dtype=np.int64)
    dig = np.empty((N, d), dtype=np.int8)
    tmp = allc.copy()
    for i in range(d):
        dig[:, i] = (tmp % 7).astype(np.int8)
        tmp //= 7
    for c in range(7):
        if abs(W[c]) < 1e-18:
            continue
        cc = np.zeros(N, dtype=np.int64)
        for i in range(d):
            cc += ((c * dig[:, i]) % 7).astype(np.int64) * (7 ** i)
        F += W[c] * H[cc]
    F = F.real / 7.0
    return F


def code_to_vec(code, d):
    out = np.empty(d, dtype=np.int64)
    c = int(code)
    for i in range(d):
        out[i] = c % 7
        c //= 7
    return out


def vec_to_code(v):
    c = 0
    for i in range(len(v) - 1, -1, -1):
        c = c * 7 + int(v[i])
    return c


def lift_functional(a_small, Btab):
    """Lift functional on pivot-coordinate span to full F7^nB coordinates."""
    a_full = np.zeros(Btab["n"], dtype=np.int64)
    for i, col in enumerate(Btab["piv"]):
        a_full[int(col)] = int(a_small[i]) % 7
    return a_full


def local_delta_table(tab):
    """w[v] = -(tab[v]-tab[0]) so F(a)=R_B+tab[0]+F(a); gain = -F."""
    return (-(tab - tab[0])).astype(np.float64)


def rank1_objective_all(Btab, tab):
    """Exact F(a) for all a: R(a) = R_B + tab[0] + F(a), F = sum p w[a.y]."""
    wvec = local_delta_table(tab)
    F = fourier_objective_all(Btab, wvec)
    return F


def sa_rank1(Btab, tab, nstarts=64, iters=4000, seed=96001, T0=1e-4, T1=1e-8,
             sparse0=True, verbose=False):
    """SA/ILS local search over rank1 functionals a in the effective F7^d.

    Objective F(a)=sum_y p(y) w(a.y); lower is better.  Moves: change one
    coordinate to any other value (evaluate all 7*? exactly via cached per-row
    increments is still O(N*d) per move in numpy; we do random proposals).
    For efficiency we work on the projected z (N x d) with p.
    """
    d = Btab["d_eff"]
    z = quantize_z(Btab).astype(np.int64)
    p = Btab["p"]
    wvec = local_delta_table(tab)
    N = len(p)
    rng = np.random.default_rng(seed)
    best_F = -np.inf
    best_a = None
    naccept = 0

    def F_and_values(a):
        s = (z @ a) % 7
        return float(p @ wvec[s]), s

    for st in range(nstarts):
        if sparse0 and st == 0:
            best0, _ = max_coordinate_pnz(Btab)
            a = np.zeros(d, dtype=np.int64)
            # coordinate in full space -> in pivot coords find representation
            a_full = np.zeros(Btab["n"], dtype=np.int64)
            a_full[best0["j"]] = 1
            a = _restrict_functional(a_full, Btab)
        elif sparse0 and st < 1 + 2 * d:
            a = np.zeros(d, dtype=np.int64)
            a[rng.integers(0, d)] = rng.integers(1, 7)
        else:
            a = rng.integers(0, 7, size=d, dtype=np.int64)
            if not a.any():
                a[0] = 1
        F, s = F_and_values(a)
        cur = F
        for it in range(iters):
            T = T0 * (T1 / T0) ** (it / max(iters - 1, 1))
            j = int(rng.integers(0, d))
            old = int(a[j])
            new = int(rng.integers(0, 7))
            if new == old:
                continue
            # s_new = s + (new-old)*z_j
            sn = (s + (new - old) * z[:, j]) % 7
            Fn = float(p @ wvec[sn])
            if Fn >= cur or rng.random() < math.exp((Fn - cur) / max(T, 1e-30)):
                a[j] = new
                s = sn
                cur = Fn
                naccept += 1
                if cur > best_F:
                    best_F = cur
                    best_a = a.copy()
        if verbose:
            print(f"  sa start {st}: F={cur:.12g} best={best_F:.12g}", flush=True)
    return dict(F=float(best_F), a_small=best_a.tolist(),
                a_full=lift_functional(best_a, Btab).tolist(),
                naccept=int(naccept))


def _restrict_functional(a_full, Btab):
    """Represent functional a_full on span(D_B) in pivot-coordinate basis."""
    d = Btab["d_eff"]
    D = Btab["D"]
    # find coefficients c with z @ c = D @ a_full on all rows (least squares over F7)
    z = quantize_z(Btab).astype(np.int64)
    y = (D.astype(np.int64) @ (np.asarray(a_full, dtype=np.int64) % 7)) % 7
    # solve using first d independent rows via Gaussian elimination on augmented [z | y]
    A = np.concatenate([z, y[:, None]], axis=1) % 7
    M_, ncols = A.shape
    r = 0
    piv = []
    for col in range(d):
        idx = np.nonzero(A[r:, col])[0]
        if len(idx) == 0:
            continue
        pr = r + int(idx[0])
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        inv = int(INV7[int(A[r, col])])
        if inv != 1:
            A[r] = (A[r] * inv) % 7
        rows = np.nonzero(A[:, col])[0]
        rows = rows[rows != r]
        if len(rows):
            A[rows] = (A[rows] - A[rows, col, None] * A[r][None, :]) % 7
        piv.append(col)
        r += 1
        if r >= M_:
            break
    sol = np.zeros(d, dtype=np.int64)
    for i, col in enumerate(piv):
        sol[col] = int(A[i, d]) % 7
    return sol


def candidate_U_rank1(Aname, Btab, a_full):
    """U (rA x nB) with U[:, j] = a_j * (-t_A); -U y = (a.y) t_A."""
    rA = RA[int(Aname[1:])]
    tA = TSTAR[Aname]
    U = np.zeros((rA, Btab["n"]), dtype=np.int64)
    for j in range(Btab["n"]):
        U[:, j] = (int(a_full[j]) * (-tA)) % 7
    return U


# ================================================================ search helpers (Phase96)
def inv_mod7_matrix(A):
    """Inverse of square invertible matrix over F7 (Gauss-Jordan)."""
    A = (np.asarray(A, dtype=np.int64) % 7).copy()
    n = A.shape[0]
    I = np.eye(n, dtype=np.int64)
    B = np.concatenate([A, I], axis=1)
    for c in range(n):
        idx = np.nonzero(B[c:, c])[0]
        if len(idx) == 0:
            raise ValueError("singular")
        pr = c + int(idx[0])
        if pr != c:
            B[[c, pr]] = B[[pr, c]]
        inv = int(INV7[int(B[c, c])])
        if inv != 1:
            B[c] = (B[c] * inv) % 7
        rows = np.nonzero(B[:, c])[0]
        rows = rows[rows != c]
        if len(rows):
            B[rows] = (B[rows] - B[rows, c, None] * B[c][None, :]) % 7
    return B[:, n:]


def coordinate_restrictions(Btab):
    """Matrix C (nB x d): restriction of each coordinate y_j to span(D_B)
    expressed in the pivot-coordinate basis z: y_j = sum_i C[j,i] z_i on rows."""
    if "coordC" in Btab:
        return Btab["coordC"]
    z = Btab["D"][:, Btab["piv"]].astype(np.int64) % 7
    d = Btab["d_eff"]
    rc, rowpiv = rank_rows(z.T)
    assert rc == d
    Zb = z[rowpiv]                    # d x d
    Yb = Btab["D"][rowpiv].astype(np.int64) % 7  # d x nB
    Zinv = inv_mod7_matrix(Zb)
    C = ((Zinv @ Yb) % 7).T            # nB x d
    # verify on all rows (spot check full)
    ychk = (z @ C.T) % 7
    full = (Btab["D"].astype(np.int64) % 7)
    assert np.array_equal(ychk, full)
    Btab["coordC"] = C
    return C


class Rank1Search:
    """Fast exact-objective steepest-ascent / ILS for rank1 functionals.

    Works in effective pivot coordinates z = D[:, piv] (raw -1/0/1);
    a in F7^d.  Objective F(a) = sum_y p(y) w[(a.z) mod 7] for a table w.
    """

    def __init__(self, Btab, wgain):
        self.B = Btab
        self.p = Btab["p"].astype(np.float64)
        self.z = Btab["D"][:, Btab["piv"]].astype(np.int16)  # raw -1,0,1
        self.d = int(Btab["d_eff"])
        self.N = len(self.p)
        self.w = np.asarray(wgain, dtype=np.float64)
        self.zc = [np.ascontiguousarray(self.z[:, j]) for j in range(self.d)]

    def eval_F(self, a):
        a = np.asarray(a, dtype=np.int64) % 7
        s = (self.z.astype(np.int64) @ a) % 7
        return float(self.p @ self.w[s]), s

    def W_of(self, s):
        d = self.d
        W = np.zeros((d, 3, 7), dtype=np.float64)
        for j in range(d):
            zj = self.zc[j]
            idx = (zj.astype(np.int64) + 1) * 7 + s.astype(np.int64)
            W[j] = np.bincount(idx, weights=self.p, minlength=21).reshape(3, 7)
        return W

    def move_deltas(self, a, W):
        """Delta F for setting a_j -> new (all j,new). delta[(j,new)]."""
        d = self.d
        out = np.full((d, 7), -np.inf)
        v = np.arange(7, dtype=np.int64)
        for j in range(d):
            old = int(a[j]) % 7
            for new in range(7):
                if new == old:
                    out[j, new] = 0.0
                    continue
                delta = new - old
                tot = 0.0
                for ci, c in ((0, -1), (2, 1)):
                    tot += float(W[j][ci] @
                                 (self.w[(v + c * delta) % 7] - self.w[v]))
                out[j, new] = tot
        return out

    def ascend(self, a, max_steps=100, tol=1e-15):
        a = np.asarray(a, dtype=np.int64) % 7
        F, s = self.eval_F(a)
        steps = 0
        while steps < max_steps:
            W = self.W_of(s)
            dl = self.move_deltas(a, W)
            jm, nm = np.unravel_index(int(np.argmax(dl)), dl.shape)
            best = float(dl[jm, nm])
            if best <= tol:
                break
            old = int(a[jm])
            a = a.copy()
            a[jm] = nm
            s = (s + (nm - old) * self.zc[jm].astype(np.int64)) % 7
            F += best
            steps += 1
        F2, _ = self.eval_F(a)
        return a, F2, steps

    def starts(self, include_coords=True, nrandom=20, rng=None, seed=96001,
               sparse_random=True):
        if rng is None:
            rng = np.random.default_rng(seed)
        d = self.d
        out = []
        if include_coords:
            C = coordinate_restrictions(self.B)
            seen = set()
            for j in range(C.shape[0]):
                a = (C[j] % 7).astype(np.int64)
                if not a.any():
                    continue
                key = tuple(a.tolist())
                if key not in seen:
                    seen.add(key)
                    out.append(("coord%d" % j, a))
        for k in range(nrandom):
            if sparse_random and k % 2 == 0:
                a = np.zeros(d, dtype=np.int64)
                supp = rng.choice(d, size=int(rng.integers(1, min(4, d) + 1)),
                                  replace=False)
                a[supp] = rng.integers(1, 7, size=len(supp))
            else:
                a = rng.integers(0, 7, size=d, dtype=np.int64)
                if not a.any():
                    a[0] = 1
            out.append(("rand%d" % k, a))
        return out

    def ils(self, nrandom=20, nperturb=2, n_ils=120, seed=96001,
            verbose=False, coords_only_first=False):
        rng = np.random.default_rng(seed)
        starts = self.starts(nrandom=nrandom, rng=rng)
        best_a = None
        best_F = -np.inf
        best_tag = None
        hist = []
        local = []
        for tag, a0 in starts:
            a, F, st = self.ascend(a0)
            local.append(dict(tag=tag, F=float(F), steps=int(st),
                              a=a.tolist()))
            if F > best_F:
                best_F, best_a, best_tag = F, a.copy(), tag
        if verbose:
            print(f"  starts done: best F={best_F:.12g} tag={best_tag}", flush=True)
        # ILS perturbations around current best
        for it in range(n_ils):
            a = best_a.copy()
            # perturb nperturb coords (occasionally more)
            k = nperturb if it % 5 else max(2, nperturb + 1)
            for _ in range(k):
                j = int(rng.integers(0, self.d))
                a[j] = int(rng.integers(0, 7))
            a, F, st = self.ascend(a)
            T = 1e-5 * (1e-3 ** (it / max(n_ils - 1, 1)))
            if F > best_F or rng.random() < math.exp((F - best_F) / max(T, 1e-30)):
                # accept as new best/current
                if F > best_F:
                    best_F, best_a = F, a.copy()
            hist.append(float(F))
            if verbose and (it + 1) % 20 == 0:
                print(f"    ILS {it+1}/{n_ils} best F={best_F:.12g}", flush=True)
        return dict(F=float(best_F), a_small=best_a.tolist(),
                    a_full=lift_functional(best_a, self.B).tolist(),
                    starts=local, ils_best_last=float(max(hist) if hist else -np.inf))


# ================================================================ explicit D for mixed kernels
def build_explicit_D(Aname, Btab, Umat):
    """Materialize D={(y,x): y in D_B, x in A_A(-U y)} in y-first order.

    A in {n12,n21} (hitting, so mixture formula exact for any B).
    """
    nA = int(Aname[1:])
    D_b, wt_b = Btab["D"], Btab["wt"]
    tgt, tc = M.mix_targets(Umat, D_b)
    if nA == 21:
        eng = L.N21CosetEngine()
        getter = lambda k: eng.coset(int(k))
    elif nA == 12:
        T = L.ternary(12)
        Tm = L.ternary_mod(12).astype(np.int32)
        S = (Tm @ M.K12_NP.T.astype(np.int32)) % 7
        cc = L.encode_mod7(S)
        wtT = (T != 0).sum(axis=1).astype(np.int16)
        cache = {}

        def getter(k):
            k = int(k)
            if k not in cache:
                idx = np.flatnonzero(cc == k)
                cache[k] = (T[idx], wtT[idx])
            return cache[k]
    else:
        raise ValueError(Aname)
    uniq = {}
    for i, k in enumerate(np.asarray(tc).tolist()):
        uniq.setdefault(int(k), []).append(i)
    partsY, partsX, wts = [], [], []
    for k, ys in uniq.items():
        ys = np.asarray(ys, dtype=np.int64)
        Arows, wA = getter(k)
        m = len(Arows)
        if m == 0:
            continue
        partsY.append(np.repeat(D_b[ys], m, axis=0))
        partsX.append(np.tile(Arows, (len(ys), 1)))
        wts.append((np.repeat(wt_b[ys].astype(np.int32), m) +
                    np.tile(wA.astype(np.int32), len(ys))))
    DY = np.concatenate(partsY)
    DX = np.concatenate(partsX)
    D = np.empty((len(DY), D_b.shape[1] + DX.shape[1]), dtype=np.int8)
    D[:, :D_b.shape[1]] = DY
    D[:, D_b.shape[1]:] = DX
    wt = np.concatenate(wts).astype(np.int16)
    return D, wt


def new_B_from_mix(tag, Aname, Btab, a_full, K_A=None):
    """Create a B-table-like dict for a mixed kernel K_new=[[U,K_A],[K_B,0]]
    with rank1 U from functional a_full; returns explicit D/wt/p and stats."""
    nA = int(Aname[1:])
    Umat = candidate_U_rank1(Aname, Btab, a_full)
    D, wt = build_explicit_D(Aname, Btab, Umat)
    st = L.stats_D(D, wt, n=nA + Btab["n"])
    n = nA + Btab["n"]
    w = U ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Dm = (D.astype(np.int64)) % 7
    d_eff, piv = rank_rows(Dm)
    return dict(name=tag, n=n, D=D, wt=wt, p=p, Z=Z, stats=st,
                R_phi=float(st["R_phi"]), R2=float(st["R2"]),
                RJ=float(st["R_J"]), Rfull=float(st["R_full"]),
                Ea=float(st["Ea"]), target=float(st["target"]),
                Cfull=float(st["C_full"]), d_eff=int(d_eff),
                piv=[int(x) for x in piv], U=Umat,
                Aname=Aname, Bname=None if Btab.get("name") is None else Btab.get("name"))

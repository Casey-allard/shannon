#!/usr/bin/env python3
"""Phase97 c7-e-w3: exact symbolic recurrence evaluator for records.

A record node carries the exact quantities that the recurrence uses:
    n        length
    R        exact Decimal R_phi
    pnz      list of n exact Decimal coordinate nonzero probabilities
    pmax     max pnz (exact Decimal)
    argmax   first index attaining pmax
    rank     F7 rank of the record kernel
    D        size of the zero-coset ternary set D_B
    op       recipe descriptor (for audit)
Operations:
  * additive block product (U=0 direct sum): R=R1+R2, pnz concat, pmax=max,
    rank sum, D=product.
  * single-column F2 mixing with hitting block A in {12,21} at coset c:
        K_new = [[U,K_A],[K_B,0]],  U[:,j] = -c t_A, j = argmax coordinate of B
        R'   = R_B + (1-p) R_A(0) + p R_A(c t_A)
             = R_B + R_A(0) - delta_{A,c} p
        pnz'_y = pnz_B ; pnz'_x[k] = (1-p) q_{A,0}[k] + p q_{A,c}[k]
        pmax' = max(p, max_k pnz'_x[k])
        rank' = rank_B + r_A
        D'    = (D_B - D_B p) * |A(0)| + (D_B p) * |A(c t_A)|
All exact arithmetic in Decimal (prec set by caller); the pnz vectors are
exact rational functions of u=1/(2cos(pi/7)) up to Decimal rounding.

Only reads this member's own outputs/01_theory_fixedpoints.json and
outputs/_baseline/01_Rphi_tokens.json plus its own D cache.
"""
from __future__ import annotations
import json
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
import lib96 as LB
import own_lib as O

OUT = HERE.parent / "outputs"
JTHEORY = OUT / "01_theory_fixedpoints.json"
TOKENS = OUT / "_baseline" / "01_Rphi_tokens.json"
DEC = 140
getcontext().prec = DEC

_U = None
_UPOW = None
_THEORY = None
_TOK = None
_ATOMS = {}


def _init():
    global _U, _UPOW, _THEORY, _TOK
    if _THEORY is None:
        _THEORY = json.loads(JTHEORY.read_text())
        _TOK = json.loads(TOKENS.read_text())
        _U = O.dec_u(DEC)
        _UPOW = [Decimal(1)]
        for _ in range(240):
            _UPOW.append(_UPOW[-1] * _U)


def upow(w):
    _init()
    return _UPOW[int(w)]


def theory():
    _init()
    return _THEORY


def tokens():
    _init()
    return _TOK


_COSET_NZ = {}


def coset_zero_counts(A, c):
    """(size, per-coordinate zero counts) of A(c*t_A)."""
    key = (int(A), int(c))
    if key not in _COSET_NZ:
        eng = LB.CosetEngine(LB.K[A])
        t = ((int(c) % 7) * LB.TSTAR[A]) % 7
        rows, wt = eng.coset(t)
        rows = rows.astype(np.int64)
        nz = [int((rows[:, k] == 0).sum()) for k in range(rows.shape[1])]
        _COSET_NZ[key] = (int(len(rows)), nz)
    return _COSET_NZ[key]


class Rec:
    __slots__ = ("n", "R", "pnz", "pmax", "argmax", "rank", "D", "nz", "op")

    def __init__(self, n, R, pnz, rank, D, nz, op, argmax=None):
        self.n = int(n)
        self.R = R
        self.pnz = list(pnz)
        assert len(self.pnz) == self.n
        self.pmax = max(self.pnz)
        if argmax is None:
            self.argmax = int(self.pnz.index(self.pmax))
        else:
            self.argmax = int(argmax)
            assert abs(self.pnz[self.argmax] - self.pmax) < Decimal(10) ** (-(DEC - 12))
        self.rank = int(rank)
        self.D = int(D)
        self.nz = int(nz)
        self.op = op

    def brief(self):
        return dict(n=self.n, R_float=float(self.R), R=str(self.R),
                    pmax_float=float(self.pmax), pmax=str(self.pmax),
                    argmax=self.argmax, rank=self.rank, D=self.D,
                    nz=int(self.nz), op=self.op)


def atom(n):
    _init()
    if n in _ATOMS:
        return _ATOMS[n]
    nm = "n%d" % n
    D, wt, _ = LB.build_D(nm, cache=True)
    Df = D.astype(np.int64)
    wt = wt.astype(np.int64)
    maxw = int(wt.max())
    hist_all = np.bincount(wt, minlength=maxw + 1)
    Z = sum((Decimal(int(c)) * _UPOW[w] for w, c in enumerate(hist_all) if c), Decimal(0))
    pnz = []
    for j in range(D.shape[1]):
        nz = D[:, j] != 0
        hz = np.bincount(wt[nz], minlength=maxw + 1)
        pnz.append(sum((Decimal(int(c)) * _UPOW[w] for w, c in enumerate(hz) if c), Decimal(0)) / Z)
    R = Decimal(_TOK[nm]) if nm in _TOK else None
    if R is None:
        # exact token for n24zero/n27zero etc not expected as atoms
        raise KeyError(nm)
    j0 = int(pnz.index(max(pnz)))
    nzero0 = int((D[:, j0] == 0).sum())
    rec = Rec(n, R, pnz, LB.RN[n], len(D), nzero0, ("atom", n), argmax=j0)
    _ATOMS[n] = rec
    return rec


def additive(a: Rec, b: Rec) -> Rec:
    R = a.R + b.R
    pnz = a.pnz + b.pnz
    if a.pmax >= b.pmax:
        argmax = a.argmax
        nz = a.nz * b.D
    else:
        argmax = a.n + b.argmax
        nz = b.nz * a.D
    return Rec(a.n + b.n, R, pnz, a.rank + b.rank, a.D * b.D, nz,
               ("add", a.brief(), b.brief()), argmax=argmax)


def f2(B: Rec, A: int, c: int = 1, j=None) -> Rec:
    """Single-column F2 with hitting A at coordinate j of B (default pmax)."""
    _init()
    th = _THEORY
    tab = th["Ainfo"][str(A)] if "Ainfo" in th else th["tabs"][str(A)]
    # theory stores tab under 'tabs' or 'Ainfo'; support both
    key = str(A)
    if "tabs" in th and key in th["tabs"]:
        tab = th["tabs"][key]
    elif "Ainfo" in th and key in th["Ainfo"]:
        tab = th["Ainfo"][key]["tab"]
    else:
        raise KeyError(key)
    q0 = [Decimal(x) for x in tab["0"]["q_str"]]
    qc = [Decimal(x) for x in tab[str(c)]["q_str"]]
    Rc = Decimal(tab[str(c)]["R_phi"])
    R0 = Decimal(tab["0"]["R_phi"])
    size0 = int(tab["0"]["size"])
    sizec = int(tab[str(c)]["size"])
    p = B.pmax if j is None else B.pnz[int(j)]
    if j is not None:
        assert abs(B.pnz[int(j)] - B.pmax) < Decimal(10) ** (-(DEC - 12))
    nA = A
    xb = [(Decimal(1) - p) * q0[k] + p * qc[k] for k in range(nA)]
    # D size exact: unweighted zero/nonzero counts at the chosen (pmax) coord
    n_y0 = B.nz if j is None else int(0)  # placeholder; j is always the designated argmax
    if j is not None and int(j) != B.argmax:
        # compute unweighted zero count of coordinate j of B
        # (not tracked for non-designated coords; only ties/argmax used here)
        n_y0 = _unweighted_zero_count(B, int(j))
    else:
        n_y0 = B.nz
    n_ynz = B.D - n_y0
    Dnew = n_y0 * size0 + n_ynz * sizec
    pnew = B.pnz + xb
    R = B.R + (Decimal(1) - p) * R0 + p * Rc
    # designated argmax: prefer the new x-block coordinate when it attains
    # pmax (always for p < p*; ties at p = p* resolved to the x-block).
    kx = max(range(nA), key=lambda k: xb[k])
    if xb[kx] >= B.pmax:
        argmax = B.n + kx
        _, z0 = coset_zero_counts(A, 0)
        _, zc = coset_zero_counts(A, c)
        nz = n_y0 * z0[kx] + n_ynz * zc[kx]
    else:
        argmax = B.argmax
        nz = _unweighted_zero_count(B, B.argmax)
    return Rec(B.n + nA, R, pnew, B.rank + LB.RN[A], Dnew, nz,
               ("f2", A, c, j, B.brief()), argmax=argmax)


def _unweighted_zero_count(rec, j):
    """Exact unweighted count of rows of D_rec with coordinate j == 0.

    Only tracked cheaply for atoms/additive; for nested records the only
    coordinate ever queried is a designated x-block argmax, whose count is
    stored in rec.nz.  For other coordinates this is a best-effort: the
    additive case factors; the nested case raises unless j==argmax.
    """
    if j == rec.argmax:
        return rec.nz
    op = rec.op
    if op[0] == "atom":
        D, wt, _ = LB.build_D("n%d" % op[1], cache=True)
        return int((D[:, j] == 0).sum())
    raise NotImplementedError(("unweighted zero count for non-designated "
                               "coordinate", rec.n, j, rec.argmax, op[0]))


def eval_recipe(recipe) -> Rec:
    """Evaluate a recursive recipe dict:
      {"op":"atom","n":3}
      {"op":"add","a":rec,"b":rec}
      {"op":"f2","A":21,"c":1,"B":rec, "j":optional}
    """
    op = recipe["op"]
    if op == "atom":
        return atom(int(recipe["n"]))
    if op == "add":
        return additive(eval_recipe(recipe["a"]), eval_recipe(recipe["b"]))
    if op == "f2":
        return f2(eval_recipe(recipe["B"]), int(recipe["A"]),
                  int(recipe.get("c", 1)), recipe.get("j"))
    raise ValueError(op)


def rec_from_comp(n, comp, pick_state):
    """Convert a w1/lib96-style comp tree into a recipe using a resolver.

    pick_state(n, R_float, pmax_float) -> state dict with 'comp'.
    Not used by default; scripts build explicit recipes.
    """
    raise NotImplementedError

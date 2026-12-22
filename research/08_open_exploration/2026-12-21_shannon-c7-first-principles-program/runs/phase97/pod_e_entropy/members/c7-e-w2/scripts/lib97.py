#!/usr/bin/env python3
"""Phase97 c7-e-w2 independent library for the exact F2+additive closure.

Reuses read-only base data/helpers from Phase95 (coset spectra, D builders,
Decimal trie metrics).  All Phase97 closure/validation logic is independent.
"""
from __future__ import annotations

import json
import sys
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEM = HERE.parent
OUT = MEM / "outputs"
WORK = MEM / "work"
RUNS = HERE.parents[4]
P95W2 = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w2" / "scripts"
P95W1 = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1" / "scripts"
P95W1OUT = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs"
P96W1OUT = RUNS / "phase96" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs"
P96W2OUT = RUNS / "phase96" / "pod_e_entropy" / "members" / "c7-e-w2" / "outputs"
for _p in (str(P95W1), str(P95W2)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import lib95 as P95       # phase95 w2 toolkit (F7 helpers, CosetEngine, U1)
import lib94_copy as L94  # stats_D / decimal_stats_D / D builders / dec_consts

U1 = P95.U1
ATOM_NS = (3, 6, 9, 12, 15, 18, 21)
F2_A = (21, 12)
K_ATOM = {3: np.array([[1, 2, 3]], dtype=np.int64), 6: P95.K6, 9: P95.K9,
          12: P95.K12, 15: P95.K15, 18: P95.K18, 21: P95.K21}
TVEC = {21: np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64),
        12: np.array([0, 0, 0, 5], dtype=np.int64)}
RANK_A = {21: 7, 12: 4}

_ATOM_CACHE = {}


def build_atoms(force=False):
    if _ATOM_CACHE and not force:
        return _ATOM_CACHE
    out = {}
    for n in ATOM_NS:
        D, wt = L94.build_D_rref(K_ATOM[n], n, K_ATOM[n].shape[0])
        st = L94.stats_D(D, wt, n=n)
        w = U1 ** wt.astype(np.float64)
        pr = w / float(w.sum())
        pnz = np.array([float(pr[D[:, j] != 0].sum()) for j in range(n)])
        j = int(pnz.argmax())
        col = D[:, j]
        out[n] = dict(n=n, R=float(st["R_phi"]), pmax=float(pnz[j]), j=j,
                      size=int(len(D)),
                      c0=int((col == 0).sum()), cp=int((col == 1).sum()),
                      cm=int((col == -1).sum()),
                      pnz=pnz.tolist(), D=D, wt=wt, p_row=pr,
                      stats={k: float(st[k]) for k in
                             ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full")})
    _ATOM_CACHE.update(out)
    return out


class ACosetData:
    def __init__(self, prec=160):
        self.prec = prec
        self.rows = {}
        self.wt = {}
        self.q_float = {}
        self.q0 = {}
        self.qt = {}
        self.size = {}
        self.counts = {}
        self.exact = None
        self._build_float()

    def _get(self, A, c):
        key = (A, c % 7)
        if key in self.rows:
            return self.rows[key], self.wt[key]
        if A == 21:
            eng = P95.CosetEngine(K_ATOM[21])
            rows, wt = eng.coset(((c * TVEC[21]) % 7).astype(np.int64))
        else:
            if not hasattr(self, "_T12"):
                T12 = P95.ternary_table(12, dtype=np.int8)
                Tm = np.where(T12 == -1, 6, T12).astype(np.int64)
                self._T12 = (T12, L94.encode_mod7((Tm @ K_ATOM[12].T) % 7))
            T12, cc12 = self._T12
            code = int(L94.encode_mod7(((c * TVEC[12]) % 7)[None, :])[0])
            idx = np.flatnonzero(cc12 == code)
            rows = T12[idx]
            wt = (rows != 0).sum(axis=1).astype(np.int16)
        self.rows[key] = np.asarray(rows, dtype=np.int8)
        self.wt[key] = np.asarray(wt, dtype=np.int16)
        return self.rows[key], self.wt[key]

    def _build_float(self):
        for A in F2_A:
            self.q_float[A] = {}
            self.size[A] = {}
            self.counts[A] = {}
            for c in (0, 1, 6):
                rows, wt = self._get(A, c)
                w = U1 ** wt.astype(np.float64)
                pr = w / float(w.sum())
                q = np.array([float(pr[rows[:, k] != 0].sum())
                              for k in range(rows.shape[1])])
                self.q_float[A][c] = q
                self.size[A][c] = int(len(rows))
                self.counts[A][c] = dict(
                    c0=np.array([int((rows[:, k] == 0).sum()) for k in range(rows.shape[1])]),
                    cp=np.array([int((rows[:, k] == 1).sum()) for k in range(rows.shape[1])]),
                    cm=np.array([int((rows[:, k] == -1).sum()) for k in range(rows.shape[1])]))
            self.q0[A] = self.q_float[A][0]
            self.qt[A] = self.q_float[A][1]

    def exact_acost(self, A):
        if self.exact is None:
            self.exact = {}
        if A in self.exact:
            return self.exact[A]
        u1, ln1u, pi = L94.dec_consts(self.prec)
        res = {}
        for c, lab in ((0, "0"), (1, "t")):
            rows, wt = self._get(A, c)
            st = L94.decimal_stats_D(rows, wt, n=A, prec=self.prec)
            maxw = int(wt.max())
            uw = [u1 ** w for w in range(maxw + 1)]
            histall = np.bincount(wt.astype(int), minlength=maxw + 1)
            Z = sum((Decimal(int(cnt)) * uw[w] for w, cnt in enumerate(histall) if cnt), Decimal(0))
            q = []
            for k in range(A):
                mask = rows[:, k] != 0
                h = np.bincount(wt.astype(int)[mask], minlength=maxw + 1)
                num = sum((Decimal(int(cnt)) * uw[w] for w, cnt in enumerate(h) if cnt), Decimal(0))
                q.append(num / Z)
            res[lab] = dict(R_phi=st["R_phi"], R2=st["R2"], R_J=st["R_J"],
                            R_full=st["R_full"], Ea=st["Ea"], target=st["target"],
                            C_full=st["C_full"], Z=st["Z"], q=q)
        self.exact[A] = res
        return res

    def R_table_float(self, A):
        if not hasattr(self, "_RT"):
            self._RT = {}
        if A not in self._RT:
            self._RT[A] = np.load(P95W1OUT / f"spectrum_n{A}_Rphi.npy").astype(np.float64)
        return self._RT[A]

    def coset_code(self, A, c):
        return int(L94.encode_mod7(((c * TVEC[A]) % 7)[None, :])[0])

    def gain_table_float(self, A):
        R = self.R_table_float(A)
        R0 = float(R[0])
        return np.array([R0 - float(R[self.coset_code(A, c)]) for c in range(7)])


class ExactTokens:
    def __init__(self, AData, prec=160, verbose=True):
        self.prec = prec
        getcontext().prec = prec + 20
        self.u1, self.ln1u, self.pi = L94.dec_consts(prec)
        atoms = build_atoms()
        self.atoms = {}
        pmax_two = Decimal(2)
        for n in ATOM_NS:
            if verbose:
                print(f"  exact atom n{n} ...", flush=True)
            a = atoms[n]
            st = L94.decimal_stats_D(a["D"], a["wt"], n=n, prec=prec)
            wt = a["wt"].astype(int)
            maxw = int(wt.max())
            uw = [self.u1 ** w for w in range(maxw + 1)]
            histall = np.bincount(wt, minlength=maxw + 1)
            Z = sum((Decimal(int(c)) * uw[w] for w, c in enumerate(histall) if c), Decimal(0))
            pj = []
            for j in range(n):
                h = np.bincount(wt[a["D"][:, j] != 0], minlength=maxw + 1)
                num = sum((Decimal(int(c)) * uw[w] for w, c in enumerate(h) if c), Decimal(0))
                pj.append(num / Z)
            pm = max(pj)
            self.atoms[n] = dict(R_phi=st["R_phi"], R2=st["R2"], R_J=st["R_J"],
                                 R_full=st["R_full"], Ea=st["Ea"],
                                 target=st["target"], C_full=st["C_full"],
                                 Z=st["Z"], pmax=pm, pvector=pj)
        self.A = {}
        for A in F2_A:
            ex = AData.exact_acost(A)
            self.A[A] = dict(R0=ex["0"], Rt=ex["t"],
                             q0=ex["0"]["q"], qt=ex["t"]["q"])


def H_maps(A, q0, qt, p):
    v = (1.0 - p) * q0 + p * qt
    k = int(v.argmax())
    return max(float(p), float(v[k])), k


def dp_closure(AData, N, tol=1e-13, verbose=False):
    """Float Pareto DP over (R_phi,pmax); states store op/children for replay."""
    atoms = build_atoms()
    RA0 = {A: float(AData.R_table_float(A)[0]) for A in F2_A}
    DEL = {A: float(AData.R_table_float(A)[0] - AData.R_table_float(A)[AData.coset_code(A, 1)])
           for A in F2_A}
    dp = {}
    for n, a in atoms.items():
        if n <= N:
            dp[n] = [dict(R=a["R"], p=a["pmax"], op=("atom", n), children=None, argk=None)]
    for n in range(3, N + 1, 3):
        cand = list(dp.get(n, []))
        for aa in range(3, n // 2 + 1, 3):
            bb = n - aa
            if aa not in dp or bb not in dp:
                continue
            for sa in dp[aa]:
                for sb in dp[bb]:
                    cand.append(dict(R=sa["R"] + sb["R"],
                                     p=sa["p"] if sa["p"] >= sb["p"] else sb["p"],
                                     op=("add", aa, bb), children=(sa, sb), argk=None))
        for A in F2_A:
            m = n - A
            if m < 3 or m not in dp:
                continue
            q0, qt = AData.q0[A], AData.qt[A]
            for sm in dp[m]:
                pn, argk = H_maps(A, q0, qt, sm["p"])
                Rn = sm["R"] + RA0[A] - DEL[A] * sm["p"]
                cand.append(dict(R=Rn, p=pn, op=("f2", A, m, argk),
                                 children=(sm,), argk=argk))
        order = sorted(range(len(cand)), key=lambda i: (cand[i]["R"], -cand[i]["p"]))
        pr = []
        bestp = -1.0
        for i in order:
            s = cand[i]
            if s["p"] > bestp + tol:
                pr.append(s)
                bestp = s["p"]
        dp[n] = pr
        if verbose and n % 3000 == 0:
            print(f"  dp n={n} frontier={len(pr)} bestR={pr[0]['R']:.15f} p={pr[0]['p']:.16f}", flush=True)
    return dp


def metadata_replay(dp, AData, N):
    """Exact (int) size, rank, D counts and pmax coordinate j for every retained state."""
    atoms = build_atoms()
    sizeA = {A: {c: AData.size[A][c] for c in (0, 1, 6)} for A in F2_A}
    cntA = AData.counts
    meta = {}

    def ev(s):
        key = id(s)
        if key in meta:
            return meta[key]
        op = s["op"]
        if op[0] == "atom":
            n = op[1]
            a = atoms[n]
            rec = dict(rank=n // 3, j=int(a["j"]), size=int(a["size"]),
                       c0=int(a["c0"]), cp=int(a["cp"]), cm=int(a["cm"]))
        elif op[0] == "add":
            a = ev(s["children"][0])
            b = ev(s["children"][1])
            sa, sb = s["children"][0], s["children"][1]
            if sa["p"] >= sb["p"]:
                j = a["j"]
                c0, cp, cm = a["c0"] * b["size"], a["cp"] * b["size"], a["cm"] * b["size"]
            else:
                j = op[1] + b["j"]
                c0, cp, cm = b["c0"] * a["size"], b["cp"] * a["size"], b["cm"] * a["size"]
            rec = dict(rank=a["rank"] + b["rank"], j=int(j),
                       size=a["size"] * b["size"], c0=c0, cp=cp, cm=cm)
        elif op[0] == "f2":
            A, m, argk = op[1], op[2], op[3]
            mc = ev(s["children"][0])
            mt = sizeA[A][1]
            size_new = mc["c0"] * sizeA[A][0] + (mc["cp"] + mc["cm"]) * mt
            if s["p"] > s["children"][0]["p"] + 1e-16:
                j = m + argk
                c0 = mc["c0"] * int(cntA[A][0]["c0"][argk]) + (mc["cp"] + mc["cm"]) * int(cntA[A][1]["c0"][argk])
                cp = mc["c0"] * int(cntA[A][0]["cp"][argk]) + (mc["cp"] + mc["cm"]) * int(cntA[A][1]["cp"][argk])
                cm = mc["c0"] * int(cntA[A][0]["cm"][argk]) + (mc["cp"] + mc["cm"]) * int(cntA[A][1]["cm"][argk])
            else:
                # p saturated at p*: pmax coordinate stays the child's y-coordinate
                j = mc["j"]
                c0 = mc["c0"] * sizeA[A][0]
                cp = mc["cp"] * mt
                cm = mc["cm"] * mt
            rec = dict(rank=mc["rank"] + RANK_A[A], j=int(j), size=int(size_new),
                       c0=c0, cp=cp, cm=cm)
        else:
            raise RuntimeError(op)
        meta[key] = rec
        return rec

    for n in range(3, N + 1, 3):
        if n in dp and dp[n]:
            for st in dp[n]:
                m = ev(st)
                # rank equals n/3 for every retained state (full K rank)
                assert m["rank"] == n // 3, (n, m["rank"])
    return meta


def exact_replay(dp, tokens, N, prec=140, verbose=False):
    """Replay exact Decimal metrics along each best construction tree."""
    getcontext().prec = prec + 20
    memo = {}

    def ev(s):
        key = id(s)
        if key in memo:
            return memo[key]
        op = s["op"]
        if op[0] == "atom":
            at = tokens.atoms[op[1]]
            rec = dict(R_phi=at["R_phi"], R2=at["R2"], Ea=at["Ea"],
                       target=at["target"], C_full=at["C_full"],
                       pmax=at["pmax"], R_J=at["R_J"], R_full=at["R_full"])
        elif op[0] == "add":
            a = ev(s["children"][0]); b = ev(s["children"][1])
            C = a["C_full"] * b["C_full"]
            Ea = a["Ea"] + b["Ea"]
            target = a["target"] + b["target"]
            rec = dict(R_phi=a["R_phi"] + b["R_phi"], R2=a["R2"] + b["R2"],
                       Ea=Ea, target=target, C_full=C,
                       pmax=a["pmax"] if a["pmax"] >= b["pmax"] else b["pmax"],
                       R_full=-C.ln() - target)
        elif op[0] == "f2":
            A = op[1]
            mc = ev(s["children"][0])
            pm = mc["pmax"]
            p0 = Decimal(1) - pm
            pp = pm / Decimal(2)
            pmm = pp
            A0 = tokens.A[A]["R0"]; At = tokens.A[A]["Rt"]
            R = mc["R_phi"] + p0 * A0["R_phi"] + pp * At["R_phi"] + pmm * At["R_phi"]
            R2 = mc["R2"] + p0 * A0["R2"] + pp * At["R2"] + pmm * At["R2"]
            Ea = mc["Ea"] + p0 * A0["Ea"] + pp * At["Ea"] + pmm * At["Ea"]
            target = mc["target"] + p0 * A0["target"] + pp * At["target"] + pmm * At["target"]
            C = mc["C_full"] * (p0 * p0 * A0["C_full"] + (pp * pp + pmm * pmm) * At["C_full"])
            q0, qt = tokens.A[A]["q0"], tokens.A[A]["qt"]
            vmax = None
            for k in range(len(q0)):
                v = p0 * q0[k] + pm * qt[k]
                if vmax is None or v > vmax:
                    vmax = v
            pmax = vmax if vmax > pm else pm
            rec = dict(R_phi=R, R2=R2, Ea=Ea, target=target, C_full=C,
                       pmax=pmax, R_full=-C.ln() - target)
        else:
            raise RuntimeError(op)
        memo[key] = rec
        return rec

    out = {}
    for n in range(3, N + 1, 3):
        if n in dp and dp[n]:
            s = min(dp[n], key=lambda x: x["R"])
            rec = ev(s)
            out[n] = rec
            if verbose and n % 3000 == 0:
                print(f"  exact replay n={n} R={str(rec['R_phi'])[:50]}", flush=True)
    return out


def read_json(path):
    return json.loads(Path(path).read_text())

#!/usr/bin/env python3
"""p95-w2: construct + validate the 8 new single-column F2 composite records.

Candidates (A=coset-spectrum target, B=source, nout=nA+nB, column j of U):
  n24 A=21 B=3  j=0     n33 A=12 B=21 j=10    n36 A=21 B=15 j=8
  n39 A=21 B=18 j=16    n42 A=21 B=21 j=10    n45 A=21 B=24 j=10
  n48 A=21 B=27 j=16    n51 A=21 B=30new j=22
K_new = [[U,K_A],[K_B,0]] (B-first y then A-last x), U[:,j] = -t_A.

Validation: rank/pivots; factor hitting -> triangular hitting; D size via
exact coset formula (with explicit row construction for n24,n33,n36);
Decimal additive Rphi; comparison with w1/parent floats and current records.
"""
from __future__ import annotations
import json, sys, time, importlib.util
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib95 as L

OUT = HERE.parent / "outputs"
WORK = HERE.parent / "work"
K3 = np.array([[1, 2, 3]], dtype=np.int64)
P94E = L.ROOT_RUNS / "phase94" / "pod_e_entropy" / "members"
W3O = P94E / "c7-e-w3" / "outputs"
W3S = P94E / "c7-e-w3" / "scripts"

CAND = [
    dict(n=24, A=21, B=3, j=0),
    dict(n=33, A=12, B=21, j=10),
    dict(n=36, A=21, B=15, j=8),
    dict(n=39, A=21, B=18, j=16),
    dict(n=42, A=21, B=21, j=10),
    dict(n=45, A=21, B=24, j=10),
    dict(n=48, A=21, B=27, j=16),
    dict(n=51, A=21, B=30, j=22),
]
CURRENT = {
    24: 1.0993884731217695325, 33: 1.5059860904577344141,
    36: 1.6343827662191206, 39: 1.7670465138281628,
    42: 1.8937956203362614, 45: 2.0462862832899127,
    48: 2.18578192322747821997, 51: 2.31253102973556926260,
}


def blockdiag(A, B):
    A = np.asarray(A, dtype=np.int64) % 7
    B = np.asarray(B, dtype=np.int64) % 7
    out = np.zeros((A.shape[0] + B.shape[0], A.shape[1] + B.shape[1]), dtype=np.int64)
    out[:A.shape[0], :A.shape[1]] = A
    out[A.shape[0]:, A.shape[1]:] = B
    return out


def mix_rows(U, K_A, K_B):
    U = np.asarray(U, dtype=np.int64) % 7
    K_A = np.asarray(K_A, dtype=np.int64) % 7
    K_B = np.asarray(K_B, dtype=np.int64) % 7
    rA, nA = K_A.shape
    rB, nB = K_B.shape
    assert U.shape == (rA, nB)
    K = np.zeros((rA + rB, nB + nA), dtype=np.int64)
    K[:rA, :nB] = U
    K[:rA, nB:] = K_A
    K[rA:, :nB] = K_B
    return K


def hitting_ok(K):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    N = 7 ** r
    bad = 0
    chunk = 200000
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        codes = np.arange(s, e, dtype=np.int64)
        S = np.empty((e - s, r), dtype=np.int64)
        k = codes.copy()
        for i in range(r):
            S[:, i] = k % 7
            k //= 7
        V = (S @ K) % 7
        ok = ((V == 3) | (V == 4)).any(axis=1)
        if s == 0:
            ok[0] = True
        bad += int((~ok).sum())
    return bad


def build_DB(name):
    if name == 3:
        D, wt, _ = L.build_D(K3); return D, wt
    if name in (6, 9, 12, 15, 18, 21):
        D, wt, _ = L.baseline_D(str(name)); return D, wt
    if name == 24:
        D21, w21, _ = L.baseline_D("21"); D3, w3, _ = L.build_D(K3)
        return product_D(D21, w21, D3, w3)
    if name == 27:
        D18, w18, _ = L.baseline_D("18"); D9, w9, _ = L.baseline_D("9")
        return product_D(D18, w18, D9, w9)
    if name == 30:
        tstar = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
        U = np.zeros((7, 9), dtype=np.int64); U[:, 5] = (-tstar) % 7
        D9, wt9, _ = L.baseline_D("9")
        D21, wt21, _ = L.baseline_D("21")
        # D of n30new is D9 x cosets; rebuild by rows y in D9
        eng = L.CosetEngine(L.K21)
        parts, wts = [], []
        for i in range(len(D9)):
            tv = (-(U @ D9[i].astype(np.int64))) % 7
            rows, wtX = eng.coset(tv)
            blk = np.empty((len(rows), 30), dtype=np.int8)
            blk[:, :9] = D9[i]
            blk[:, 9:] = rows
            parts.append(blk)
            wts.append(wtX.astype(np.int32) + int(wt9[i]))
        return np.concatenate(parts), np.concatenate(wts).astype(np.int16)
    raise KeyError(name)


def product_D(DA, wA, DB, wB):
    nA, nB = DA.shape[1], DB.shape[1]
    D = np.empty((len(DA) * len(DB), nA + nB), dtype=np.int8)
    D[:, :nA] = np.repeat(DA, len(DB), axis=0)
    D[:, nA:] = np.tile(DB, (len(DA), 1))
    wt = (np.repeat(wA.astype(np.int32), len(DB)) +
          np.tile(wB.astype(np.int32), len(DA))).astype(np.int16)
    return D, wt


def load_p94():
    global prop94, b94
    prop94 = json.loads((W3O / "08_propagate_new_best.json").read_text())
    spec = importlib.util.spec_from_file_location("b94", str(W3S / "baseline_data_94.py"))
    b94 = importlib.util.module_from_spec(spec); spec.loader.exec_module(b94)


def fmt(x, digits):
    return format(x, f'.{digits}f')


def main():
    t0 = time.time()
    load_p94()
    getcontext().prec = 230
    D = Decimal
    PREC = 70
    # ---------- target A tables & decimal cosets ----------
    K_A = {12: L.K12, 21: L.K21}
    tA_vec = {12: np.array([0, 0, 0, 5], dtype=np.int64),
              21: np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)}
    R = {nm: np.load(WORK / f"spec_{nm}.npz") for nm in (12, 21)}
    sizesA = {nm: R[nm]["sizes"] for nm in (12, 21)}
    Rphi_tab = {nm: R[nm]["Rphi"] for nm in (12, 21)}
    Adec = {}
    for nm in (12, 21):
        r = int(round(np.log(len(Rphi_tab[nm])) / np.log(7)))
        tvec = tA_vec[nm]
        code_p = int(sum(int(v) * (7 ** i) for i, v in enumerate(tvec % 7)))
        code_m = int(sum(int(v) * (7 ** i) for i, v in enumerate((-tvec) % 7)))
        eng = L.CosetEngine(K_A[nm])
        decs = {}
        for key, code in (("zero", 0), ("plus", code_p), ("minus", code_m)):
            tv = L.decode_mod7(np.array([code]), r)[0]
            rows, wt = eng.coset(tv)
            dd = L.BASE.trie_decimal(rows, wt, prec=PREC)
            decs[key] = dict(code=code, size=int(len(rows)), Rphi=dd["R_phi"],
                             R2=dd["R2"])
        Adec[nm] = decs
        print(f"A=n{nm}: decimal cosets zero/plus/minus sizes",
              [(k, decs[k]["size"]) for k in ("zero", "plus", "minus")], flush=True)

    # ---------- source B tables, hitting, decimal baseline tokens ----------
    DB = {}
    for Bnm in (3, 15, 18, 21, 24, 27, 30):
        t1 = time.time()
        DB[Bnm] = build_DB(Bnm)
        print(f"built D_B n{Bnm}: {len(DB[Bnm][0])} rows sec {time.time()-t1:.1f}", flush=True)
    KB = {3: K3, 15: L.K15, 18: L.K18, 21: L.K21,
          24: blockdiag(L.K21, K3), 27: blockdiag(L.K18, L.K9)}
    # n30new raw K
    tstar = tA_vec[21]
    U30 = np.zeros((7, 9), dtype=np.int64); U30[:, 5] = (-tstar) % 7
    KB[30] = mix_rows(U30, L.K21, L.K9)
    # hitting of factor codes
    hit = {}
    for nm, K in [("3", K3), ("6", L.K6), ("9", L.K9), ("12", L.K12),
                  ("15", L.K15), ("18", L.K18), ("21", L.K21)]:
        hit[nm] = hitting_ok(K)
    print("factor hitting bad:", hit, flush=True)
    # decimal baseline R_B(0) tokens
    RBdec = {
        15: D(b94.FACTOR_DEC["n15"]["R_phi"]),
        18: D(b94.FACTOR_DEC["n18"]["R_phi"]),
        21: D(b94.FACTOR_DEC["n21"]["R_phi"]),
        24: D(b94.N24_RPHI_DIRECT),
        27: D(b94.AUTH27["R_phi"]),
        30: D(prop94["new_records"]["n30"]),
    }
    # n3 via decimal trie
    d3 = L.BASE.trie_decimal(DB[3][0], DB[3][1], prec=PREC)
    RBdec[3] = d3["R_phi"]
    # verify tokens vs decimal cosets
    print("token check n21 zero diff:", fmt(Adec[21]["zero"]["Rphi"] - RBdec[21], 30), flush=True)
    print("token check n12 zero diff:", fmt(Adec[12]["zero"]["Rphi"] - D(b94.N12_RPHI), 30), flush=True)

    # ---------- validate each candidate ----------
    out = dict(candidates=[], PREC=PREC, factor_hitting=hit,
               hitting_note=("K_new hitting follows by case split on top syndrome a: "
                             "a!=0 -> A-block columns give a.K_A hitting; a=0,b!=0 -> "
                             "B-block columns give b.K_B hitting. K24,K27,K30new hitting "
                             "follow from block/triangular closure of checked factors."),
               status="new_record")
    Binfo07 = json.loads((OUT / "07_general_mix.json").read_text())["Binfo"]
    for C in CAND:
        Anm, Bnm, j, nout = C["A"], C["B"], C["j"], C["n"]
        KA, KBm = K_A[Anm], KB[Bnm]
        tvec = tA_vec[Anm]
        U = np.zeros((KA.shape[0], KBm.shape[1]), dtype=np.int64)
        U[:, j] = (-tvec) % 7
        Knew = mix_rows(U, KA, KBm)
        rk, piv = L.rank_mod7(Knew)
        # D size from coordinate counts of D_B (use our direct arrays)
        DBm, wtB = DB[Bnm]
        yj = DBm[:, j]
        yj = yj.astype(np.int64)
        n0 = int((yj == 0).sum()); np_ = int((yj == 1).sum()); nm_ = int((yj == -1).sum())
        # decimal weights
        u1, ln1u = L.BASE.decimal_constants(PREC + 5)
        getcontext().prec = PREC + 40
        powu = [Decimal(1)]
        for _ in range(40):
            powu.append(powu[-1] * u1)
        wd = np.array([powu[int(k)] for k in wtB], dtype=object)
        ZB = sum(wd, Decimal(0))
        P0 = sum((wd[i] for i in range(len(wtB)) if yj[i] == 0), Decimal(0)) / ZB
        Pp = sum((wd[i] for i in range(len(wtB)) if yj[i] == 1), Decimal(0)) / ZB
        Pm = sum((wd[i] for i in range(len(wtB)) if yj[i] == -1), Decimal(0)) / ZB
        # sizes: zero coset and tA coset
        code_p = Adec[Anm]["plus"]["code"]; code_m = Adec[Anm]["minus"]["code"]
        s0 = Adec[Anm]["zero"]["size"]; sp = Adec[Anm]["plus"]["size"]; sm = Adec[Anm]["minus"]["size"]
        Dsize = n0 * s0 + np_ * sp + nm_ * sm
        Rdec = (RBdec[Bnm] + P0 * Adec[Anm]["zero"]["Rphi"]
                + Pp * Adec[Anm]["plus"]["Rphi"] + Pm * Adec[Anm]["minus"]["Rphi"])
        Rfloat = float(Rdec)
        gain = float(RBdec[Bnm] + Adec[Anm]["zero"]["Rphi"] - Rdec)
        record = dict(n=nout, A=Anm, B=Bnm, j=j,
                      nA=KA.shape[1], nB=KBm.shape[1], rA=KA.shape[0], rB=KBm.shape[0],
                      rank=int(rk), expected_rank=int(KA.shape[0] + KBm.shape[0]),
                      pivots=[int(x) for x in piv],
                      U_col=(-tvec % 7).tolist(), tA=tvec.tolist(),
                      K_new=Knew.tolist(),
                      counts=dict(n0=n0, np=np_, nm=nm_),
                      coset_sizes=dict(zero=s0, plus=sp, minus=sm),
                      D_size=int(Dsize), D_formula=f"{n0}*{s0} + {np_}*{sp} + {nm_}*{sm} = {Dsize}",
                      p0_float=float(P0), pp_float=float(Pp), pm_float=float(Pm),
                      pnz_float=float(Pp + Pm),
                      Rphi_decimal=fmt(Rdec, PREC),
                      Rphi_float=Rfloat, gain_float=gain,
                      baseline_decimal=fmt(RBdec[Bnm] + Adec[Anm]["zero"]["Rphi"], PREC),
                      current_record=CURRENT.get(nout),
                      improves_current=bool(Rfloat < CURRENT[nout] - 1e-12),
                      gap_to_current=float(Rfloat - CURRENT[nout]),
                      rank_ok=bool(rk == KA.shape[0] + KBm.shape[0]),
                      hit_by_factor=True,
                      w1_prediction_float=None)
        # explicit D rows for small candidates
        if nout in (24, 33, 36):
            t1 = time.time()
            KA_n = KA.shape[1]
            # cosets of A for target codes 0, +tA, -tA
            eng = L.CosetEngine(KA)
            rows_by_code = {}
            for code in (0, code_p, code_m):
                tv = L.decode_mod7(np.array([code]), KA.shape[0])[0]
                rowsX, wtX = eng.coset(tv)
                rows_by_code[code] = (rowsX, wtX)
            parts, wts = [], []
            # y_j=+1 -> target code_p; y_j=-1 -> code_m; 0 -> 0
            for cat, code in ((0, 0), (1, code_p), (-1, code_m)):
                ys = DBm[yj == cat]
                wts_y = wtB[yj == cat].astype(np.int32)
                rowsX, wtX = rows_by_code[code]
                if len(ys) == 0:
                    continue
                m = len(ys); lx = len(rowsX)
                blk = np.empty((m * lx, nout), dtype=np.int8)
                blk[:, :DBm.shape[1]] = np.repeat(ys, lx, axis=0)
                blk[:, DBm.shape[1]:] = np.tile(rowsX, (m, 1))
                parts.append(blk)
                wts.append((np.repeat(wts_y, lx) + np.tile(wtX.astype(np.int32), m)).astype(np.int16))
            Dnew = np.concatenate(parts); WT = np.concatenate(wts)
            # distinct via base-3 code
            pow3 = np.array([3 ** (nout - 1 - i) for i in range(nout)], dtype=np.int64)
            codes3 = np.empty(len(Dnew), dtype=np.int64)
            step = 500000
            for s in range(0, len(Dnew), step):
                e = min(len(Dnew), s + step)
                codes3[s:e] = (Dnew[s:e].astype(np.int64) + 1) @ pow3
            uniq = len(np.unique(codes3))
            # kernel check
            kbad = 0
            for s in range(0, len(Dnew), 50000):
                e = min(len(Dnew), s + 50000)
                V = (Dnew[s:e].astype(np.int64) @ Knew.T) % 7
                kbad += int((V != 0).any(axis=1).sum())
            # direct float trie stats
            st = L.BASE.trie_stats(Dnew, WT)
            record["explicit_D"] = dict(
                built=int(len(Dnew)), expected=int(Dsize), distinct=int(uniq),
                kernel_bad=int(kbad), wt_hist=L.hist_dict(WT),
                direct_Rphi=float(st["R_phi"]), direct_R2=float(st["R2"]),
                direct_RJ=float(st["R_J"]), direct_Rfull=float(st["R_full"]),
                direct_minus_decimal_float=float(st["R_phi"] - Rfloat),
                size_matches=bool(len(Dnew) == Dsize),
                sec=round(time.time() - t1, 1))
            print(f"  explicit D n{nout}: rows {len(Dnew)} distinct {uniq} kernel_bad {kbad} "
                  f"direct R {st['R_phi']:.15f} vs decimal {Rfloat:.15f} diff {st['R_phi']-Rfloat:.2e} "
                  f"sec {time.time()-t1:.1f}", flush=True)
        else:
            record["explicit_D"] = dict(built=False, expected=int(Dsize),
                                        reason="D too large to materialize; exact formula + factor proofs")
        out["candidates"].append(record)
        print(f"n{nout} A={Anm} B={Bnm} j={j}: rank {rk} piv {piv} D={Dsize} "
              f"Rphi(Dec)={fmt(Rdec, 45)} gain={gain:.12f} improves={record['improves_current']}", flush=True)
        print(f"   K_new={Knew.tolist()}", flush=True)
        print(f"   Rphi_float={Rfloat:.17g} current={CURRENT[nout]:.17g} gap={record['gap_to_current']:.3e}", flush=True)

    out["sec"] = time.time() - t0
    (OUT / "08_validate_candidates.json").write_text(json.dumps(out, indent=1))
    print("saved outputs/08_validate_candidates.json sec", round(out["sec"], 1), flush=True)


if __name__ == "__main__":
    main()

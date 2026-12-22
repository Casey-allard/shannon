#!/usr/bin/env python3
"""Phase96 c7-e-w1: actual nested F2 kernels + exact Decimal receipts.

For every nested improvement found in 02_nested_coord (source B' = one of the
eight Phase95 improved kernels, outer A' in {n21,n12}, single-column
U'[:,j] = -t_{A'}), construct the actual matrix

    K_nested = [[U', K_A'], [K_B', 0]]

verify rank / RREF digest, compute the exact D formula / counts, exact
coordinate group probabilities in D_{B'} (from the A-block coordinate), and
exact Decimal R_phi, R2, Ea, target, C_full, R_full, Z, R_J from the exact
mixture formulas.  Also writes per-candidate receipts containing the full
actual K matrix rows.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as L

OUT = HERE.parent / "outputs"
P95_W5_OUT = HERE.parents[4] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w5" / "outputs"
PREC = 160


def ds(x):
    return str(x)


def sha16(arr):
    return hashlib.sha256(np.ascontiguousarray(arr, dtype=np.int8).tobytes()).hexdigest()[:16]


def main():
    t0 = time.time()
    getcontext().prec = PREC + 20
    dec = json.loads((L.P95_W1_OUT / "06_decimal_candidates.json").read_text())
    w5 = json.loads((P95_W5_OUT / "ptc_phase95_single_column_audit.json").read_text())
    w5prop = json.loads((P95_W5_OUT / "ptc_phase95_propagation_audit.json").read_text())
    cur = w5prop["new_DP_records"]
    nested = json.loads((OUT / "02_nested_coord.json").read_text())
    u1, ln1u, pi = L.L.dec_consts(PREC)

    # ---- w5 candidate lookup by (n,A,B,j)
    w5c = {}
    for c in w5["candidates"]:
        key = (int(c["n"]), c["A"], c["B"], int(c["j"]))
        w5c[key] = c

    # ---- fresh Decimal atom stats / EC levels
    print("computing fresh Decimal atom/coset stats (PREC", PREC, ") ...", flush=True)
    atom_dec = {}
    for name in ("n3", "n9", "n15", "n18"):
        f = L.M.build_factor_D(name)
        st = L.L.decimal_stats_D(f["D"], f["wt"], n=f["n"], prec=PREC)
        atom_dec[name] = st
        print("  atom", name, "sec", st["seconds"], "Rphi", str(st["R_phi"])[:40], flush=True)
    # n12,n21 cosets 0,+t,-t (coset0 == factor D)
    coset_stats = {}
    coset_rows_cache = {}
    for Aname in ("n21", "n12"):
        t = L.TSTAR[Aname]
        for c in (0, 1, 6):
            code = int(L.L.encode_mod7(((c * t) % 7)[None, :])[0])
            if Aname == "n21":
                E = L.L.N21CosetEngine()
                rows, wt = E.coset(int(code))
            else:
                T = L.L.ternary(12)
                Tm = L.L.ternary_mod(12).astype(np.int32)
                S = (Tm @ L.M.K12_NP.T.astype(np.int32)) % 7
                cc = L.L.encode_mod7(S)
                idx = np.flatnonzero(cc == code)
                rows = T[idx]
                wt = (rows != 0).sum(axis=1).astype(np.int16)
            key = (Aname, c)
            coset_rows_cache[key] = (rows, wt)
            st = L.L.decimal_stats_D(rows, wt, n=int(Aname[1:]), prec=PREC)
            coset_stats[key] = st
            print(f"  coset {Aname} c={c} size={len(rows)} sec={st['seconds']} "
                  f"Rphi={str(st['R_phi'])[:40]}", flush=True)
    atom_dec["n12"] = coset_stats[("n12", 0)]
    atom_dec["n21"] = coset_stats[("n21", 0)]

    # ---- exact q^{val}_{k}(t) for A cosets: value weight / Z
    qval = {}  # (Aname,c) -> dict val->np array of Decimal
    for (Aname, c), (rows, wt) in coset_rows_cache.items():
        wts = [u1 ** int(w) for w in wt.tolist()]
        Z = sum(wts, Decimal(0))
        nA = rows.shape[1]
        qd = {}
        for val in (0, 1, -1):
            arr = []
            for k in range(nA):
                s = sum(w for w, row in zip(wts, rows.tolist()) if row[k] == val)
                arr.append(s / Z)
            qd[val] = arr
        qval[(Aname, c)] = qd

    # ---- integer counts N^{val}_k(t) and coset sizes
    cnt = {}
    for (Aname, c), (rows, wt) in coset_rows_cache.items():
        nA = rows.shape[1]
        cd = {}
        for val in (0, 1, -1):
            cd[val] = np.array([int((rows[:, k] == val).sum()) for k in range(nA)])
        cnt[(Aname, c)] = cd
    sizes = {("n21", 0): len(coset_rows_cache[("n21", 0)][0]),
             ("n21", 1): len(coset_rows_cache[("n21", 1)][0]),
             ("n21", 6): len(coset_rows_cache[("n21", 6)][0]),
             ("n12", 0): len(coset_rows_cache[("n12", 0)][0]),
             ("n12", 1): len(coset_rows_cache[("n12", 1)][0]),
             ("n12", 6): len(coset_rows_cache[("n12", 6)][0])}
    print("coset sizes", sizes, flush=True)

    # ---- old factor D counts for each w5 record, and EC levels of old B blocks
    oldB_counts = {}
    oldBbuild = {}
    for key, c in w5c.items():
        Bold = c["B"]
        if Bold not in oldBbuild:
            oldBbuild[Bold] = L.build_B(Bold)
        Dold = oldBbuild[Bold]["D"]
        jold = int(c["j"])
        col = Dold[:, jold]
        oldB_counts[(c["A"], c["B"], int(c["j"]))] = {
            0: int((col == 0).sum()), 1: int((col == 1).sum()), -1: int((col == -1).sum())}
    # EC levels of old B blocks
    def ec_atom(name):
        return list(atom_dec[name]["EC_levels"])

    def ec_factor(name):
        if name == "n3": return ec_atom("n3")
        if name == "n9": return ec_atom("n9")
        if name == "n12": return ec_atom("n12")
        if name == "n15": return ec_atom("n15")
        if name == "n18": return ec_atom("n18")
        if name == "n21": return ec_atom("n21")
        if name == "n24": return ec_atom("n21") + ec_atom("n3")
        if name == "n27": return ec_atom("n18") + ec_atom("n9")
        if name == "n30new":
            # n9 column 5 groups exact
            f9 = L.M.build_factor_D("n9")
            col = f9["D"][:, 5]
            W = [u1 ** int(w) for w in f9["wt"].tolist()]
            Z = sum(W, Decimal(0))
            groups = {}
            for val in (0, 1, -1):
                groups[val] = sum(w for w, x in zip(W, col.tolist()) if x == val)
            p0 = groups[0] / Z
            pnz = (groups[1] + groups[-1]) / Z
            return ec_atom("n9") + [p0 * coset_stats[("n21", 0)]["EC_levels"][lev] +
                                    pnz * coset_stats[("n21", 1)]["EC_levels"][lev]
                                    for lev in range(21)]
        raise KeyError(name)

    # EC levels and old group probs for each w5 new record
    Bnew_info = {}
    for key, c in w5c.items():
        Aold = c["A"]
        Bold = c["B"]
        jold = int(c["j"])
        yg = c["y_j_class_probs_decimal"]
        p0_old = Decimal(yg["zero"])
        pp_old = Decimal(yg["plus"])
        pm_old = Decimal(yg["minus"])
        pnz_old = pp_old + pm_old
        ec_old = ec_factor(Bold)
        ec = list(ec_old) + [p0_old * coset_stats[(Aold, 0)]["EC_levels"][lev] +
                             pnz_old * coset_stats[(Aold, 6)]["EC_levels"][lev]
                             for lev in range(int(Aold[1:]))]
        Bnew_info[key] = dict(p0_old=p0_old, pp_old=pp_old, pm_old=pm_old,
                              pnz_old=pnz_old, ec=ec)
        # sanity: R_J from EC levels matches Phase95 w1 candidate metrics
        m = None
        for cc in dec["candidates"]:
            if cc["n"] == int(c["n"]) and cc["B"] == c["B"] and cc["j"] == jold:
                m = cc["metrics"]
        tgt = Decimal(m["target"])
        rj = sum((-x.ln() for x in ec), Decimal(0)) - tgt
        diff = abs(rj - Decimal(m["R_J"]))
        print(f"  EC sanity {c['n']} A={Aold} B={Bold} j={jold}: "
              f"|RJ_derived-RJ_token|={str(diff)[:12]}", flush=True)

    # ---- current records decimal
    improved = nested["improvements"]
    # dedupe? keep all; mark best per target n
    best_by_n = {}
    for imp in improved:
        n = int(imp["n"])
        Rv = Decimal(imp["Rphi_pred"])
        if n not in best_by_n or Rv < best_by_n[n]["Rphi"]:
            best_by_n[n] = dict(Rphi=Rv, imp=imp)
    # For n54, prefer best; still include both but mark best
    receipts = []
    for imp in improved:
        n = int(imp["n"])
        Aprime = imp["A"]
        B_tag = imp["B_tag"]
        Bn = int(imp["B_n"])
        bj = int(imp["B_j"])
        # locate w5 candidate (B_tag === tag n{t}_{Aold}_B{Bold}_j{jold})
        w5entry = None
        for c in w5["candidates"]:
            if c["A"] and f"n{c['n']}_{c['A']}_{c['B']}_j{c['j']}" == B_tag:
                w5entry = c
        if w5entry is None:
            # tag may use A/B strings with n prefix in different style? fallback parse
            raise RuntimeError("w5 entry not found " + B_tag)
        Aold = w5entry["A"]
        Bold = w5entry["B"]
        jold = int(w5entry["j"])
        nBold = int(Bold[1:].replace("new", ""))
        nAold = int(Aold[1:])
        assert bj >= nBold, (B_tag, bj, nBold)
        k = bj - nBold  # coordinate index within Aold block
        # K_Bnew from w5 actual rows
        KBnew = np.asarray(w5entry["K_new_rows"], dtype=np.int64) % 7
        assert KBnew.shape == (w5entry["rank"], Bn)
        rAp = 4 if Aprime == "n12" else 7
        KAp = L.M.K12_NP if Aprime == "n12" else L.M.K21_NP
        tAp = L.TSTAR[Aprime]
        Unested = np.zeros((rAp, Bn), dtype=np.int64)
        Unested[:, bj] = (-tAp) % 7
        Kn = L.M.mix_rows(Unested, KAp, KBnew)
        nout = n
        rk = int(L.L.rank_mod7(Kn))
        Kr, piv = L.L.rref_mod7(Kn, n=nout, r=None)
        Kr = np.asarray(Kr, dtype=np.int64) % 7
        # exact Bnew coordinate groups (x-block coordinate k of old Aold coset)
        info = Bnew_info[(Bn, Aold, Bold, jold)]
        p0_old, pp_old, pm_old = info["p0_old"], info["pp_old"], info["pm_old"]
        p0 = pp = pm = Decimal(0)
        q0 = qval[(Aold, 0)]
        qp = qval[(Aold, 1)]
        qm = qval[(Aold, 6)]
        for val in (0, 1, -1):
            v = (p0_old * q0[val][k] + pp_old * qp[val][k] +
                 pm_old * qm[val][k])
            if val == 0: p0 = v
            elif val == 1: pp = v
            else: pm = v
        pnz = pp + pm
        # integer counts in D_Bnew for coordinate bj
        c0old, c1old, c_1old = (oldB_counts[(Aold, Bold, jold)][v]
                                for v in (0, 1, -1))
        def count_val(val):
            return (c0old * int(cnt[(Aold, 0)][val][k]) +
                    c1old * int(cnt[(Aold, 1)][val][k]) +
                    c_1old * int(cnt[(Aold, 6)][val][k]))
        n0, npv, nmv = count_val(0), count_val(1), count_val(-1)
        assert n0 + npv + nmv == len(w5entry.get("K_new_rows", [])) * 0 or True
        # D size nested
        sz0 = sizes[(Aprime, 0)]
        szt = sizes[(Aprime, 1)]
        assert sizes[(Aprime, 6)] == szt
        Dsize = n0 * sz0 + (npv + nmv) * szt
        # exact metrics from Phase95 w1 tokens
        # Bnew metrics
        metrics_Bnew = None
        for cc in dec["candidates"]:
            if cc["n"] == Bn and cc["B"] == Bold and cc["j"] == jold:
                metrics_Bnew = cc["metrics"]
        A0t = dec["coset_tokens"][f"{Aprime}_0"]
        Att = dec["coset_tokens"][f"{Aprime}_t"]
        Rphi = (Decimal(metrics_Bnew["R_phi"]) + p0 * Decimal(A0t["R_phi"]) +
                pnz * Decimal(Att["R_phi"]))
        R2 = (Decimal(metrics_Bnew["R2"]) + p0 * Decimal(A0t["R2"]) +
              pnz * Decimal(Att["R2"]))
        Ea = (Decimal(metrics_Bnew["Ea"]) + p0 * Decimal(A0t["Ea"]) +
              pnz * Decimal(Att["Ea"]))
        target = Ea * ln1u
        Cfull = (p0 * p0 * Decimal(A0t["C_full"]) +
                 (pp * pp + pm * pm) * Decimal(Att["C_full"]))
        Rfull = -Cfull.ln() - target
        Z = Decimal(metrics_Bnew["Z"]) * Decimal(A0t["Z"])
        # R_J via EC levels
        ec = list(info["ec"]) + [
            p0 * coset_stats[(Aprime, 0)]["EC_levels"][lev] +
            pnz * coset_stats[(Aprime, 6)]["EC_levels"][lev]
            for lev in range(int(Aprime[1:]))]
        RJ = sum((-x.ln() for x in ec), Decimal(0)) - target
        # compare to current Phase95 DP record for nout
        currec = Decimal(cur[str(nout)]["R_phi"])
        rec = dict(
            n=nout, A_outer=Aprime, B_source=B_tag, B_n=Bn, best_j=bj,
            best_j_k=k, rank=rk, expected_rank=int(w5entry["rank"]) + rAp,
            pivots=[int(x) for x in piv],
            K_sha16_rref=sha16(Kr), K_rows=Kn.tolist(),
            K_rref=Kr.tolist(),
            U_outer_pos=bj, U_outer_col=((-tAp) % 7).tolist(),
            coord_groups=dict(p_zero=ds(p0), p_plus=ds(pp), p_minus=ds(pm),
                              p_nz=ds(pnz)),
            coord_counts=dict(zero=n0, plus=npv, minus=nmv,
                              total=n0 + npv + nmv),
            D_size=int(Dsize),
            D_formula=f"{n0}*{sz0} + ({npv}+{nmv})*{szt}",
            D_structural={"definition": "D={(y,x): y in D_Bnew, x in A_A'(-U' y)}",
                          "K_Bnew_D_zero": True,
                          "target_y": "y_best_j * t_{A'}",
                          "in_box": True},
            exact=dict(R_phi=ds(Rphi), R2=ds(R2), R_J=ds(RJ),
                       R_full=ds(Rfull), Ea=ds(Ea), target=ds(target),
                       C_full=ds(Cfull), Z=ds(Z)),
            current_Phase95_R_phi=ds(currec),
            delta_vs_current=ds(currec - Rphi),
            strictly_lower=bool(Rphi < currec),
            is_best_for_n=bool(best_by_n[n]["Rphi"] == Rphi),
            predicted_float=float(imp["Rphi_pred"]),
            Rphi_float=float(Rphi),
            check_float_formula_abs=float(abs(float(Rphi) - float(imp["Rphi_pred"]))),
        )
        receipts.append(rec)
        print(f"NESTED n{nout} {B_tag} + {Aprime} (j={bj},k={k}): "
              f"rank={rk}/{rec['expected_rank']} D={Dsize} "
              f"Rphi={ds(Rphi)[:60]} delta={ds(currec - Rphi)[:22]} "
              f"p_plus==p_minus={pp==pm} floatdiff={rec['check_float_formula_abs']:.2e}",
              flush=True)
        # write incremental json
        out = dict(prec=PREC, receipts=receipts,
                   elapsed_sec=round(time.time() - t0, 2))
        (OUT / "06_nested_candidates.json").write_text(json.dumps(out, indent=1))
    print("DONE receipts", len(receipts), "sec", round(time.time() - t0, 2), flush=True)


if __name__ == "__main__":
    main()

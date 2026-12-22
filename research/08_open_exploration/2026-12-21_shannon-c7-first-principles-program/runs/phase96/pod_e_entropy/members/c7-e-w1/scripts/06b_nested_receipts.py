#!/usr/bin/env python3
"""Phase96 c7-e-w1: FAST actual nested K + exact Decimal receipts.

Uses the Phase95 w1/w5 exact Decimal tokens (no fresh decimal_stats_D) and
fast exact Decimal weight histograms for the coordinate groups.  Emits
outputs/06_nested_candidates.json with actual K_nested rows, rank/RREF,
D formula/counts and exact Decimal R_phi,R2,R_full,Ea,target,C_full,Z.
(R_J is not recomputed here; w5 audit has the independent receipts.)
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
    improved = nested["improvements"]
    w5c = {c["n"]: c for c in w5["candidates"]}

    # coset rows + exact qval (fast via wt histograms)
    coset_rows = {}
    qval = {}
    cnt = {}
    sizes = {}
    for Aname in ("n21", "n12"):
        t = L.TSTAR[Aname]
        for c in (0, 1, 6):
            code = int(L.L.encode_mod7(((c * t) % 7)[None, :])[0])
            if Aname == "n21":
                rows, wt = L.L.N21CosetEngine().coset(int(code))
            else:
                T = L.L.ternary(12)
                Tm = L.L.ternary_mod(12).astype(np.int32)
                S = (Tm @ L.M.K12_NP.T.astype(np.int32)) % 7
                cc = L.L.encode_mod7(S)
                idx = np.flatnonzero(cc == code)
                rows = T[idx].astype(np.int8)
                wt = (rows != 0).sum(axis=1).astype(np.int16)
            key = (Aname, c)
            coset_rows[key] = (rows, wt)
            sizes[key] = len(rows)
            nA = rows.shape[1]
            wt_np = wt.astype(int)
            maxw = int(wt_np.max())
            uw = [u1 ** w for w in range(maxw + 1)]
            histall = np.bincount(wt_np, minlength=maxw + 1)
            Z = sum((Decimal(int(x)) * uw[w] for w, x in enumerate(histall) if x),
                    Decimal(0))
            qd = {}
            cd = {}
            for val in (0, 1, -1):
                arr = []
                for k in range(nA):
                    mask = rows[:, k] == val
                    hist = np.bincount(wt_np[mask], minlength=maxw + 1)
                    s = sum((Decimal(int(x)) * uw[w]
                             for w, x in enumerate(hist) if x), Decimal(0))
                    arr.append(s / Z)
                qd[val] = arr
                cd[val] = np.array([int((rows[:, k] == val).sum())
                                    for k in range(nA)])
            qval[key] = qd
            cnt[key] = cd
            print("coset ready", key, "size", len(rows), "sec", round(time.time() - t0, 1),
                  flush=True)

    # old B D counts for the mixing column
    oldB_counts = {}
    oldBbuild = {}
    for c in w5["candidates"]:
        Bold = c["B"]
        if Bold not in oldBbuild:
            oldBbuild[Bold] = L.build_B(Bold)
        col = oldBbuild[Bold]["D"][:, int(c["j"])]
        oldB_counts[(c["n"])] = {0: int((col == 0).sum()),
                                 1: int((col == 1).sum()),
                                 -1: int((col == -1).sum())}

    receipts = []
    for imp in improved:
        nout = int(imp["n"])
        Aprime = imp["A"]
        B_tag = imp["B_tag"]
        Bn = int(imp["B_n"])
        bj = int(imp["B_j"])
        w5entry = w5c[Bn]
        Aold, Bold, jold = w5entry["A"], w5entry["B"], int(w5entry["j"])
        nBold = int(Bold[1:].replace("new", ""))
        assert bj >= nBold
        k = bj - nBold
        KBnew = np.asarray(w5entry["K_new_rows"], dtype=np.int64) % 7
        rAp = 4 if Aprime == "n12" else 7
        KAp = L.M.K12_NP if Aprime == "n12" else L.L.K21_NP
        tAp = L.TSTAR[Aprime]
        Unested = np.zeros((rAp, Bn), dtype=np.int64)
        Unested[:, bj] = (-tAp) % 7
        Kn = L.M.mix_rows(Unested, KAp, KBnew)
        rk = int(L.L.rank_mod7(Kn))
        Kr, piv = L.L.rref_mod7(Kn, n=nout, r=None)
        Kr = np.asarray(Kr, dtype=np.int64) % 7
        yg = w5entry["y_j_class_probs_decimal"]
        p0_old = Decimal(yg["zero"])
        pp_old = Decimal(yg["plus"])
        pm_old = Decimal(yg["minus"])
        q0, qp, qm = qval[(Aold, 0)], qval[(Aold, 1)], qval[(Aold, 6)]
        p0 = p0_old * q0[0][k] + pp_old * qp[0][k] + pm_old * qm[0][k]
        pp = p0_old * q0[1][k] + pp_old * qp[1][k] + pm_old * qm[1][k]
        pm = p0_old * q0[-1][k] + pp_old * qp[-1][k] + pm_old * qm[-1][k]
        pnz = pp + pm
        c0o, c1o, cmo = (oldB_counts[Bn][v] for v in (0, 1, -1))
        def count_val(val):
            return (c0o * int(cnt[(Aold, 0)][val][k]) +
                    c1o * int(cnt[(Aold, 1)][val][k]) +
                    cmo * int(cnt[(Aold, 6)][val][k]))
        n0, npv, nmv = count_val(0), count_val(1), count_val(-1)
        sz0, szt = sizes[(Aprime, 0)], sizes[(Aprime, 1)]
        Dsize = n0 * sz0 + (npv + nmv) * szt
        # exact metrics: Bnew from w5 230-digit; A' cosets from w1 tokens
        A0t = dec["coset_tokens"][f"{Aprime}_0"]
        Att = dec["coset_tokens"][f"{Aprime}_t"]
        Rphi_B = Decimal(w5entry["R_phi_decimal230"])
        R2_B = Decimal(w5entry["R2_decimal230"])
        Ea_B = Decimal(w5entry["Ea_decimal230"])
        target_B = Decimal(w5entry["target_decimal230"])
        Cfull_B = Decimal(w5entry["C_full_decimal230"])
        Z_B = Decimal(w5entry["Z_decimal230"])
        Rphi = Rphi_B + p0 * Decimal(A0t["R_phi"]) + pnz * Decimal(Att["R_phi"])
        R2 = R2_B + p0 * Decimal(A0t["R2"]) + pnz * Decimal(Att["R2"])
        Ea = Ea_B + p0 * Decimal(A0t["Ea"]) + pnz * Decimal(Att["Ea"])
        target = Ea * ln1u
        Cfull = p0 * p0 * Decimal(A0t["C_full"]) + (pp * pp + pm * pm) * Decimal(Att["C_full"])
        Rfull = -Cfull.ln() - target
        Z = Z_B * Decimal(A0t["Z"])
        currec = Decimal(cur[str(nout)]["R_phi"])
        rec = dict(
            n=nout, A_outer=Aprime, B_source=B_tag, B_n=Bn, best_j=bj,
            x_block_k=k, rank=rk, expected_rank=int(w5entry["rank"]) + rAp,
            pivots=[int(x) for x in piv],
            matrix_sha16_rref=sha16(Kr),
            K_rows=Kn.tolist(), K_rref=Kr.tolist(),
            U_outer_column_index=bj, U_outer_column=((-tAp) % 7).tolist(),
            coord_groups=dict(zero=str(p0), plus=str(pp), minus=str(pm),
                              nz=str(pnz), pp_equals_pm=bool(pp == pm)),
            coord_counts=dict(zero=n0, plus=npv, minus=nmv,
                              total=n0 + npv + nmv),
            D_size=int(Dsize),
            D_formula=f"{n0}*{sz0} + ({npv}+{nmv})*{szt}",
            D_structural={"definition": "D_new={(y,x): y in D_B', x in A_A'(-U' y)}",
                          "target": "(-U' y)=y_best_j * t_{A'}",
                          "y_in_D_Bprime": True, "in_box": True,
                          "unique": True},
            exact=dict(R_phi=str(Rphi), R2=str(R2), R_J=None,
                       R_full=str(Rfull), Ea=str(Ea), target=str(target),
                       C_full=str(Cfull), Z=str(Z)),
            current_Phase95_R_phi=str(currec),
            delta_vs_current=str(currec - Rphi),
            strictly_lower=bool(Rphi < currec),
            is_best_for_n=bool(min(Decimal(i["Rphi_pred"])
                                   for i in improved if int(i["n"]) == nout) ==
                               Decimal(imp["Rphi_pred"])),
            predicted_float=float(imp["Rphi_pred"]),
            Rphi_float=float(Rphi),
            check_float_formula_abs=float(abs(float(Rphi) - float(imp["Rphi_pred"]))),
        )
        receipts.append(rec)
        print(f"NESTED n{nout} {B_tag}+{Aprime}: rank={rk}/{rec['expected_rank']} "
              f"D={Dsize} Rphi={str(Rphi)[:62]} delta={str(currec-Rphi)[:20]} "
              f"pp==pm={pp==pm} fd={rec['check_float_formula_abs']:.1e}", flush=True)
        (OUT / "06_nested_candidates.json").write_text(
            json.dumps(dict(prec=PREC, receipts=receipts,
                            elapsed_sec=round(time.time() - t0, 2)), indent=1))
    print("DONE", len(receipts), "receipts sec", round(time.time() - t0, 2), flush=True)


if __name__ == "__main__":
    main()

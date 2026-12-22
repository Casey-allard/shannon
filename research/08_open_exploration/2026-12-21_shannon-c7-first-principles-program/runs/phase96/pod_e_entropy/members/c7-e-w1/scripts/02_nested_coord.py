#!/usr/bin/env python3
"""Phase96 c7-e-w1: nested F2 mixing (improved records used as source B).

If K_B' is a Phase95 improved kernel (B block) and K_A is a hitting coset
block (A in {n21,n12}), then K_new = [[U,K_A],[K_B',0]] is valid and
  Rphi_new = Rphi(K_B') + R_A(0) - delta_A * pnz_B'(functional).
For a single-column functional a=e_j we need only the coordinate masses of
D_B'.  For a y-block coordinate these equal the old B's masses; for an
x-block (A-block) coordinate
  pnz_B'(x_k) = sum_y p_old(y) q_k(t_y),
where q_k(t) is the weighted nonzero mass of coordinate k in A(t).

This script computes q_k for A=n21/n12 at t=0 and +-t_A (single-column
sources map y_j -> 0 or +-t_A), then the best single-column nested candidate
for every Phase95 new record and A' in {n21,n12}, comparing with the Phase95
DP record table.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as L

OUT = HERE.parent / "outputs"
P95_W5 = HERE.parents[4] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w5" / "outputs"


def coset_rows(A, code):
    """Rows x (nA) and weights wt of A(t) for code t, plus i.e. ternary vectors."""
    nA = int(A[1:])
    rows = []
    wts = []
    if nA == 12:
        T = L.L.ternary(12)
        Tm = L.L.ternary_mod(12).astype(np.int32)
        S = (Tm @ L.M.K12_NP.T.astype(np.int32)) % 7
        cc = L.L.encode_mod7(S)
        idx = np.flatnonzero(cc == code)
        rows = T[idx]
        wts = (rows != 0).sum(axis=1).astype(np.int16)
    else:
        E = L.L.N21CosetEngine()
        rows, wts = E.coset(int(code))
    return rows, wts


def coset_coord_mass(A, code):
    """q_k(code) = weighted probability x_k != 0 in A(code), k=0..nA-1."""
    rows, wts = coset_rows(A, code)
    nA = rows.shape[1]
    w = L.U ** wts.astype(np.float64)
    Z = float(w.sum())
    q = np.zeros(nA)
    for k in range(nA):
        q[k] = float(w[rows[:, k] != 0].sum() / Z)
    return q, int(len(rows)), Z


def new_record_specs():
    """(tag, Aname_used, Bname, j, nout, Rphi_decimal_string)."""
    dec = json.loads((L.P95_W1_OUT / "06_decimal_candidates.json").read_text())
    specs = []
    for c in dec["candidates"]:
        if not c["improves_current"]:
            continue
        specs.append(dict(tag=c["tag"], Aname=c["Aname"], Bname=c["Bname"],
                          j=int(c["j"]), nout=int(c["nout"]),
                          Rphi=c["metrics"]["R_phi"]))
    # keep best per nout
    best = {}
    for s in specs:
        n = s["nout"]
        if n not in best or float(s["Rphi"]) < float(best[n]["Rphi"]):
            best[n] = s
    return [best[n] for n in sorted(best)]


def main():
    t0 = time.time()
    report = dict(q={}, candidates=[], improvements=[], elapsed=None)
    # coordinate masses for cosets of A
    qA = {}
    codesA = {}
    for Aname in ("n21", "n12"):
        t = L.TSTAR[Aname]
        qA[Aname] = {}
        codesA[Aname] = {}
        for c in (0, 1, 6):
            code = int(L.L.encode_mod7(((c * t) % 7)[None, :])[0])
            q, sz, Z = coset_coord_mass(Aname, code)
            qA[Aname][c] = q
            codesA[Aname][c] = code
            print(f"q {Aname} c={c} code={code} size={sz} Z={Z:.9f} "
                  f"max_q={q.max():.9f} argmax={int(np.argmax(q))}", flush=True)
    report["q"] = {A: {str(c): q.tolist() for c, q in d.items()}
                   for A, d in qA.items()}
    # verify q(0),q(1) consistency with explicit n24new direct pnz
    B3 = L.build_B("n3")
    B24new = L.new_B_from_mix("n24new", "n21", B3, np.array([1, 0, 0]))
    bc_direct, allc_direct = L.max_coordinate_pnz(B24new)
    # formula: y-block coords 0..2 have old pnz (0.254749), x-block 3..23
    pnz_formula = []
    bc3, allc3 = L.max_coordinate_pnz(B3)
    for j in range(3):
        pnz_formula.append(allc3[j]["pnz"])
    p0 = allc3[0]["p0"]
    pnz3 = allc3[0]["pnz"]
    q0 = qA["n21"][0]
    qt = qA["n21"][1]
    for k in range(21):
        pnz_formula.append(float(p0 * q0[k] + pnz3 * qt[k]))
    diff = max(abs(pnz_formula[j] - allc_direct[j]["pnz"]) for j in range(24))
    report["n24new_coord_formula_check"] = dict(
        max_abs_diff=float(diff),
        direct_best=float(bc_direct["pnz"]), direct_best_j=int(bc_direct["j"]),
        formula_best=float(max(pnz_formula)),
        formula_best_j=int(np.argmax(pnz_formula)))
    print("n24new coord formula check diff", diff,
          "best", max(pnz_formula), int(np.argmax(pnz_formula)), flush=True)

    # current Phase95 DP records
    w5 = json.loads((P95_W5 / "ptc_phase95_propagation_audit.json").read_text())
    cur = w5["new_DP_records"]
    # also old table
    # for each new record compute full coordinate pnz via formula (we need old
    # B coordinate masses p_c for c=0,+-1).  Build old B direct only for small.
    # For mixed source records, the y-block is old B; x-block is old A block.
    # new record specs: for each, record the best nested coordinate pnz.
    oldB_pnz = {}
    for Bname in ("n3", "n12", "n15", "n18", "n21", "n24", "n27", "n30new"):
        B = L.build_B(Bname)
        bc, allc = L.max_coordinate_pnz(B)
        oldB_pnz[Bname] = dict(best=bc, all=allc)
        print(f"old B {Bname}: best pnz={bc['pnz']:.12f} j={bc['j']}", flush=True)

    for spec in new_record_specs():
        nout = spec["nout"]
        Aold = spec["Aname"]
        Bold = spec["Bname"]
        j = spec["j"]
        nAold = int(Aold[1:])
        # coordinate p masses of D_Bold in column j
        allc = oldB_pnz[Bold]["all"]
        # need p0, pp, pm for column j (and full value masses if j maps to t*?)
        c = allc[j]
        p0, pp, pm = c["p0"], c["pp"], c["pm"]
        # coordinate pnz of new record D_Bnew (n=nAold+nBold)
        nBold = len(allc)
        pnz_new = np.zeros(nAold + nBold)
        for jj in range(nBold):
            pnz_new[jj] = allc[jj]["pnz"]  # y-block unchanged (hitting A)
        q0 = qA[Aold][0]
        qt = qA[Aold][1]
        for k in range(nAold):
            pnz_new[nBold + k] = float(p0 * q0[k] + (pp + pm) * qt[k])
        best_j = int(np.argmax(pnz_new))
        best_pnz = float(pnz_new[best_j])
        rec = dict(tag=spec["tag"], n=nout, Rphi_Bnew=spec["Rphi"],
                   coord_best_j=best_j, coord_best_pnz=best_pnz,
                   coord_best_side=("y" if best_j < nBold else "x"),
                   coord_best_orig_j=(best_j if best_j < nBold
                                      else best_j - nBold),
                   pnz_new=[float(x) for x in pnz_new])
        # nested in A'=n21 and n12
        for Aprime in ("n21", "n12"):
            nAp = int(Aprime[1:])
            nout2 = nout + nAp
            tab = L.scalar_coset_table(Aprime)
            delta = float(tab[0] - tab[1])
            R = float(spec["Rphi"]) + float(tab[0]) - delta * best_pnz
            target = dict(n=nout2, A=Aprime, B_tag=spec["tag"],
                          B_n=nout, B_j=best_j, pnz=best_pnz,
                          Rphi_pred=repr(R), delta=delta)
            currec = cur.get(str(nout2))
            if currec is not None:
                curval = currec["R_phi"] if isinstance(currec, dict) else currec
                target["current"] = curval
                target["improves"] = bool(R < float(curval) - 1e-12)
                target["gap"] = float(R - float(curval))
                if target["improves"]:
                    report["improvements"].append(target)
            rec["nested_" + Aprime] = target
            if currec is not None:
                print(f"nested {spec['tag']} + {Aprime} -> n{nout2}: "
                      f"R={R:.15f} cur={float(curval):.15f} "
                      f"improves={target['improves']} pnz={best_pnz:.9f} "
                      f"bestcoord={best_j}({rec['coord_best_side']})", flush=True)
        report["candidates"].append(rec)
    report["elapsed"] = round(time.time() - t0, 2)
    (OUT / "02_nested_coord.json").write_text(json.dumps(report, indent=1))
    print("improvements:", [(x["n"], x["A"], x["B_tag"]) for x in report["improvements"]],
          flush=True)
    print("elapsed", report["elapsed"], flush=True)


if __name__ == "__main__":
    main()

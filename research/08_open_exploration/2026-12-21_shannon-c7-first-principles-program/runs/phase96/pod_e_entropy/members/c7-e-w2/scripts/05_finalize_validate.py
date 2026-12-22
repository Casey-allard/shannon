#!/usr/bin/env python3
"""p96-w2 final validation of the eight best nested single-column records:
actual K_nested matrices, rank, RREF, D count formula, exact Decimal p-groups
from independent coset/base decomposition, and exact Decimal Rphi/R2/Ea/
target/C_full/R_full via the audited Phase95 mixture formulas.  Fresh exact
p-groups; Phase95 factor/coset tokens are read from the audited w5/w2 files."""
from __future__ import annotations
import hashlib, json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEM = HERE.parent; OUT = MEM / "outputs"; WORK = MEM / "work"
RUNS = HERE.parents[4]
P95W2 = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w2"
P95W1 = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1"
sys.path.insert(0, str(P95W2 / "scripts"))
import lib95 as L
import importlib.util
_spec = importlib.util.spec_from_file_location("lib94_w1_copy", P95W1 / "scripts" / "lib94_copy.py")
L94 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(L94)
U1 = L.U1
PREC = 160
getcontext().prec = PREC + 20

# best nested records per length from our 03_nested_predict
# (n_out, B'record n, target A' n, coordinate j in D_{B'})
BEST = {45: (24, 21, 13), 54: (42, 12, 34), 57: (36, 21, 28),
        60: (39, 21, 31), 63: (42, 21, 34), 66: (45, 21, 37),
        69: (48, 21, 40), 72: (51, 21, 43)}
TARGETS = {"n21": dict(K=L.K21, t=np.array([0, 0, 3, 0, 0, 6, 0]), n=21),
           "n12": dict(K=L.K12, t=np.array([0, 0, 0, 5]), n=12)}
PARENT = {24: ("n21", "3", 0, 3), 33: ("n12", "21", 10, 21),
          36: ("n21", "15", 8, 15), 39: ("n21", "18", 16, 18),
          42: ("n21", "21", 10, 21), 45: ("n21", "24old", 10, 24),
          48: ("n21", "27", 16, 27), 51: ("n21", "30", 22, 30)}
REC_RANK = {24: 8, 33: 11, 36: 12, 39: 13, 42: 14, 45: 15, 48: 16, 51: 17}


def h16(K):
    return hashlib.sha256(np.ascontiguousarray(K, dtype=np.int8).tobytes()).hexdigest()[:16]


def main():
    t0 = time.time()
    u1, ln1u, pi = L94.dec_consts(PREC)
    dec = json.loads((P95W1 / "outputs" / "06_decimal_candidates.json").read_text())
    CT = dec["coset_tokens"]
    cands = {c["tag"]: c for c in dec["candidates"]}
    tags = {24: "n24_A21_B3_j0", 33: "n33_A12_B21_j10", 36: "n36_A21_B15_j8",
            39: "n39_A21_B18_j16", 42: "n42_A21_B21_j10", 45: "n45_A21_B24_j10",
            48: "n48_A21_B27_j16", 51: "n51_A21_B30new_j22"}
    Kcand = {c["n"]: np.array(c["K_new"], dtype=np.int64) % 7
             for c in json.loads((P95W2 / "outputs" / "08_validate_candidates.json").read_text())["candidates"]}
    pnzd = json.loads((OUT / "02_nested_pnz.json").read_text())
    pred = json.loads((OUT / "03_nested_predict.json").read_text())
    # coset cache of parent (used only to compute exact p-groups)
    parent_coset = {}

    def coset_rows(pname, tvec):
        key = (pname, tuple(int(x) for x in tvec))
        if key not in parent_coset:
            P = TARGETS[pname]
            eng = L.CosetEngine(P["K"])
            rows, wt = eng.coset(np.asarray(tvec, dtype=np.int64))
            parent_coset[key] = (rows.astype(np.int64), wt.astype(np.int64))
        return parent_coset[key]

    out = {}
    for nout in (45, 54, 57, 60, 63, 66, 69, 72):
        nr, An, jbest = BEST[nout]
        pname, base, j0, nB = PARENT[nr]
        nAparent = TARGETS[pname]["n"]
        nA0 = TARGETS[pname]["n"]
        # base D and class weights
        Zd = np.load(WORK / f"D_{base}.npz")
        D = Zd["D"].astype(np.int64); wt = Zd["wt"].astype(np.int64)
        maxw = int(wt.max())
        upow = [u1 ** i for i in range(maxw + 1)]
        nB = D.shape[1]
        col = D[:, j0]
        # class weight sums (Decimal)
        BW = {}
        for v in (0, 1, -1):
            m = col == v
            h = np.bincount(wt[m], minlength=maxw + 1)
            BW[v] = sum(Decimal(int(c)) * upow[w] for w, c in enumerate(h) if c)
        ZB = BW[0] + BW[1] + BW[-1]
        # nested p-groups from exact pnz decomposition: compute in Decimal directly
        jj = jbest - nB
        assert jj >= 0, (nr, jbest, nB)  # all best nested columns are x-side
        pgroup = {0: Decimal(0), 1: Decimal(0), -1: Decimal(0)}
        ZA_num = None
        for v in (0, 1, -1):
            if v == 0:
                tv = np.zeros_like(TARGETS[pname]["t"])
            elif v == 1:
                tv = TARGETS[pname]["t"]
            else:
                tv = (-TARGETS[pname]["t"]) % 7
            rows, wtx = coset_rows(pname, tv)
            h = np.bincount(wtx, minlength=int(wtx.max()) + 1)
            wtot = sum(Decimal(int(c)) * (u1 ** w) for w, c in enumerate(h) if c)
            ZA_num = wtot if ZA_num is None else ZA_num
            assert abs(wtot - ZA_num) < ZA_num * Decimal("1e-90"), "hitting Z mismatch"
            xcol = rows[:, jj]
            for s in (0, 1, -1):
                m = xcol == s
                hs = np.bincount(wtx[m], minlength=int(wtx.max()) + 1)
                sum_s = sum(Decimal(int(c)) * (u1 ** w) for w, c in enumerate(hs) if c)
                pgroup[s] += BW[v] * sum_s
        Ztot = ZB * ZA_num
        pgroup = {s: val / Ztot for s, val in pgroup.items()}
        assert abs(float(pgroup[0] + pgroup[1] + pgroup[-1]) - 1.0) < Decimal("1e-100")
        p0, pp, pm = pgroup[0], pgroup[1], pgroup[-1]
        assert abs(float(p0 + pp + pm - 1)) < 1e-100
        # candidate matrix K_nested = [[U', K_A'],[K_B',0]]
        A = TARGETS[f"n{An}"]
        K_A = A["K"]; nA = A["n"]; rA = K_A.shape[0]
        K_B = Kcand[nr]
        W = np.zeros((rA, K_B.shape[1]), dtype=np.int64)
        W[:, jbest] = (-A["t"]) % 7  # so -W z = z_j * t_A'
        Knew = np.zeros((rA + K_B.shape[0], nA + K_B.shape[1]), dtype=np.int64)
        Knew[:rA, :K_B.shape[1]] = W
        Knew[:rA, K_B.shape[1]:] = K_A
        Knew[rA:, :K_B.shape[1]] = K_B
        rk, piv = L.rank_mod7(Knew)
        assert rk == Knew.shape[0] == REC_RANK[nr] + rA, (nout, rk, Knew.shape)
        # D count and formula from 03
        pentry = next(r for r in pred["all"] if r["n"] == nout and r["Bn"] == nr and r["An"] == f"n{An}")
        assert pentry["bestj"] == jbest
        # exact decimal metrics
        Bdec = {k: Decimal(cands[tags[nr]]["metrics"][k]) for k in
                ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z")}
        A0 = {k: Decimal(CT[f"n{An}_0"][k]) for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z")}
        At = {k: Decimal(CT[f"n{An}_t"][k]) for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z")}
        pmix = pp + pm
        Rphi = Bdec["R_phi"] + p0 * A0["R_phi"] + pmix * At["R_phi"]
        R2 = Bdec["R2"] + p0 * A0["R2"] + pmix * At["R2"]
        Ea = Bdec["Ea"] + p0 * A0["Ea"] + pmix * At["Ea"]
        target = Ea * ln1u
        Cfull = p0 * p0 * A0["C_full"] + (pp * pp + pm * pm) * At["C_full"]
        Rfull = -Cfull.ln() - target
        rec = dict(n=nout, B_record=nr, target_A=f"n{An}", j=jbest, rank=int(rk),
                   pivots=[int(x) for x in piv], K_new=Knew.tolist(), K_sha16=h16(Knew),
                   p_groups=dict(p0=str(p0), pp=str(pp), pm=str(pm)),
                   pnz_float=float(pp + pm),
                   pnz_from_02=float(pnzd[str(nr)]["pnz"][jbest]),
                   D_size=int(pentry["Dsize"]), D_formula=pentry["Dformula"],
                   Rphi_decimal=str(Rphi), Rphi_float=float(Rphi),
                   R2_decimal=str(R2), R2_float=float(R2),
                   Ea_decimal=str(Ea), target_decimal=str(target),
                   C_full_decimal=str(Cfull), Rfull_float=float(Rfull),
                   phase95_current_Rphi_dec=str(dec["candidates"][0]["current_Rphi_dec"]),
                   improves_phase95=bool(float(Rphi) < pentry["cur95"]),
                   gap_to_phase95=float(float(Rphi) - pentry["cur95"]))
        out[str(nout)] = rec
        print(f"n{nout} B'=n{nr} A'=n{An} j={jbest} rank={rk} sha={rec['K_sha16']} "
              f"pnz={float(pp+pm):.15f} D={pentry['Dsize']} Rphi={str(Rphi)[:60]} "
              f"gap={rec['gap_to_phase95']:.9e}", flush=True)
    (OUT / "05_nested_validate.json").write_text(json.dumps(out, indent=1))
    print("saved 05_nested_validate.json sec", round(time.time() - t0, 2), flush=True)


if __name__ == "__main__":
    main()

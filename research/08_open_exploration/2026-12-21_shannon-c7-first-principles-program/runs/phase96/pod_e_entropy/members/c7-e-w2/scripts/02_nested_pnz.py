#!/usr/bin/env python3
"""p96-w2: independently compute the weighted coordinate nonzero
probabilities pnz_new[j] on every Phase95 record D-block, from the factor
decomposition D_record = {(y,x): y in D_base, x in A_parent(-U0 y)}, without
enumerating the huge record D sets.  Also computes unweighted value counts
needed for nested D sizes."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEM = HERE.parent; WORK = MEM / "work"; OUT = MEM / "outputs"
RUNS = HERE.parents[4]
P95W2 = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w2"
sys.path.insert(0, str(P95W2 / "scripts"))
import lib95 as L
U1 = L.U1

RECORDS = {
    24: dict(parent="n21", base="3", j0=0),
    33: dict(parent="n12", base="21", j0=10),
    36: dict(parent="n21", base="15", j0=8),
    39: dict(parent="n21", base="18", j0=16),
    42: dict(parent="n21", base="21", j0=10),
    45: dict(parent="n21", base="24old", j0=10),
    48: dict(parent="n21", base="27", j0=16),
    51: dict(parent="n21", base="30", j0=22),
}
PARENTS = {
    "n21": dict(K=L.K21, t=np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64), n=21),
    "n12": dict(K=L.K12, t=np.array([0, 0, 0, 5], dtype=np.int64), n=12),
}
CAND = {c["n"]: c for c in json.loads((P95W2 / "outputs" / "08_validate_candidates.json").read_text())["candidates"]}


def main():
    t0 = time.time()
    # ---- parent cosets A(t=0) and A(t=t_A) ----
    parent_data = {}
    for pname, P in PARENTS.items():
        eng = L.CosetEngine(P["K"])
        r = P["K"].shape[0]; n = P["n"]
        cd = {}
        for lab, tv in (("0", np.zeros(r, dtype=np.int64)), ("t", P["t"])):
            rows, wt = eng.coset(tv.astype(np.int64))
            pw = U1 ** wt.astype(np.float64)
            Z = float(pw.sum())
            q = np.array([float(pw[rows[:, j] != 0].sum() / Z) for j in range(n)])
            c0 = np.array([int((rows[:, j] == 0).sum()) for j in range(n)])
            cp = np.array([int((rows[:, j] == 1).sum()) for j in range(n)])
            cm = np.array([int((rows[:, j] == -1).sum()) for j in range(n)])
            cd[lab] = dict(size=int(len(rows)), Z=Z, q=q, c0=c0, cp=cp, cm=cm)
            print(f"parent {pname} coset {lab}: size={len(rows)} Z={Z:.12g} qmax={q.max():.12g}", flush=True)
        parent_data[pname] = cd

    # ---- record pnz_new ----
    out = {}
    w1 = json.loads((RUNS / "phase96" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs" / "02_nested_coord.json").read_text())
    w1c = {c["tag"]: c for c in w1["candidates"]}
    tags = {24: "n24_A21_B3_j0", 33: "n33_A12_B21_j10", 36: "n36_A21_B15_j8",
            39: "n39_A21_B18_j16", 42: "n42_A21_B21_j10", 45: "n45_A21_B24_j10",
            48: "n48_A21_B27_j16", 51: "n51_A21_B30new_j22"}
    for nr, R in RECORDS.items():
        ZD = np.load(WORK / f"D_{R['base']}.npz")
        D = ZD["D"].astype(np.int64); wt = ZD["wt"]
        nB = D.shape[1]
        P = PARENTS[R["parent"]]; nA = P["n"]
        j0 = R["j0"]
        # verify U0 structure from candidate record matrix
        K = np.array(CAND[nr]["K_new"], dtype=np.int64) % 7
        rb = {24: 1, 33: 7, 36: 5, 39: 6, 42: 7, 45: 8, 48: 9, 51: 10}[nr]
        rA = K.shape[0] - rb
        U0 = K[:rA, :nB] % 7
        nzcols = np.nonzero(U0.any(axis=0))[0]
        assert list(nzcols) == [j0], (nr, nzcols, j0)
        ucol = U0[:, j0]
        if R["parent"] == "n12":
            expected = (-P["t"]) % 7
        else:
            expected = (-P["t"]) % 7
        assert np.array_equal(ucol, expected), (nr, ucol.tolist(), expected.tolist())
        # class by y_j0: t(y) = -U0 y = y_j0 * t_parent
        col = D[:, j0]
        vals, cnts = np.unique(col, return_counts=True)
        assert set(vals.tolist()) <= {-1, 0, 1}, (nr, vals)
        pw = U1 ** wt.astype(np.float64); ZB = float(pw.sum())
        Pclass = {}
        countclass = {}
        for v in (0, 1, -1):
            mask = col == v
            Pclass[v] = float(pw[mask].sum() / ZB)
            countclass[v] = int(mask.sum())
        cd = parent_data[R["parent"]]
        q0, qt = cd["0"]["q"], cd["t"]["q"]
        # y-side pnz: base coordinate stats (indep of class because Z_A hitting)
        pnz_y = []
        for j in range(nB):
            mask = D[:, j] != 0
            pnz_y.append(float(pw[mask].sum() / ZB))
        pnz_x = Pclass[0] * q0 + (Pclass[1] + Pclass[-1]) * qt
        pnz = np.array(pnz_y + pnz_x.tolist())
        # unweighted counts of coordinate values in D_record
        s0, st = cd["0"]["size"], cd["t"]["size"]
        c0_z = np.zeros(nB + nA, dtype=np.int64)
        cp_z = np.zeros(nB + nA, dtype=np.int64)
        cm_z = np.zeros(nB + nA, dtype=np.int64)
        for v in (0, 1, -1):
            sz = s0 if v == 0 else st
            ncl = countclass[v]
            # y-side: x count independent of x coordinate value
            for j in range(nB):
                c0_z[j] += ncl * sz
            # x-side: counts per value from parent coset
            cc = cd["0"] if v == 0 else cd["t"]
            c0_z[nB:] += ncl * cc["c0"]
            cp_z[nB:] += ncl * cc["cp"]
            cm_z[nB:] += ncl * cc["cm"]
        # y-side exact counts for coordinate values, weighted by fiber sizes by class of that row
        # iterate rows (base sizes <= 355543)
        fib = np.where(col == 0, s0, st)  # fiber size for each y row
        for j in range(nB):
            dj = D[:, j]
            c0_z[j] = int(fib[dj == 0].sum())
            cp_z[j] = int(fib[dj == 1].sum())
            cm_z[j] = int(fib[dj == -1].sum())
        # note initial loop set y-side c0=c0? we overwrite all y-side now
        total = int(c0_z[0] and 0)
        # verify total count = sum over columns values consistent with ZD
        # total D_record size
        Drec_size = int((fib).sum())
        assert int(c0_z[0] + cp_z[0] + cm_z[0]) == Drec_size
        # compare w1
        w1pnz = np.array(w1c[tags[nr]]["pnz_new"])
        diff = float(np.max(np.abs(pnz - w1pnz)))
        print(f"record n{nr}: Drec_size={Drec_size} pnz max={pnz.max():.15f} at j={int(pnz.argmax())} "
              f"w1 maxdiff={diff:.3e} bestside={'x' if pnz.argmax() >= nB else 'y'} orig_j={int(pnz.argmax()) - (nB if pnz.argmax() >= nB else 0)}", flush=True)
        out[str(nr)] = dict(parent=R["parent"], base=R["base"], j0=j0, nB=nB, nA=nA,
                            Drec_size=Drec_size,
                            Pclass={str(k): Pclass[k] for k in (0, 1, -1)},
                            countclass={str(k): countclass[k] for k in (0, 1, -1)},
                            pnz=[float(x) for x in pnz],
                            pnz_y=[float(x) for x in pnz_y],
                            pnz_x=[float(x) for x in pnz_x],
                            c0=[int(x) for x in c0_z], cp=[int(x) for x in cp_z], cm=[int(x) for x in cm_z],
                            max_abs_diff_vs_w1=diff)
    out["parent"] = {pn: {lab: {k: (v.tolist() if isinstance(v, np.ndarray) else v)
                                 for k, v in cd[lab].items() if k != "q"} for lab in ("0", "t")}
                     for pn, cd in parent_data.items()}
    (OUT / "02_nested_pnz.json").write_text(json.dumps(out, indent=1))
    print("saved 02_nested_pnz.json sec", round(time.time() - t0, 2), flush=True)


if __name__ == "__main__":
    main()

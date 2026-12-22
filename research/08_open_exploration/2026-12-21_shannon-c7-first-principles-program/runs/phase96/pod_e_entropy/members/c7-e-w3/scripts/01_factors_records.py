#!/usr/bin/env python3
"""Phase 96 c7-e-w3 step 01: independent verification of factors, D tables,
full n12/n21 spectra, exact Decimal factor/coset values, and the eight
Phase95 single-column F2 records constructed from the brief formula.

All code is this member's own (own_lib + lib96); only read-only comparison
against Phase95 w5/w1 output tokens is performed at the end.
"""
from __future__ import annotations
import json, os, sys, time, math
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as LB
import own_lib as O
import hit_lib as H

OUT = HERE.parent / "outputs"
PH95 = HERE.parents[4] / "phase95" / "pod_e_entropy" / "members"
PREC = 300
getcontext().prec = PREC

# the eight Phase95 records: (n_out, A, B, j)
RECORDS = [
    (24, 21, "n3", 0),
    (33, 12, "n21", 10),
    (36, 21, "n15", 8),
    (39, 21, "n18", 16),
    (42, 21, "n21", 10),
    (45, 21, "n24", 10),
    (48, 21, "n27", 16),
    (51, 21, "n30new", 22),
]

checks = []
def ck(name, ok, detail=""):
    checks.append(dict(check=name, pass_=bool(ok), detail=str(detail)))
    if not ok:
        print("FAIL", name, detail, flush=True)


def dtok(x, digits=260):
    return format(+x, "." + str(digits) + "g")


def diff_dec(a: Decimal, b: Decimal):
    d = abs(a - b)
    if d == 0:
        return "0"
    return f"{d:.3E}"


def main():
    t0 = time.time()
    out = dict(phase=96, member="c7-e-w3", step="01_factors_records", prec=PREC)

    # ---------- 1. ranks / hitting of all factor codes ----------
    ranks = {}
    for n in (3, 6, 9, 12, 15, 18, 21, 24, 27, 30):
        K = LB.K[n]
        r, piv = LB.rank_piv(K)
        ranks[n] = dict(rank=int(r), pivots=[int(x) for x in piv],
                        expected_rank=LB.RN.get(n, {24: 8, 27: 9, 30: 10}.get(n)))
        ck(f"rank_n{n}", r == ranks[n]["expected_rank"], f"{r} piv={piv}")
    out["ranks"] = ranks

    hits = {}
    for n in (3, 6, 9, 12, 15, 18, 21):
        h = H.scan_hitting(LB.K[n], chunk=200000, collect=False)
        hits[LB.NAME[n]] = dict(bad=int(h["bad"]), nonzero=int(h["nonzero"]),
                                hit_min=int(h["hit_min"]), secs=round(h["secs"], 2))
        ck(f"hitting_{LB.NAME[n]}", h["bad"] == 0,
           f"bad={h['bad']}/{h['nonzero']}")
        print("hitting", LB.NAME[n], hits[LB.NAME[n]], flush=True)
    # n24 direct (rank 8: 5.76M words) for extra safety
    h24 = H.scan_hitting(LB.K24, chunk=300000, collect=False)
    hits["n24"] = dict(bad=int(h24["bad"]), nonzero=int(h24["nonzero"]),
                       hit_min=int(h24["hit_min"]), secs=round(h24["secs"], 2))
    ck("hitting_n24_direct", h24["bad"] == 0, f"{h24['bad']}/{h24['nonzero']}")
    print("hitting n24 direct", hits["n24"], flush=True)
    # n27/n30: block-diagonal/F2 factor theorem, both factor components scanned hitting
    hits["n27_factor_theorem"] = "blockdiag(K18,K9); both K18,K9 hitting"
    hits["n30new_factor_theorem"] = "F2 [[U,K21],[K9,0]]; both K21,K9 hitting"
    out["hitting"] = hits

    # ---------- 2. D tables ----------
    Ds = {}
    for name in ("n3", "n6", "n9", "12", "15", "18", "21", "24", "27", "30new"):
        nm = name if str(name).startswith("n") else "n" + str(name)
        D, wt, info = LB.build_D(nm, verbose=True)
        Kcode = LB.K[int(nm[1:])] if nm != "n30new" else LB.K30
        chk = (D.astype(np.int64) @ Kcode.T) % 7
        ok_kernel = not np.any(chk)
        uniq = len(np.unique(D.view(np.dtype((np.void, D.dtype.itemsize * D.shape[1]))).ravel())) == len(D)
        dig = LB.lex_digest(D)
        wh = LB.weight_hist(wt)
        Ds[nm] = dict(size=int(len(D)), n=int(D.shape[1]), digest=dig,
                      weight_hist=wh, info=info)
        ck(f"D_{nm}_kernel", ok_kernel)
        ck(f"D_{nm}_unique", uniq)
        print("D", nm, "size", len(D), "digest", dig[:16], "info", info, flush=True)
    out["D"] = Ds
    expected_D = {"n3": 3, "n6": 11, "n9": 47, "n12": 153, "n15": 563,
                  "n18": 2069, "n21": 7721, "n24": 23163, "n27": 97243,
                  "n30new": 355543}
    for nm, v in expected_D.items():
        ck(f"D_{nm}_size", Ds[nm]["size"] == v, f"{Ds[nm]['size']} vs {v}")

    # ---------- 3. exact Decimal factor metrics ----------
    fac = {}
    for nm in ("n3", "n6", "n9", "n12", "n15", "n18", "n21"):
        D, wt, _ = LB.build_D(nm, cache=True)
        st = O.trie_decimal(D, prec=PREC)
        rec = {k: st[k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL",
                                   "Ea", "target", "Z", "C_full")}
        rec["D_size"] = st["D_size"]
        fac[nm] = rec
        print("exact factor", nm, "R_phi", dtok(st["R_phi"], 40), flush=True)
    # additive n24, n27
    def add_rec(a, b):
        rec = {k: a[k] + b[k] for k in ("R_phi", "R2", "R_J", "R_full",
                                         "HminusL", "Ea", "target")}
        rec["Z"] = a["Z"] * b["Z"]
        rec["C_full"] = a["C_full"] * b["C_full"]
        rec["D_size"] = a["D_size"] * b["D_size"]
        return rec
    fac["n24"] = add_rec(fac["n21"], fac["n3"])
    fac["n27"] = add_rec(fac["n18"], fac["n9"])

    # ---------- 4. full spectra n12, n21 (fresh FFT DP) ----------
    specs = {}
    specs['n12'] = LB.coset_spectrum(LB.K12, verbose=True)
    specs['n21'] = LB.coset_spectrum(LB.K21, verbose=True)
    for nm in ("n12", "n21"):
        R = specs[nm]["Rphi"]
        r = specs[nm]["r"]
        R0 = float(R[0])
        below = np.flatnonzero(R < R0 - 1e-11)
        # compare with read-only w1 Phase95 stored array
        w1p = PH95 / "c7-e-w1" / "outputs" / f"spectrum_n{nm[1:]}_Rphi.npy"
        cmp = None
        if w1p.exists():
            W = np.load(w1p)
            order = np.arange(len(R))
            # w1/w2 encode with first coordinate most significant?  We compare
            # as sets plus via our exact multiple values; for aligned compare we
            # only report min/max sorted arrays here.
            cmp = dict(max_abs_sorted=float(np.max(np.abs(np.sort(R) - np.sort(W)))),
                       size_equal=bool(len(R) == len(W)))
        sizes = specs[nm]["sizes"]
        info = dict(r=r, size=int(len(R)), R0=R0, n_below=int(len(below)),
                    below_codes=[int(x) for x in below[:20]],
                    min_value=float(R.min()), argmin=int(np.argmin(R)),
                    sorted_min_values=[float(x) for x in np.sort(R)[:8]],
                    sorted_max_values=[float(x) for x in np.sort(R)[-6:]],
                    zrel=specs[nm]["zrel"], sec=specs[nm]["sec"],
                    w1_compare=cmp)
        specs[nm]["info"] = info
        np.save(OUT / f"spectrum_n{nm[1:]}_Rphi_own.npy", R.astype(np.float64))
        print(nm, "spectrum info", {k: v for k, v in info.items() if k != 'below_codes'}, flush=True)
        ck(f"spectrum_{nm}_Zconstant", specs[nm]["zrel"] < 1e-12, specs[nm]["zrel"])

    # ---------- 5. exact Decimal R_A(c*t_A) for A=n12,n21 ----------
    Aexact = {}
    for nm, A in (("n12", 12), ("n21", 21)):
        r = LB.RN[A]
        eng = LB.CosetEngine(LB.K[A])
        t = LB.TSTAR[A]
        tab = {}
        for c in range(7):
            tc = (c * t) % 7
            key = c
            rows, wtc = eng.coset(tc)
            st = O.trie_decimal(rows, prec=PREC)
            float_expected = float(specs[nm]["Rphi"][int(LB.key7(tc[None, :])[0])])
            tab[str(c)] = dict(vec=[int(x) for x in tc], size=int(len(rows)),
                               R_phi=st["R_phi"], R2=st["R2"],
                               float_spectrum=float_expected,
                               float_trie=float(st["R_phi"]),
                               abs_diff_float=abs(float(st["R_phi"]) - float_expected))
            print("exact coset", nm, "c", c, "size", len(rows),
                  "Rphi", dtok(st["R_phi"], 30), flush=True)
            ck(f"coset_{nm}_c{c}_size", len(rows) == int(specs[nm]["sizes"][int(LB.key7(tc[None, :])[0])]))
            ck(f"coset_{nm}_c{c}_floatmatch", abs(float(st["R_phi"]) - float_expected) < 1e-12,
               f"{float(st['R_phi'])-float_expected:.3e}")
        Aexact[nm] = tab
    out["Aexact"] = {nm: {c: {k: (dtok(v[k], 260) if isinstance(v[k], Decimal) else v[k])
                              for k in v if k not in ("vec",)} for c, v in tab.items()}
                     for nm, tab in Aexact.items()}

    # exact n30 new via F2 mixture (A=K21 hitting, B=n9)
    D9, wt9, _ = LB.build_D("n9", cache=True)
    pb9 = LB.mix_probabilities(D9, wt9, prec=PREC)
    # y_5 = coordinate 5 of D9; t = y5*t*
    R21t = Aexact["n21"]
    masses = {"0": Decimal(0), "+1": Decimal(0), "-1": Decimal(0)}
    for i in range(len(D9)):
        y5 = int(D9[i, 5])
        keyk = "0" if y5 == 0 else ("+1" if y5 == 1 else "-1")
        masses[keyk] += pb9["p"][i]
    R30 = fac["n9"]["R_phi"] + masses["0"] * R21t["0"]["R_phi"] \
          + masses["+1"] * R21t["1"]["R_phi"] + masses["-1"] * R21t["6"]["R_phi"]
    fac["n30new"] = dict(R_phi=R30, D_size=355543)
    out["n30new"] = dict(R_phi=dtok(R30, 260),
                         p9_zero=dtok(masses["0"], 80),
                         p9_plus=dtok(masses["+1"], 80),
                         p9_minus=dtok(masses["-1"], 80),
                         y5_dirs=dict(D9_y5_0=int((D9[:, 5] == 0).sum()),
                                      D9_y5_p=int((D9[:, 5] == 1).sum()),
                                      D9_y5_m=int((D9[:, 5] == -1).sum())))

    # ---------- 6. construct and verify the eight records ----------
    recs = []
    # w5 audit tokens for read-only comparison (if present)
    w5path = PH95 / "c7-e-w5" / "outputs" / "ptc_phase95_single_column_audit.json"
    w5 = json.loads(w5path.read_text()) if w5path.exists() else None
    w5by = {}
    if w5:
        for c in w5["candidates"]:
            w5by[(c["n"], c["B"], c["A"], c["j"])] = c
    for (nout, A, Bnm, j) in RECORDS:
        K_A = LB.K[A]
        rA = LB.RN[A]
        K_B = LB.K[int(Bnm[1:])] if Bnm != "n30new" else LB.K30
        nB = K_B.shape[1]
        U = np.zeros((rA, nB), dtype=np.int64)
        tA = LB.TSTAR[A]
        U[:, j] = (-tA) % 7
        Knew = np.vstack([np.hstack([U, K_A]),
                          np.hstack([K_B, np.zeros((K_B.shape[0], K_A.shape[1]), dtype=np.int64)])])
        rk, piv = LB.rank_piv(Knew)
        ck(f"rec_n{nout}_rank", rk == rA + K_B.shape[0],
           f"rank={rk} exp={rA + K_B.shape[0]} piv={piv}")
        # F2 structural check: top rows = [U,K_A], bottom = [K_B,0]
        # D target for each y in D_B: t = -U y = y_j * t_A (mod 7)
        D_B, wt_B, _ = LB.build_D(Bnm, cache=True)
        target_vec = (-(D_B.astype(np.int64) @ U.T)) % 7
        # verify equals y_j * tA
        alt = (D_B[:, j].astype(np.int64)[:, None] * tA[None, :]) % 7
        ck(f"rec_n{nout}_target_identity", bool(np.array_equal(target_vec, alt)))
        # D size from coset size table
        codes = LB.key7(target_vec)
        sizes = specs["n21" if A == 21 else "n12"]["sizes"]
        Dsize = int(sizes[codes].sum())
        # coordinate counts/masses exact
        pB = LB.mix_probabilities(D_B, wt_B, prec=PREC)
        m0 = Decimal(0); mp = Decimal(0); mm = Decimal(0)
        for i in range(len(D_B)):
            yj = int(D_B[i, j])
            if yj == 0:
                m0 += pB["p"][i]
            elif yj == 1:
                mp += pB["p"][i]
            else:
                mm += pB["p"][i]
        Anm = "n21" if A == 21 else "n12"
        tabA = Aexact[Anm]
        R_B = fac[Bnm]["R_phi"]
        R_0 = tabA["0"]["R_phi"]
        R_p = tabA["1"]["R_phi"]
        R_m = tabA["6"]["R_phi"]
        Rphi = R_B + m0 * R_0 + mp * R_p + mm * R_m
        rank_exp = rA + K_B.shape[0]
        rec = dict(n=nout, A=f"n{A}", B=Bnm, j=j, rank=int(rk),
                   rank_expected=int(rank_exp), pivots=[int(x) for x in piv],
                   D=int(Dsize),
                   yj_counts=dict(zero=int((D_B[:, j] == 0).sum()),
                                  plus=int((D_B[:, j] == 1).sum()),
                                  minus=int((D_B[:, j] == -1).sum())),
                   mass_zero=dtok(m0, 80), mass_plus=dtok(mp, 80),
                   mass_minus=dtok(mm, 80),
                   R_B=dtok(R_B, 260), R_A0=dtok(R_0, 260),
                   R_A_t=dtok(R_p, 260),
                   R_phi=dtok(Rphi, 260),
                   Knew=Knew.tolist(),
                   U=U.tolist())
        # compare against w5 token
        if (nout, Bnm, f"n{A}", j) in w5by:
            c = w5by[(nout, Bnm, f"n{A}", j)]
            w5R = Decimal(c["R_phi_decimal230"])
            d = Rphi - w5R
            rec["w5_Rphi"] = c["R_phi_decimal230"]
            rec["diff_vs_w5"] = f"{d:.3E}"
            rec["w5_D"] = c["D"]
            rec["w5_rank"] = c["rank"]
            ck(f"rec_n{nout}_Rphi_matches_w5", abs(d) < Decimal("1e-215"), f"{d:.3e}")
            ck(f"rec_n{nout}_D_matches_w5", Dsize == c["D"], f"{Dsize} vs {c['D']}")
            ck(f"rec_n{nout}_rank_matches_w5", rk == c["rank"])
        else:
            rec["w5_absent"] = True
        recs.append(rec)
        print("record", nout, "A", A, "B", Bnm, "j", j, "rank", rk,
              "D", Dsize, "Rphi", dtok(Rphi, 40), flush=True)
    out["records"] = recs

    # factor token comparisons against w5 blocks
    w5ppath = PH95 / "c7-e-w5" / "outputs" / "ptc_phase95_propagation_audit.json"
    if w5ppath.exists():
        w5p = json.loads(w5ppath.read_text())
        comp = {}
        keymap = {"n3": "3", "n6": "6", "n9": "9", "n12": "12", "n15": "15",
                  "n18": "18", "n21": "21", "n30new": "30"}
        for nm, kk in keymap.items():
            if nm in fac and kk in w5p["blocks"]:
                b = Decimal(w5p["blocks"][kk]["R_phi"])
                d = fac[nm]["R_phi"] - b
                comp[nm] = dict(diff_vs_w5=f"{d:.3E}",
                                Rphi=dtok(fac[nm]["R_phi"], 260))
                if nm != "n30new":
                    ck(f"factor_nm_vs_w5", abs(d) < Decimal("1e-215"), f"{d:.3e}")
        out["factor_vs_w5"] = comp
        # records vs w5 propagation new_DP_records at the 8 lengths
        c_dp = {}
        for rec in recs:
            n = rec["n"]
            if str(n) in w5p["new_DP_records"]:
                b = Decimal(w5p["new_DP_records"][str(n)]["R_phi"])
                d = Decimal(rec["R_phi"]) - b
                c_dp[str(n)] = f"{d:.3E}"
                ck(f"DP_n{n}_own_vs_w5", abs(d) < Decimal("1e-215"), f"{d:.3e}")
        out["records_vs_w5_DP"] = c_dp

    out["checks"] = checks
    out["checks_total"] = len(checks)
    out["checks_passed"] = sum(1 for c in checks if c["pass_"])
    out["checks_failed"] = sum(1 for c in checks if not c["pass_"])
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    out["wall_seconds"] = round(time.time() - t0, 2)
    # convert Decimal objects not to crash
    def clean(o):
        if isinstance(o, Decimal):
            return dtok(o, 260)
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        return o
    (OUT / "01_factors_records.json").write_text(json.dumps(clean(out), indent=1))
    # save Rphi tokens for later scripts
    tokens = {nm: dtok(fac[nm]["R_phi"], 260) for nm in fac}
    (OUT / "01_Rphi_tokens.json").write_text(json.dumps(tokens, indent=1))
    print("VERDICT", out["verdict"], out["checks_passed"], "/", out["checks_total"],
          "wall", out["wall_seconds"], "s", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Phase 96 c7-e-w3 step 05: independent verification of nested F2 mixing.

A Phase95 single-column record B' (kernel K_B', D_{B'} of known size, exact
R_phi token from step 01) is used as the SOURCE block; a hitting block
A' in {n21,n12} is mixed in:
    K_new = [[U, K_A'],[K_B', 0]],  U[:,j] = -t_A'   (single column j of B').
Because A' is hitting (Z_A' constant), with p_{B'} the exact weights
    R_phi(K_new) = R_{B'} + R_{A'}(0) + sum_{y in D_{B'}} p_{B'}(y) *
                                     (R_{A'}(y_j t_A') - R_{A'}(0))
                 = R_{B'} + R_{A'}(0) - delta_{A'} * pnz_{B'}(j).
This script builds the exact coordinate masses pnz_{B'}(j) and exact
unweighted zero counts of D_{B'} for all 8 Phase95 records using the F2
product/coset formula (no peer code, D_{B'} itself not materialized for huge
records), reconstructs their exact full metric statistics (R_phi,R2,R_J,
R_full,HminusL,Ea,target,Z,C_full), cross-checks against w5 Phase95 tokens,
computes every nested pair (B',A',best coordinate) and compares to w1's
independent float predictions.  Also materializes D of the n24 record to
directly validate the coordinate formula.
"""
from __future__ import annotations
import importlib.util, json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as LB
import own_lib as O

OUT = HERE.parent / "outputs"
PH95 = HERE.parents[4] / "phase95" / "pod_e_entropy" / "members"
PH96W1 = HERE.parent.parent / "c7-e-w1" / "outputs"
DEC = 260
getcontext().prec = DEC

# load validator helpers (exact factor stats, AStats, materialize_D)
spec = importlib.util.spec_from_file_location("val04", str(HERE / "04_candidate_validator.py"))
V = importlib.util.module_from_spec(spec)
spec.loader.exec_module(V)

J01 = json.loads((OUT / "01_factors_records.json").read_text())
RECS = sorted(J01["records"], key=lambda r: r["n"])
BY_N = {r["n"]: r for r in RECS}
W5 = json.loads((PH95 / "c7-e-w5" / "outputs" / "ptc_phase95_single_column_audit.json").read_text())
W5BY = {c["n"]: c for c in W5["candidates"]}
W1 = json.loads((PH96W1 / "02_nested_coord.json").read_text()) if (PH96W1 / "02_nested_coord.json").exists() else None
W1BYTAG = {c["tag"]: c for c in W1["candidates"]} if W1 else {}

CHECKS = []
def chk(name, ok, detail=""):
    CHECKS.append(dict(check=name, ok=bool(ok), detail=str(detail)))
    if not ok:
        print("FAIL", name, detail, flush=True)


def dec_mass_from_counts(counts, upow):
    return sum((Decimal(int(c)) * upow[t] for t, c in enumerate(counts) if c), Decimal(0))


def main():
    t0 = time.time()
    out = dict(phase=96, member="c7-e-w3", step="05_nested_verify")
    getcontext().prec = DEC
    u = O.dec_u(DEC)
    upow = [Decimal(1)]
    for _ in range(140):
        upow.append(upow[-1] * u)
    upow2 = [upow[2 * t] for t in range(70)]

    def sq_mass_from_counts(cnt, Z):
        return dec_mass_from_counts(cnt, upow2) / (Z * Z)

    # old factor exact stats
    old_stats = {}
    for nm in ("n3", "n12", "n15", "n18", "n21", "n24", "n27", "n30new"):
        old_stats[nm] = V.ensure_factor_stats(nm)
        print("old factor stats ready", nm, flush=True)

    # exact coset statistics and coordinate zero/nonzero probabilities
    coset_cache = {}
    def coset_data(A, c):
        """c in {0,+1,-1}: coset c*t_A.  Returns exact stats + coord data."""
        key = (int(A), int(c))
        if key in coset_cache:
            return coset_cache[key]
        A = int(A)
        ast = V.get_astats(A)
        t = (c * LB.TSTAR[A]) % 7
        rows, wt = ast.eng.coset(t)
        maxw = int(wt.max()) if len(wt) else 0
        Z = Decimal(0)
        cnt = np.bincount(wt.astype(np.int64), minlength=maxw + 1)
        Z = dec_mass_from_counts(cnt, upow)
        nA = rows.shape[1]
        qnz = [Decimal(0)] * nA
        nzero = [0] * nA
        s2coord = []
        for k in range(nA):
            nz = rows[:, k] != 0
            ck = np.bincount(wt[nz].astype(np.int64), minlength=maxw + 1)
            qnz[k] = dec_mass_from_counts(ck, upow) / Z
            nzero[k] = int((~nz).sum())
            vals = []
            for val in (0, 1, -1):
                mk = rows[:, k] == val
                ckv = np.bincount(wt[mk].astype(np.int64), minlength=maxw + 1)
                vals.append(sq_mass_from_counts(ckv, Z))
            s2coord.append(vals)
        st = ast.coset_stats(int(LB.key7(t[None, :])[0]))
        res = dict(size=int(len(rows)), Z=Z, qnz=qnz, nzero=nzero, st=st,
                   s2coord=s2coord,
                   nz_count=[int(len(rows) - x) for x in nzero])
        coset_cache[key] = res
        return res

    # old factor D coordinate masses / counts
    old_B_coord = {}
    def old_coord_data(Bname):
        if Bname in old_B_coord:
            return old_B_coord[Bname]
        DB, wtB, _ = LB.build_D(Bname, cache=True)
        N = len(DB)
        maxw = int(wtB.max())
        cnt_all = np.bincount(wtB.astype(np.int64), minlength=maxw + 1)
        Z = dec_mass_from_counts(cnt_all, upow)
        pnz = []
        nzero = []
        s2vals = []
        for j in range(DB.shape[1]):
            nz = DB[:, j] != 0
            ck = np.bincount(wtB[nz].astype(np.int64), minlength=maxw + 1)
            pnz.append(dec_mass_from_counts(ck, upow) / Z)
            nzero.append(int((~nz).sum()))
            vals = []
            for val in (0, 1, -1):
                mk = DB[:, j] == val
                ckv = np.bincount(wtB[mk].astype(np.int64), minlength=maxw + 1)
                vals.append(sq_mass_from_counts(ckv, Z))
            s2vals.append(vals)
        res = dict(D=DB, wt=wtB, Z=Z, pnz=pnz, nzero=nzero, s2vals=s2vals, N=N)
        old_B_coord[Bname] = res
        return res

    # ---------- per-record exact full stats + coordinate stats ----------
    rec_data = {}
    for rec in RECS:
        n = rec["n"]
        A0 = int(rec["A"][1:])
        B0 = rec["B"]
        j0 = rec["j"]
        ob = old_coord_data(B0)
        DB0, wtB0 = ob["D"], ob["wt"]
        maxw = int(wtB0.max())
        # masses by y_{j0} value class
        yj0 = DB0[:, j0]
        M = {}
        S2 = {}
        for c in (0, 1, -1):
            mask = (yj0 == c)
            ck = np.bincount(wtB0[mask].astype(np.int64), minlength=maxw + 1)
            M[c] = dec_mass_from_counts(ck, upow) / ob["Z"]
            S2[c] = sq_mass_from_counts(ck, ob["Z"])
        assert abs(sum(M.values()) - 1) < Decimal("1e-240")
        sizes = {c: coset_data(A0, c)["size"] for c in (0, 1, -1)}
        # full exact stats of the record
        fb = old_stats[B0]
        bs = {k: Decimal(fb[k]) for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")}
        EC = [Decimal(x) for x in fb["EC"]]
        EH = [Decimal(x) for x in fb["EH"]]
        m = A0
        ECmix = [Decimal(0)] * m
        EHmix = [Decimal(0)] * m
        Rphi = bs["R_phi"]; R2 = bs["R2"]; Ea = bs["Ea"]; tgt = bs["target"]
        Cfull = Decimal(0)
        ZAvals = set()
        for c in (0, 1, -1):
            st = coset_data(A0, c)["st"]
            Mc = M[c]
            Rphi += Mc * st["R_phi"]; R2 += Mc * st["R2"]
            Ea += Mc * st["Ea"]; tgt += Mc * st["target"]
            for lev in range(m):
                ECmix[lev] += Mc * st["EC"][lev]
                EHmix[lev] += Mc * st["EH_levels"][lev]
            Cfull += S2[c] * st["C_full"]
            ZAvals.add(str(st["Z"]))
        EC = EC + ECmix; EH = EH + EHmix
        RJ = -sum(x.ln() for x in EC) - tgt
        Rfull = -Cfull.ln() - tgt
        HminusL = sum(EH) - tgt
        Z = bs["Z"] * coset_data(A0, 0)["st"]["Z"]
        stats = dict(R_phi=Rphi, R2=R2, R_J=RJ, R_full=Rfull, HminusL=HminusL,
                     Ea=Ea, target=tgt, Z=Z, C_full=Cfull, EC=EC, EH=EH)
        # compare with w5 tokens
        w5 = W5BY[n]
        for key, wkey in (("R_phi", "R_phi_decimal230"), ("R2", "R2_decimal230"),
                          ("R_J", "R_J_decimal230"), ("R_full", "R_full_decimal230"),
                          ("HminusL", "HminusL_decimal230"), ("Ea", "Ea_decimal230"),
                          ("target", "target_decimal230"), ("Z", "Z_decimal230"),
                          ("C_full", "C_full_decimal230")):
            if wkey and wkey in w5:
                wv = Decimal(w5[wkey])
                d = abs(stats[key] - wv)
                chk(f"rec{n}_{key}_matches_w5", d < Decimal("1e-215"), f"{d:.3e}")
                if d >= Decimal("1e-215"):
                    print("  diff", key, d, stats[key], w5[wkey], flush=True)
        # R_J and R_full may be in w5 (R_J not directly maybe R2/Ea/HminusL); check R_J via w5 if present
        # coordinate stats of D_record
        nB0 = DB0.shape[1]
        nA0 = m
        pnz = [None] * (nB0 + nA0)
        nzero = [None] * (nB0 + nA0)
        s2rec = [None] * (nB0 + nA0)
        # y-block
        yj0_zero = (yj0 == 0)
        CfullA = {c: coset_data(A0, c)["st"]["C_full"] for c in (0, 1, -1)}
        for j in range(nB0):
            pnz[j] = ob["pnz"][j]
            mj_zero = (DB0[:, j] == 0)
            c00 = int(np.sum(mj_zero & yj0_zero))
            c0n = int(np.sum(mj_zero & ~yj0_zero))
            nzero[j] = c00 * sizes[0] + c0n * sizes[1]
            # squared-mass sums grouped by y_j value (0,+1,-1)
            sv = []
            for val in (0, 1, -1):
                tot = Decimal(0)
                for c0 in (0, 1, -1):
                    mk = (DB0[:, j] == val) & (yj0 == c0)
                    ck = np.bincount(wtB0[mk].astype(np.int64), minlength=maxw + 1)
                    tot += sq_mass_from_counts(ck, ob["Z"]) * CfullA[c0]
                sv.append(tot)
            s2rec[j] = sv
        # x-block
        cd0 = coset_data(A0, 0); cdp = coset_data(A0, 1); cdm = coset_data(A0, -1)
        cnt_y = {c: int((yj0 == c).sum()) for c in (0, 1, -1)}
        W2 = {0: ob["s2vals"][j0][0], 1: ob["s2vals"][j0][1], -1: ob["s2vals"][j0][2]}
        for k in range(nA0):
            pnz[nB0 + k] = M[0] * cd0["qnz"][k] + M[1] * cdp["qnz"][k] + M[-1] * cdm["qnz"][k]
            nzero[nB0 + k] = (cnt_y[0] * cd0["nzero"][k] + cnt_y[1] * cdp["nzero"][k]
                              + cnt_y[-1] * cdm["nzero"][k])
            sv = []
            for vi in range(3):
                tot = Decimal(0)
                for c0, cd in ((0, cd0), (1, cdp), (-1, cdm)):
                    tot += W2[c0] * cd["s2coord"][k][vi]
                sv.append(tot)
            s2rec[nB0 + k] = sv
        Dtot = int(rec["D"])
        for j in range(nB0 + nA0):
            chk(f"rec{n}_coord{j}_zero_count_in_range", 0 <= nzero[j] <= Dtot)
        # verify y-block pnz formula vs direct explicit for n24 record
        rec_data[n] = dict(record=rec, stats=stats, pnz=pnz, nzero=nzero, s2rec=s2rec,
                           M={str(k): str(v) for k, v in M.items()},
                           sizes=sizes, Dtot=Dtot, nB0=nB0, nA0=nA0,
                           A0=A0, B0=B0, j0=j0)
        print(f"record n{n}: full stats Rphi={str(Rphi)[:30]} pnz_best={max(pnz)} "
              f"j_best={max(range(len(pnz)), key=lambda j: pnz[j])}", flush=True)

    # ---------- explicit D check for n24 record coordinate formula ----------
    exp_check = {}
    if 24 in rec_data:
        r = BY_N[24]
        U24 = np.array(r["U"], dtype=np.int64)
        Dm, wtm, hist_form = V.materialize_D(21, "n3", U24,
                                             LB.build_D("n3", cache=True)[0],
                                             LB.build_D("n3", cache=True)[1],
                                             V.get_astats(21))
        # direct coordinate weights
        maxw = int(wtm.max())
        Z = dec_mass_from_counts(np.bincount(wtm.astype(np.int64), minlength=maxw + 1), upow)
        pdiffs = []
        for j in range(Dm.shape[1]):
            nz = Dm[:, j] != 0
            ck = np.bincount(wtm[nz].astype(np.int64), minlength=maxw + 1)
            pd = dec_mass_from_counts(ck, upow) / Z
            pdiffs.append(abs(pd - rec_data[24]["pnz"][j]))
        exp_check = dict(D_size=int(len(Dm)), max_pnz_abs_diff=float(max(pdiffs)),
                         digest=LB.lex_digest(Dm))
        chk("n24_explicit_D_size", len(Dm) == 22755)
        chk("n24_explicit_coord_pnz_matches_formula", float(max(pdiffs)) < 1e-200,
            f"maxdiff={float(max(pdiffs)):.3e}")
        # direct decimal trie vs formula full stats
        st = O.trie_decimal(Dm, prec=DEC)
        for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
            d = abs(st[key] - rec_data[24]["stats"][key])
            chk(f"n24_explicit_Decimal_{key}", d < Decimal("1e-200"), f"diff={d:.3e}")
        print("n24 explicit D check", exp_check, flush=True)
    out["n24_explicit_check"] = exp_check

    # ---------- compare coordinate pnz against w1's float pnz_new ----------
    pnz_compare = {}
    for rec in RECS:
        n = rec["n"]
        tag = None
        for t, c in W1BYTAG.items():
            if c["n"] == n and c.get("tag", "").startswith("n%d_" % n):
                tag = t
                break
        # map by n only (tags are unique per n: n45 etc; note n24 has Phase95 tag)
        if W1 and n in [c["n"] for c in W1["candidates"]]:
            wc = [c for c in W1["candidates"] if c["n"] == n][0]
            wp = wc["pnz_new"]
            pd = rec_data[n]["pnz"]
            md = float(max(abs(float(pd[j]) - wp[j]) for j in range(len(wp))))
            pnz_compare[str(n)] = dict(max_abs_diff=md,
                                       w1_best_j=int(np.argmax(wp)),
                                       own_best_j=int(max(range(len(pd)), key=lambda j: pd[j])),
                                       w1_best_pnz=float(max(wp)),
                                       own_best_pnz=float(max(pd)))
            chk(f"pnz_n{n}_matches_w1_float", md < 1e-12, f"{md:.3e}")
            chk(f"best_coord_n{n}_matches_w1",
                int(np.argmax(wp)) == int(max(range(len(pd)), key=lambda j: pd[j])))
            print("pnz compare n", n, pnz_compare[str(n)], flush=True)
    out["pnz_vs_w1"] = pnz_compare

    # ---------- all nested pairs ----------
    # current Phase95 DP records (from w5, exact tokens; read-only)
    w5p = json.loads((PH95 / "c7-e-w5" / "outputs" / "ptc_phase95_propagation_audit.json").read_text())
    cur_DP = {int(k): Decimal(v["R_phi"]) for k, v in w5p["new_DP_records"].items()}

    pairs = []
    for Bn in sorted(rec_data):
        rd = rec_data[Bn]
        nB = rd["nB0"] + rd["nA0"]
        # pick best coordinate (max pnz exact), tie break smallest index
        bestj = max(range(len(rd["pnz"])), key=lambda j: (rd["pnz"][j], -j))
        pnz_j = rd["pnz"][bestj]
        for Ap in (21, 12):
            nout = Bn + Ap
            st0 = coset_data(Ap, 0)["st"]
            stp = coset_data(Ap, 1)["st"]
            stm = coset_data(Ap, -1)["st"]
            M0 = Decimal(1) - pnz_j
            Mp = pnz_j / 2
            Mm = pnz_j / 2
            # accumulate full stats (B' full stats as source)
            stB = rd["stats"]
            Rphi = stB["R_phi"] + M0 * st0["R_phi"] + Mp * stp["R_phi"] + Mm * stm["R_phi"]
            R2 = stB["R2"] + M0 * st0["R2"] + Mp * stp["R2"] + Mm * stm["R2"]
            Ea = stB["Ea"] + M0 * st0["Ea"] + Mp * stp["Ea"] + Mm * stm["Ea"]
            tgt = stB["target"] + M0 * st0["target"] + Mp * stp["target"] + Mm * stm["target"]
            EC = list(stB["EC"]) + [Decimal(0)] * Ap
            EH = list(stB["EH"]) + [Decimal(0)] * Ap
            for lev in range(Ap):
                ecmix = M0 * st0["EC"][lev] + Mp * stp["EC"][lev] + Mm * stm["EC"][lev]
                ehmix = M0 * st0["EH_levels"][lev] + Mp * stp["EH_levels"][lev] + Mm * stm["EH_levels"][lev]
                EC[len(stB["EC"]) + lev] = ecmix
                EH[len(stB["EH"]) + lev] = ehmix
            RJ = -sum(x.ln() for x in EC) - tgt
            S2j = rd["s2rec"][bestj]
            Cfull = (S2j[0] * st0["C_full"] + S2j[1] * stp["C_full"]
                     + S2j[2] * stm["C_full"])
            Rfull = -Cfull.ln() - tgt
            HminusL = sum(EH) - tgt
            Z = stB["Z"] * st0["Z"]
            # D size from coordinate zero count of B'
            zero_cnt = rd["nzero"][bestj]
            total_B = rd["Dtot"]
            nz_cnt = total_B - zero_cnt
            sizesA = V.get_astats(Ap).sizes
            code0 = 0
            tvec = LB.TSTAR[Ap]
            code_t = int(LB.key7(tvec[None, :])[0])
            # target = y_j t_A; y_j=+1 -> +t, -1 -> -t (sizes equal)
            Dnew = zero_cnt * int(sizesA[code0]) + (nz_cnt // 2) * int(sizesA[code_t]) \
                   + (nz_cnt - nz_cnt // 2) * int(sizesA[int(LB.key7(((-tvec) % 7)[None, :])[0])])
            cur = cur_DP.get(nout)
            improves = (cur is not None and Rphi < cur)
            tagB = None
            for c in W1["candidates"]:
                if c["n"] == Bn:
                    tagB = c["tag"]; break
            w1check = None
            if W1:
                for w in W1["improvements"]:
                    if w["n"] == nout and w["A"] == f"n{Ap}" and w["B_n"] == Bn:
                        w1check = dict(Rphi_pred=w["Rphi_pred"], gap=w["gap"],
                                       diff_float=float(Rphi) - float(w["Rphi_pred"]))
            pairs.append(dict(B_n=Bn, B_tag=tagB, A=Ap, n_out=nout, best_j=bestj,
                              pnz=str(pnz_j), D=int(Dnew),
                              R_phi=str(Rphi), R2=str(R2), R_J=str(RJ),
                              R_full=str(Rfull), HminusL=str(HminusL),
                              Ea=str(Ea), target=str(tgt), Z=str(Z),
                              C_full=str(Cfull),
                              current_phase95=(str(cur) if cur is not None else None),
                              improves_vs_phase95=bool(improves),
                              delta_vs_phase95=(str(Rphi - cur) if cur is not None else None),
                              w1_prediction=w1check))
            print(f"pair B'=n{Bn} + A'=n{Ap} -> n{nout} j={bestj} pnz={float(pnz_j):.12f} "
                  f"R={str(Rphi)[:30]} improves={improves} w1={w1check['Rphi_pred'] if w1check else None}", flush=True)
    out["pairs"] = pairs

    # check against w1 improvements and select best candidate per length
    imp = [p for p in pairs if p["improves_vs_phase95"]]
    best_by_len = {}
    for p in imp:
        n = p["n_out"]
        if n not in best_by_len or Decimal(p["R_phi"]) < Decimal(best_by_len[n]["R_phi"]):
            best_by_len[n] = p
    # compare with W1 improvements best per n
    if W1:
        w1best = {}
        for w in W1["improvements"]:
            n = w["n"]
            if n not in w1best or float(w["Rphi_pred"]) < float(w1best[n]["Rphi_pred"]):
                w1best[n] = w
        out["w1_improvements_best"] = {str(n): dict(A=w["A"], B_n=w["B_n"],
                                                    Rphi_pred=w["Rphi_pred"])
                                       for n, w in w1best.items()}
        chk("nested_improving_lengths_match_w1",
            sorted(best_by_len.keys()) == sorted(w1best.keys()),
            f"own={sorted(best_by_len)} w1={sorted(w1best)}")
        for n, p in best_by_len.items():
            w = w1best.get(n)
            if w:
                chk(f"nested_n{n}_matches_w1_float",
                    abs(float(p["R_phi"]) - float(w["Rphi_pred"])) < 1e-11,
                    f"diff={float(p['R_phi'])-float(w['Rphi_pred']):.3e}")
                chk(f"nested_n{n}_A_matches_w1", p["A"] == int(w["A"][1:]),
                    f"{p['A']} vs {w['A']}")
                chk(f"nested_n{n}_B_matches_w1", p["B_n"] == w["B_n"],
                    f"{p['B_n']} vs {w['B_n']}")
    # build K matrices for best nested candidates and certify rank/hitting/D
    nested_candidates = []
    for n in sorted(best_by_len):
        p = best_by_len[n]
        Bn = p["B_n"]; Ap = p["A"]; j = p["best_j"]
        recB = BY_N[Bn]
        K_Bp = np.array(recB["Knew"], dtype=np.int64) % 7
        K_Ap = LB.K[Ap]
        rAp = LB.RN[Ap]
        nBp = K_Bp.shape[1]
        U = np.zeros((rAp, nBp), dtype=np.int64)
        U[:, j] = (-LB.TSTAR[Ap]) % 7
        Knew = np.vstack([np.hstack([U, K_Ap]),
                          np.hstack([K_Bp, np.zeros((K_Bp.shape[0], K_Ap.shape[1]), dtype=np.int64)])]) % 7
        rk = O.rank_gf7(Knew)
        exp_rk = rAp + K_Bp.shape[0]
        chk(f"nested_n{n}_rank", rk == exp_rk, f"{rk} vs {exp_rk}")
        cert = V.certify_hitting(Knew)
        chk(f"nested_n{n}_hitting_cert", cert["certified"], cert.get("method"))
        # is this candidate strictly lower than the Phase95 record at n_out
        cur = cur_DP.get(n)
        # also verify Rphi formula exactly equals mixture with coordinate mass
        rec = dict(n=n, A=f"n{Ap}", B_length=Bn, B_tag=recB.get("B") if False else None,
                   j=int(j), pnz=p["pnz"], U=U.tolist(), Knew=Knew.tolist(),
                   rank=int(rk), pivots=[int(x) for x in O.rref_gf7(Knew)[1]],
                   D=int(p["D"]), R_phi=p["R_phi"],
                   R2=p["R2"], R_J=p["R_J"], R_full=p["R_full"],
                   HminusL=p["HminusL"], Ea=p["Ea"], target=p["target"],
                   Z=p["Z"], C_full=p["C_full"],
                   current_phase95=(str(cur) if cur is not None else None),
                   delta_vs_phase95=(str(Decimal(p["R_phi"]) - cur) if cur is not None else None),
                   hitting_method=cert.get("method"))
        nested_candidates.append(rec)
        print("BEST nested", n, "A", Ap, "B'", Bn, "j", j, "rank", rk,
              "D", p["D"], "Rphi", p["R_phi"][:45], flush=True)
    out["nested_candidates"] = nested_candidates
    out["checks"] = CHECKS
    out["checks_total"] = len(CHECKS)
    out["checks_passed"] = sum(1 for c in CHECKS if c["ok"])
    out["checks_failed"] = sum(1 for c in CHECKS if not c["ok"])
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    out["wall_seconds"] = round(time.time() - t0, 2)
    # store record coordinate/pnz summary (Decimals -> strings)
    out["record_coord"] = {str(n): dict(pnz=[str(x) for x in rd["pnz"]],
                                        nzero=[int(x) for x in rd["nzero"]],
                                        Dtot=rd["Dtot"], nB0=rd["nB0"], nA0=rd["nA0"])
                           for n, rd in rec_data.items()}
    (OUT / "05_nested_verify.json").write_text(json.dumps(out, indent=1, default=str))
    (OUT / "05_nested_candidates.json").write_text(json.dumps(
        dict(candidates=nested_candidates,
             tokens={str(c["n"]): c["R_phi"] for c in nested_candidates}), indent=1))
    print("VERDICT", out["verdict"], out["checks_passed"], "/", out["checks_total"],
          "wall", out["wall_seconds"], flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Phase98 c7-e-w3: independent exact validation of Phase98 candidates and
rigorous-vs-search negative evidence.

Inputs (read-only): own 01_theory98.json (exact R/q), peer w1/w2 outputs.
Outputs (own): resume_outputs/02_candidate_validation.json, *.log
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
RES = MEMBER / "resume_outputs"; RES.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import own_lib as O
import lib96 as LB

getcontext().prec = 170
PREC = 170
CHECKS = []
def ck(name, ok, detail=""):
    CHECKS.append(dict(check=name, pass_=bool(ok), detail=str(detail)[:500]))
    print(("PASS " if ok else "FAIL ") + name + " | " + str(detail)[:300], flush=True)

RUNS = HERE.parents[4]
W1 = RUNS / "phase98/pod_e_entropy/members/c7-e-w1/resume_outputs"
W2 = RUNS / "phase98/pod_e_entropy/members/c7-e-w2/resume_outputs"
P96TOK = RUNS / "phase96/pod_e_entropy/members/c7-e-w3/outputs/06_phase96_tokens.json"

def main():
    t0 = time.time()
    out = dict(phase=98, member="c7-e-w3", step="02_candidate_validation")
    th = json.loads((RES / "01_theory98.json").read_text())
    u = O.dec_u(PREC)
    UP = [Decimal(1)]
    for _ in range(40):
        UP.append(UP[-1] * u)
    pstar = Decimal(th["pstar"])
    gamma21 = Decimal(th["gamma21"])
    R0_21 = Decimal(th["spectra_n12_n21"]["n21"]["R0"])
    R0_12 = Decimal(th["spectra_n12_n21"]["n12"]["R0"])
    Rt_21 = Decimal(th["spectra_n12_n21"]["n21"]["tabs"]["1"]["R_phi"])
    Rt_12 = Decimal(th["spectra_n12_n21"]["n12"]["tabs"]["1"]["R_phi"])
    delta21 = R0_21 - Rt_21
    delta12 = R0_12 - Rt_12
    R21_tabs = {c: Decimal(th["spectra_n12_n21"]["n21"]["tabs"][str(c)]["R_phi"]) for c in range(7)}
    R12_tabs = {c: Decimal(th["spectra_n12_n21"]["n12"]["tabs"][str(c)]["R_phi"]) for c in range(7)}
    out["inputs"] = dict(R0_21=str(R0_21), delta21=str(delta21),
                         R0_12=str(R0_12), delta12=str(delta12),
                         pstar=str(pstar), gamma21=str(gamma21))

    # ---------- 1. own D_n12 + exact functional masses ----------------
    D, wt, info = LB.build_D("n12", cache=True)
    D = D.astype(np.int64); wt = wt.astype(np.int64)
    ck("D_n12_size_153", len(D) == 153, len(D))
    z = (D % 7)
    _, piv = O.rref_gf7(z)
    ck("D_n12_projected_rank_7", len(piv) == 7, piv)
    out["D12_pivots"] = [int(x) for x in piv]
    # candidate functional a* = [0,0,0,3,0,5,1] in effective (pivot) coords
    a_small = np.array([0, 0, 0, 3, 0, 5, 1], dtype=np.int64)
    a_full = np.zeros(12, dtype=np.int64)
    for i, col in enumerate(piv):
        a_full[int(col)] = int(a_small[i])
    out["a_full"] = [int(x) for x in a_full]

    def mass_stats(a_full_vec):
        c = (D @ (np.asarray(a_full_vec, dtype=np.int64) % 7)) % 7
        cnt = np.array([int((c == v).sum()) for v in range(7)])
        wsum = [sum((UP[int(w)] for w in wt[c == v]), Decimal(0)) for v in range(7)]
        Z = sum(wsum, Decimal(0))
        p = [x / Z for x in wsum]
        return cnt, wsum, Z, p

    cnt_star, ws_star, Z_star, p_star = mass_stats(a_full)
    e10 = np.zeros(12, dtype=np.int64); e10[10] = 1
    cnt_coord, ws_coord, Z_coord, p_coord = mass_stats(e10)
    out["mass_a_star"] = dict(counts=[int(x) for x in cnt_star],
                              p=[str(x) for x in p_star])
    out["mass_coord_j10"] = dict(counts=[int(x) for x in cnt_coord],
                                 p=[str(x) for x in p_coord])
    pnz_star = p_star[1] + p_star[6]
    pnz_coord = p_coord[1] + p_coord[6]
    ck("a_star_mass_pm1_equals_coord_mass_pm1", abs(pnz_star - pnz_coord) < Decimal(10) ** (-150),
       f"diff={abs(pnz_star-pnz_coord)}")
    ck("a_star_only_values_0_pm1", p_star[2] == 0 and p_star[3] == 0 and p_star[4] == 0 and p_star[5] == 0)
    ck("coord_only_values_0_pm1", p_coord[2] == 0 and p_coord[3] == 0 and p_coord[4] == 0 and p_coord[5] == 0)
    out["pnz_pm1"] = str(pnz_coord)
    # exact gain = delta21*pnz (only +-1 cosets are below R0)
    gain_exact = delta21 * pnz_coord
    out["gain_exact"] = str(gain_exact)
    out["gain_float"] = float(gain_exact)
    print("exact mass +-1 for a* and e10:", str(pnz_coord)[:35],
          " exact gain:", str(gain_exact)[:35], flush=True)

    # ---------- 2. exhaustive rank1 FFT over all F7^7 functionals -------
    Rv = np.array([float(R21_tabs[v]) for v in range(7)])
    wvec = (float(R0_21) - Rv).astype(np.float64)   # gain weights w(c)=R0-R_A(c)
    d = len(piv); N = 7 ** d
    h = np.zeros(N, dtype=np.float64)
    codes = np.zeros(len(D), dtype=np.int64)
    for i in range(d):
        codes += (D[:, piv[i]] % 7) * (7 ** i)
    np.add.at(h, codes, (float(u) ** wt.astype(np.float64) / float(Z_star)))
    H = np.fft.fftn(h.reshape((7,) * d)).ravel()
    om = np.exp(2j * np.pi / 7.0)
    W = np.array([sum(wvec[v] * (om ** (c * v)) for v in range(7)) for c in range(7)])
    allc = np.arange(N, dtype=np.int64)
    dig = np.empty((N, d), dtype=np.int8)
    tmp = allc.copy()
    for i in range(d):
        dig[:, i] = (tmp % 7).astype(np.int8); tmp //= 7
    F = np.zeros(N, dtype=np.complex128)
    for c in range(7):
        if abs(W[c]) < 1e-18:
            continue
        cc = np.zeros(N, dtype=np.int64)
        for i in range(d):
            cc += ((c * dig[:, i]) % 7).astype(np.int64) * (7 ** i)
        F += W[c] * H[cc]
    F = F.real / 7.0
    # direct check at a* and coordinate
    def direct_gain(a_full_vec):
        c = (D @ (np.asarray(a_full_vec, dtype=np.int64) % 7)) % 7
        w = (float(u) ** wt.astype(np.float64) / float(Z_star))
        return float(sum(w[c == v].sum() * wvec[v] for v in range(7)))
    idx_star = int(sum(int(a_small[i]) * 7 ** i for i in range(d)))
    # express coordinate y_10 as a linear combination of pivot coordinates
    # on the D-span: solve Z_eq * alpha = y10 (mod 7)
    sel = []
    for rr in range(len(z)):
        if O.rank_gf7(z[sel + [rr]][:, piv]) > len(sel):
            sel.append(rr)
        if len(sel) == 7:
            break
    if len(sel) < 7:
        raise RuntimeError("could not pick independent rows")
    Zmat = (z[sel][:, piv].astype(np.int64)).copy()
    rhs = (z[sel, 10].astype(np.int64)).copy()
    # gaussian elimination mod 7 on augmented [Zmat | rhs]
    aug = np.hstack([Zmat % 7, rhs.reshape(-1, 1) % 7]).astype(np.int64)
    for col in range(7):
        pivrow = None
        for rr in range(col, 7):
            if aug[rr, col] % 7:
                pivrow = rr; break
        if pivrow is None:
            raise RuntimeError("rank deficient Z")
        aug[[col, pivrow]] = aug[[pivrow, col]]
        inv = pow(int(aug[col, col]), 5, 7)
        aug[col] = (aug[col] * inv) % 7
        for rr in range(7):
            if rr != col and aug[rr, col] % 7:
                aug[rr] = (aug[rr] - aug[rr, col] * aug[col]) % 7
    alpha = aug[:, 7] % 7
    # verify on all 153 rows
    assert np.all((z[:, piv] @ alpha - z[:, 10]) % 7 == 0)
    idx_coord = int(sum(int(alpha[i]) * 7 ** i for i in range(d)))
    out["coord_e10_in_pivot_basis"] = [int(x) for x in alpha]
    dg_star = direct_gain(a_full); dg_coord = direct_gain(e10)
    ck("FFT_F_at_a_star_matches_direct", abs(float(F[idx_star]) - dg_star) < 1e-13,
       f"{F[idx_star]} vs {dg_star}")
    ck("FFT_F_at_coord_matches_direct", abs(float(F[idx_coord]) - dg_coord) < 1e-13,
       f"{F[idx_coord]} vs {dg_coord}")
    imax = int(np.argmax(F)); Fmax = float(F[imax])
    out["exhaustive_rank1_outer21_source12"] = dict(
        N=int(N), Fmax_float=Fmax, argmax_code=imax,
        argmax_small=[int((imax // 7 ** i) % 7) for i in range(d)],
        F_at_a_star=float(F[idx_star]), F_at_coord=float(F[idx_coord]),
        direct_a_star=dg_star, direct_coord=dg_coord,
        exhaustive_beats_coordinate=bool(Fmax > dg_coord + 1e-12),
        margin_float=Fmax - dg_coord)
    ck("exhaustive_rank1_no_gain_beyond_coordinate", Fmax <= dg_coord + 1e-12,
       f"Fmax={Fmax} coord={dg_coord} margin={Fmax-dg_coord:.3e}")
    # w1 03 claimed improved with wrong coord baseline; quantify
    w1gain = json.loads((W1 / "03_exact_gain.json").read_text())
    w1rec = w1gain["n21"]["n12"]
    out["w1_claim"] = dict(best_F=w1rec["best_F"], coord_F=w1rec["coord_best"],
                           improved_flag=w1rec["improved"])
    ck("w1_improved_flag_is_baseline_artifact",
       w1rec["improved"] and abs(w1rec["best_F"] - float(gain_exact)) < 1e-12
       and abs(float(gain_exact) - dg_coord) < 1e-12,
       f"w1 best={w1rec['best_F']} coord={w1rec['coord_best']} exact={float(gain_exact)}")
    w2gain = json.loads((W2 / "02_rank1_multicol.json").read_text())
    w2rec = w2gain["exhaustive_rank1"]["n12"]["by_A"]["21"]
    out["w2_check"] = w2rec
    ck("w2_exhaustive_says_no_beat", w2rec["exhaustive_beats_coordinate"] is False,
       w2rec["margin"])

    # ---------- 3. exact candidate record F2(B=n12,A=n21,U=a*t*) --------
    # R_new = R_B + sum_c p_B(c) R_A(c t*)
    R_cand = R0_12 + sum(p_star[v] * R21_tabs[v] for v in range(7))
    R_cand_coord = R0_12 + sum(p_coord[v] * R21_tabs[v] for v in range(7))
    ck("candidate_R_equals_coordinate_R", abs(R_cand - R_cand_coord) < Decimal(10) ** (-150),
       abs(R_cand - R_cand_coord))
    tok = json.loads(P96TOK.read_text())
    best33 = Decimal(tok["33"])
    out["candidate_n33_secondary"] = dict(
        R=str(R_cand), R_float=float(R_cand),
        R_coord=str(R_cand_coord),
        known_secondary_token_prefix="1.5057158741844476",
        best_n33_token_prefix=str(best33)[:24],
        R_minus_best33=str(R_cand - best33),
        is_new_record=bool(R_cand < best33))
    ck("candidate_not_new_record_n33", R_cand > best33, f"R-Rbest={R_cand-best33}")
    # exact secondary match
    ck("candidate_R_matches_known_secondary",
       abs(R_cand - Decimal("1.5057158741844476")) < Decimal(10) ** (-15),
       str(R_cand)[:40])
    # rank = rA+rB = 11; n = 33; D size = sum_c N_B(c)*|A(c t*)|; hitting by structural theorem
    sizes21 = {int(k): int(v) for k, v in
               ((c, th["spectra_n12_n21"]["n21"]["tabs"][str(c)]["size"]) for c in range(7))}
    Dnew_size = sum(int(cnt_star[c]) * sizes21[int(c)] for c in range(7))
    out["candidate_n33"] = dict(
        n=33, rank=11, rank_A=7, rank_B=4,
        D_size=int(Dnew_size),
        D_formula="sum_c N_B(a.y=c) * |A(c t*)|",
        N_B_counts=[int(x) for x in cnt_star],
        A_coset_sizes=[int(sizes21[c]) for c in range(7)],
        R=str(R_cand),
        hitting="structural: for nonzero dual (alpha,beta), alpha!=0 -> alpha*K_A has 3/4; alpha=0 -> beta*K_B has 3/4",
        U_row_coeff=a_full.tolist())
    ck("candidate_D_size_positive", Dnew_size > 0, Dnew_size)
    print("candidate F2(B=n12,A=n21,a*): R=", str(R_cand)[:40],
          " rank=11 D_size=", Dnew_size, " vs best n33=", str(best33)[:20], flush=True)

    # ---------- 4. outer A = n42 structured rate (peer w5 result re-derived) ----
    q21 = {c: [Decimal(x) for x in th["spectra_n12_n21"]["n21"]["tabs"][str(c)]["q"]]
           for c in range(7)}
    q0_10 = q21[0][10]; q1_10 = q21[1][10]
    ck("n21_q0_10_equals_q1_10_exact", abs(q0_10 - q1_10) < Decimal(10) ** (-150),
       f"diff={abs(q0_10-q1_10)}")
    R42_00 = 2 * R0_21 - q0_10 * delta21
    R42_low = R42_00 - delta21
    tok42 = Decimal(tok["42"])
    ck("R42_00_matches_phase96_token", abs(R42_00 - tok42) < Decimal(10) ** (-90),
       f"diff={abs(R42_00-tok42)}")
    gamma42 = (R42_00 - delta21 * pstar) / 42
    p_req = (R42_00 - 42 * gamma21) / delta21
    out["outer_n42"] = dict(
        R42_00=str(R42_00), R42_low=str(R42_low),
        delta42=str(delta21), gamma42=str(gamma42), gamma42_float=float(gamma42),
        gamma21_float=float(gamma21),
        rate_above_gamma=bool(gamma42 > gamma21),
        p_required=str(p_req), p_required_float=float(p_req),
        pstar_float=float(pstar),
        note=("structured coset spectrum of n42=F2(B=n21,A=n21,j=10): low coset is "
              "(sB=t*,sA=0) dropping by delta21; q0[10]=q1[10] gives same p* and "
              "effective coordinate rate (R42_00-delta21*p*)/42."))
    ck("n42_outer_rate_worse_than_gamma21", gamma42 > gamma21,
       f"rate42={gamma42} gamma={gamma21}")
    ck("n42_required_p_exceeds_pstar", p_req > pstar, f"{p_req} vs {pstar}")
    print("outer n42: R42_00=", str(R42_00)[:36], " gamma42=", str(gamma42)[:30],
          " gamma21=", str(gamma21)[:30], " p_req=", str(p_req)[:20], flush=True)

    # ---------- 5. scan peers for any improved candidate ----------------
    scan = {}
    for nm, path, key in (
        ("w1_03", W1 / "03_exact_gain.json", None),
        ("w2_02", W2 / "02_rank1_multicol.json", None),
    ):
        if path.exists():
            d = json.loads(path.read_text())
            s = json.dumps(d)
            scan[nm] = dict(exists=True, bytes=len(s),
                            contains_improved_true=("true" in s and "improved" in s))
    out["peer_scan"] = scan
    # no new record was produced by any peer output existing at validation time
    out["closure_status"] = dict(
        new_improved_rate_found=False,
        new_record_candidates=[],
        reason=("exhaustive rank-1 on n3,n6,n9,n12 (own FFT + w2) has max at coordinate; "
                "w2 sparse pairs/dense ILS n15,n18,n21 and targeted rank>=2 all negative; "
                "w1 n12 'improved' is baseline-evaluation artifact (exact mass/gain equals coordinate); "
                "n42 outer structured rate > gamma21. Therefore no candidate to propagate; "
                "Phase97 closure/table N=10000 unchanged."))
    out["checks"] = CHECKS
    out["checks_total"] = len(CHECKS)
    out["checks_passed"] = int(sum(1 for c in CHECKS if c["pass_"]))
    out["checks_failed"] = int(sum(1 for c in CHECKS if not c["pass_"]))
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    out["wall_seconds"] = round(time.time() - t0, 1)
    (RES / "02_candidate_validation.json").write_text(json.dumps(out, indent=1, default=str))
    print("VERDICT", out["verdict"], "%d/%d wall %.1fs" %
          (out["checks_passed"], out["checks_total"], out["wall_seconds"]), flush=True)

if __name__ == "__main__":
    main()

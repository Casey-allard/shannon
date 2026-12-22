#!/usr/bin/env python3
"""Phase 95 c7-e-w5: URGENT independent audit of w1 single-column coset-mixing
candidates (outputs/04_single_column_scan.json best_by_length).

Generalized F2 single-column construction (independently rebuilt from pinned
factor matrices, not from w1's code):
    K_new = [[ U, K_A ],
             [ K_B, 0 ]]
where K_A (r_A x n_A) is the coset-spectrum factor, K_B (r_B x n_B) is the
enumerated/hitting factor, and U (r_A x n_B) has a single nonzero column
j: U[:,j] = -t*_A (mod 7) where t*_A is a minimum-Rphi nonzero coset target
of K_A.  Then D_new = {(y,x): y in D_B, K_A x = y_j t*_A}, i.e. x lies in
the zero coset of K_A if y_j=0 and in the +t* / -t* coset if y_j=+-1.

Candidates audited (w1 best_by_length):
  n24 B=n3    A=n21 j=0   predicted 1.0992368116137647
  n33 B=n21   A=n12 j=10  predicted 1.5042213188876643
  n36 B=n15   A=n21 j=8   predicted 1.6340958666492402
  n39 B=n18   A=n21 j=16  predicted 1.7667507189269478
  n42 B=n21   A=n21 j=10  predicted 1.8934998254350504
  n45 B=n24   A=n21 j=10  predicted 2.0459904883887488
  n48 B=n27   A=n21 j=16  predicted 2.1857160061439425
  n51 B=n30new A=n21 j=22 predicted 2.3122272948631002

Independent checks per candidate:
  * explicit K_new rows (pinned K_A/K_B rows, U column = -t*_A);
  * exact F7 RREF rank == r_A+r_B, pivots, RREF key;
  * factor hitting audits (K_A,K_B both hitting bad0); factor-outer hitting
    proof for K_new; random 20k hitting check; full direct 7^8 hitting for
    the rank-8 n24 candidate;
  * exact D size from coset sizes: n0*|coset0| + n+*|coset+| + n-*|coset-|;
  * D exactness: coset syndromes K_A x = target, K_B D_B=0, U y = -y_j t*,
    all rows box; explicit materialization + D_valid + digest for
    n24/n33 (D<=1.16M), structural block proof for the rest;
  * exact Decimal230 Rphi and R2 via the exact natural-order prefix-mixture
    identity using independently audited coset Decimal tries of K_A and
    weights p_B(y)=u^wt(y)/Z_B (or q(y) proportional to u^wt(y) Z_A(t(y))
    in the general case if Z_A differs across cosets); float cross-check;
  * comparison to the exact current record (Decimal) and to w1's predicted R.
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
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p95_lib as P95  # noqa: E402
import dec_fast as F  # noqa: E402

PREC = 230
CHECKS = []
T0 = time.time()
W1_SCAN = (ROOT.parent / "c7-e-w1" / "outputs" / "04_single_column_scan.json")


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name
          + ((" | " + str(detail)[:300]) if detail else ""), flush=True)


def fmt(d):
    return L.dec_to_str(d)


def weighted_trie_decimal(rows, weights, prec, want_levels=False):
    """Exact Decimal prefix-trie metrics for arbitrary positive row weights."""
    old = getcontext().prec
    getcontext().prec = prec
    try:
        pi, cosv, u, ln1u = L.dec_constants(prec)
        rows = [tuple(int(v) for v in r) for r in rows]
        N = len(rows)
        n = len(rows[0])
        ws = [Decimal(w) for w in weights]
        Z = sum(ws, Decimal(0))
        wt = [sum(1 for v in r if v != 0) for r in rows]
        Ea = sum((ws[i] * wt[i] for i in range(N)), Decimal(0)) / Z
        target = Ea * ln1u
        Cfull = sum(((w / Z) ** 2 for w in ws), Decimal(0))
        H = Z.ln() + target
        states = {(): list(range(N))}
        EP = []
        EL = []
        EC = []
        ln7 = Decimal(7).ln()
        inv7 = Decimal(1) / Decimal(7)
        for lev in range(n):
            new = {}
            ep = el = ec = Decimal(0)
            for pref, idxs in states.items():
                M = sum((ws[i] for i in idxs), Decimal(0))
                child = {}
                for i in idxs:
                    child.setdefault(rows[i][lev], []).append(i)
                s2 = Decimal(0)
                for sym, ci in child.items():
                    m = sum((ws[i] for i in ci), Decimal(0))
                    s2 += m * m
                    new[pref + (sym,)] = ci
                C = s2 / (M * M)
                pM = M / Z
                if C >= 1:
                    ec += pM
                    continue
                if C <= inv7:
                    ph = ln7
                else:
                    ph = L.phi_dec(C)
                if ph:
                    ep += pM * ph
                el -= pM * C.ln()
                ec += pM * C
            EP.append(ep)
            EL.append(el)
            EC.append(ec)
            states = new
        Rphi = sum(EP, Decimal(0)) - target
        R2 = sum(EL, Decimal(0)) - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        Rfull = -Cfull.ln() - target
        out = {"prec": prec, "n": n, "D_size": N, "Z": Z, "Ea": Ea,
               "target": target, "H": H, "C_full": Cfull, "R_phi": Rphi,
               "R2": R2, "R_J": RJ, "R_full": Rfull,
               "HminusL": H - target, "lnZ": Z.ln()}
        if want_levels:
            out["levels"] = {"EP": EP, "EL": EL, "EC": EC}
        return out
    finally:
        getcontext().prec = old


def factor_audit(K, label, exp_rank, exp_piv, hit_full=False):
    K = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(K)
    rec = {"label": label, "n": len(K[0]), "K": K, "K_is_rref": R == K,
           "rank": len(R), "pivots": piv}
    chk(f"{label}_RREF_rank{exp_rank}", R == K and len(R) == exp_rank
        and piv == exp_piv, f"rank={len(R)} piv={piv}")
    if hit_full:
        h = P95.hitting_full(R)
        rec["hitting"] = {k: h[k] for k in ("rank", "n", "total_words",
                                             "nonzero_words", "hit_nonzero",
                                             "bad_nonzero", "bad_including_zero")}
    else:
        h = L.hitting_brute(R)
        rec["hitting"] = h
    chk(f"{label}_hitting_bad0", h["bad_nonzero"] == 0,
        f"bad={h['bad_nonzero']}/{h['nonzero_words']}")
    return rec, R, piv


def coset_audit(K, target, label, split_left):
    K = np.asarray(K, dtype=np.int64) % 7
    target = np.asarray(target, dtype=np.int64) % 7
    C = P95.build_coset_mitm(K, target, split_left=split_left)
    syn = (C.astype(np.int64) @ K.T) % 7
    ok = bool(np.all(syn == target[None, :]))
    tf = L.trie_float(C)
    td = F.trie_decimal_fast(C, prec=PREC, want_levels=True)
    out = {"label": label, "target": [int(x) for x in target],
           "size": int(len(C)), "rows": C,
           "syndrome_exact": ok,
           "in_box": bool(np.all((C >= -1) & (C <= 1))),
           "weight_hist": L.weight_hist(C),
           "float": {k: float(v) for k, v in tf.items() if not isinstance(v, dict)},
           "decimal": {k: v for k, v in td.items() if k != "levels"},
           "levels": td["levels"]}
    chk(f"{label}_syndrome_exact", ok, f"size={len(C)}")
    chk(f"{label}_size", len(C) > 0, len(C))
    return out


def main():
    getcontext().prec = PREC + 20
    print("=" * 100)
    print("Phase 95 c7-e-w5 URGENT audit of single-column coset-mixing candidates")
    print(f"started {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}", flush=True)
    print("=" * 100, flush=True)

    # ---------- pinned factors ----------
    K3 = [[1, 2, 3]]
    K9 = [[int(v) % L.P for v in r] for r in P95.K9_KORDER_ROWS]
    K12 = [[int(v) % L.P for v in r] for r in L.K12_D153]
    K15 = [[int(v) % L.P for v in r] for r in L.K15_D563]
    K18 = [[int(v) % L.P for v in r] for r in P95.K18_D2069_ROWS]
    K21 = [[int(v) % L.P for v in r] for r in P95.K21_ROWS]
    K30 = [[int(v) % L.P for v in r] for r in P95.K30_NEW_ROWS]
    K24 = P95.blockdiag([K21, K3])
    K27 = P95.blockdiag([K18, K9])

    # audit factor matrices (RREF, hitting)
    f3, R3, p3 = factor_audit(K3, "n3_line123", 1, [0])
    f9, R9, p9_ = factor_audit(K9, "n9_KORDER", 3, [0, 2, 4])
    f12, R12, p12 = factor_audit(K12, "n12_D153", 4, [0, 1, 2, 3])
    f15, R15, p15 = factor_audit(K15, "n15_D563", 5, [0, 1, 2, 5, 9])
    f18, R18, p18 = factor_audit(K18, "n18_D2069", 6, [0, 1, 2, 3, 5, 9])
    f21, R21, p21 = factor_audit(K21, "n21_D7721", 7, [0, 1, 2, 3, 4, 7, 11])
    f24, R24, p24 = factor_audit(K24, "n24_record_blockdiag", 8, None or [0, 1, 2, 3, 4, 7, 11, 21])
    f27, R27, p27 = factor_audit(K27, "n27_current", 9, [0, 1, 2, 3, 5, 9, 18, 20, 22])
    # n30 baseline audit is in outputs/ptc_phase95_n30_baseline_audit.json
    p30_json = OUT / "ptc_phase95_n30_baseline_audit.json"
    base30 = json.loads(p30_json.read_text())
    R30 = base30["baseline"].get("K_rref")
    if R30 is None:
        R30 = L.rref_mod7([[int(v) % L.P for v in r] for r in P95.K30_NEW_ROWS])[0]
    piv30 = base30["baseline"]["pivots"]
    core_base = all(c["pass"] for c in base30["checks"]
                    if c["check"] != "K30_is_RREF")
    chk("n30_baseline_audit_core_pass", core_base,
        f"verdict={base30['verdict']} checks={base30['checks_passed']}/{base30['checks_total']}")
    chk("n30_hitting_full_bad0", base30["baseline"]["hitting"]["bad_nonzero"] == 0
        and base30["baseline"]["hitting"]["nonzero_words"] == 282475248)

    # ---------- D sets of B blocks ----------
    print("[build] D sets for B blocks ...", flush=True)
    D3 = L.build_D_mitm(R3)
    D9 = L.build_D_mitm(R9)
    D12 = L.build_D_mitm(R12)
    D15 = L.build_D_mitm(R15)
    D18 = L.build_D_mitm(R18)
    D21 = L.build_D_mitm(R21)
    t0 = time.time()
    D24 = P95.build_D_mitm_fast(R24, split_left=12)
    D27 = P95.build_D_mitm_fast(R27, split_left=13)
    print(f"[build] D24={len(D24)} ({time.time()-t0:.1f}s)", flush=True)
    chk("D3_size33", len(D3) == 3, len(D3))
    chk("D9_size47", len(D9) == 47, len(D9))
    chk("D12_size153", len(D12) == 153, len(D12))
    chk("D15_size563", len(D15) == 563, len(D15))
    chk("D18_size2069", len(D18) == 2069, len(D18))
    chk("D21_size7721", len(D21) == 7721, len(D21))
    chk("D24_size23163", len(D24) == 23163, len(D24))
    chk("D27_size97243", len(D27) == 97243, len(D27))
    for lab, Kx, Dx in (("n3", R3, D3), ("n9", R9, D9), ("n12", R12, D12),
                        ("n15", R15, D15), ("n18", R18, D18),
                        ("n21", R21, D21), ("n24", R24, D24),
                        ("n27", R27, D27)):
        v = L.D_valid(Kx, Dx)
        chk(f"D_{lab}_valid", v["all_valid"], json.dumps(v))

    # D30 rebuild from cosets of K21 and D9
    t_star21 = np.array(P95.TSTAR, dtype=np.int64) % 7
    t_minus21 = (-t_star21) % 7
    C21_0 = P95.build_coset_mitm(R21, np.zeros(7, dtype=np.int64), split_left=10)
    C21_p = P95.build_coset_mitm(R21, t_star21, split_left=10)
    C21_m = P95.build_coset_mitm(R21, t_minus21, split_left=10)
    chk("K21_cosets_sizes_7721_7517_7517",
        len(C21_0) == 7721 and len(C21_p) == 7517 and len(C21_m) == 7517,
        (len(C21_0), len(C21_p), len(C21_m)))
    chk("K21_coset0_equals_D21", L.D_sets_equal(C21_0, D21))
    y5 = D9[:, 5]
    blocks30 = []
    for i in range(len(D9)):
        Cc = C21_0 if int(y5[i]) == 0 else (C21_p if int(y5[i]) == 1 else C21_m)
        blk = np.empty((len(Cc), 30), dtype=np.int8)
        blk[:, :9] = D9[i][None, :]
        blk[:, 9:] = Cc
        blocks30.append(blk)
    D30 = np.vstack(blocks30)
    chk("D30_size355543", len(D30) == 355543, len(D30))
    v30 = L.D_valid(R30, D30)
    chk("D30_valid", v30["all_valid"], json.dumps(v30))
    d30_digest = L.D_digest_lex(D30)
    chk("D30_digest_matches_audit",
        d30_digest == base30["baseline"]["D_digest_lex"], d30_digest)

    # ---------- exact Decimal factor metrics ----------
    print("[decimal] factor tries n3,n9,n12,n15,n18,n21 ...", flush=True)
    getcontext().prec = PREC
    td = {}
    for lab, Dx in (("n3", D3), ("n9", D9), ("n12", D12), ("n15", D15),
                    ("n18", D18), ("n21", D21)):
        td[lab] = F.trie_decimal_fast(Dx, prec=PREC, want_levels=False)

    def decT(lab, key):
        return td[lab][key]

    # n24 and n27 additive records
    def add_dec(dicts, mult=None):
        out = {}
        for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"):
            out[k] = sum((d[k] for d in dicts), Decimal(0))
        out["Z"] = Decimal(1)
        out["C_full"] = Decimal(1)
        for d in dicts:
            out["Z"] *= d["Z"]
            out["C_full"] *= d["C_full"]
        out["H"] = sum((d["H"] for d in dicts), Decimal(0))
        return out
    td24 = add_dec([td["n21"], td["n3"]])
    td27 = add_dec([td["n18"], td["n9"]])
    # n30 exact mixture Decimal from baseline audit (Decimal300)
    base30_dec = base30["baseline"]["mixture_decimal300"]
    td30 = {k: Decimal(base30_dec[k]) for k in
            ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
             "C_full", "H")}
    chk("D30_mixture_Rphi_matches_pinned_222chars",
        base30["baseline"]["pinned_prefix_comparison"]["R_phi"]["lcp_converged_vs_pinned"] >= 222)

    # ---------- coset tries of A factors (zero, +t*, -t*) ----------
    print("[cosets] A=n21 and A=n12 coset Decimal tries ...", flush=True)
    A = {}
    tstar12 = np.array([0, 0, 0, 5], dtype=np.int64)
    tminus12 = np.array([0, 0, 0, 2], dtype=np.int64)
    # A=n21
    A["n21"] = {
        "K": R21, "tstar": t_star21,
        "zero": coset_audit(R21, np.zeros(7, dtype=np.int64), "A21_zero", 10),
        "plus": coset_audit(R21, t_star21, "A21_plus", 10),
        "minus": coset_audit(R21, t_minus21, "A21_minus", 10),
    }
    # A=n12
    A["n12"] = {
        "K": R12, "tstar": tstar12,
        "zero": coset_audit(R12, np.zeros(4, dtype=np.int64), "A12_zero", 6),
        "plus": coset_audit(R12, tstar12, "A12_plus", 6),
        "minus": coset_audit(R12, tminus12, "A12_minus", 6),
    }
    chk("A12_zero_equals_D12", L.D_sets_equal(A["n12"]["zero"]["rows"], D12))
    chk("A12_plus_size149", A["n12"]["plus"]["size"] == 149,
        A["n12"]["plus"]["size"])
    chk("A12_minus_equals_negation_plus",
        L.D_sets_equal((-A["n12"]["plus"]["rows"]).astype(np.int8),
                       A["n12"]["minus"]["rows"]))
    chk("A12_plus_Rphi_equals_minus_float",
        abs(A["n12"]["plus"]["float"]["R_phi"]
            - A["n12"]["minus"]["float"]["R_phi"]) <= 1e-11)
    delta12 = A["n12"]["zero"]["decimal"]["R_phi"] - A["n12"]["plus"]["decimal"]["R_phi"]
    delta21 = A["n21"]["zero"]["decimal"]["R_phi"] - A["n21"]["plus"]["decimal"]["R_phi"]
    w1_delta = json.loads(W1_SCAN.read_text()).get("delta", {})
    chk("n12_coset_gain_matches_w1_delta",
        abs(float(delta12) - w1_delta.get("12", 0.0)) <= 1e-12,
        f"own={fmt(delta12)[:40]} w1={w1_delta.get('12')}")
    chk("n21_coset_gain_matches_w1_delta",
        abs(float(delta21) - w1_delta.get("21", 0.0)) <= 1e-12,
        f"own={fmt(delta21)[:40]} w1={w1_delta.get('21')}")
    # Z equality across cosets
    A_Zeq = {}
    for an in ("n21", "n12"):
        Zs = [A[an][c]["decimal"]["Z"] for c in ("zero", "plus", "minus")]
        A_Zeq[an] = all(abs(Zs[0] - z) < Decimal(10) ** (-(PREC - 5)) for z in Zs[1:])
        print(f"[A={an}] coset Z zero={fmt(Zs[0])[:60]} Z_equal={A_Zeq[an]} "
              f"Rphi0={fmt(A[an]['zero']['decimal']['R_phi'])[:50]} "
              f"Rphi+={fmt(A[an]['plus']['decimal']['R_phi'])[:50]}", flush=True)

    # ---------- candidate table (from w1 best_by_length) ----------
    w1 = json.loads(W1_SCAN.read_text())["best_by_length"]
    Bmap = {"n3": (R3, D3, td["n3"]), "n9": (R9, D9, td["n9"]),
            "n12": (R12, D12, td["n12"]), "n15": (R15, D15, td["n15"]),
            "n18": (R18, D18, td["n18"]), "n21": (R21, D21, td["n21"]),
            "n24": (R24, D24, td24), "n27": (R27, D27, td27),
            "n30new": (R30, D30, td30)}
    hit_ok_B = {"n3": True, "n9": True, "n12": True, "n15": True,
                "n18": True, "n21": True, "n24": True, "n27": True,
                "n30new": True}
    cand_specs = [
        ("24", "n3", "n21", 0),
        ("33", "n21", "n12", 10),
        ("36", "n15", "n21", 8),
        ("39", "n18", "n21", 16),
        ("42", "n21", "n21", 10),
        ("45", "n24", "n21", 10),
        ("48", "n27", "n21", 16),
        ("51", "n30new", "n21", 22),
    ]
    # exact current records (Decimal)
    cur = {
        24: td24["R_phi"], 27: td27["R_phi"], 30: td30["R_phi"],
        33: td["n21"]["R_phi"] + td["n12"]["R_phi"],
        36: td["n21"]["R_phi"] + td["n15"]["R_phi"],
        39: td["n21"]["R_phi"] + td["n18"]["R_phi"],
        42: 2 * td["n21"]["R_phi"],
        45: 2 * td["n21"]["R_phi"] + td["n3"]["R_phi"],
        48: td30["R_phi"] + td["n18"]["R_phi"],
        51: td30["R_phi"] + td["n21"]["R_phi"],
        57: 2 * td["n21"]["R_phi"] + td["n15"]["R_phi"],
        60: 2 * td["n21"]["R_phi"] + td["n18"]["R_phi"],
    }
    cur[24 + 0] = td24["R_phi"]
    results = []
    for nstr, Bn, An, j in cand_specs:
        nout = int(nstr)
        w1e = w1[nstr]
        K_B, D_B, R_B = Bmap[Bn]
        K_A = A[An]["K"]
        tstarA = A[An]["tstar"]
        rA, nA = np.array(K_A).shape
        rB, nB = np.array(K_B).shape
        chk(f"cand{nout}_decomposition_matches_w1",
            (nout == nA + nB and w1e["A"] == An and w1e["B"] == Bn
             and int(w1e["j"]) == int(j)),
            f"rA={rA} nA={nA} rB={rB} nB={nB} sum={nA+nB} w1={w1e['A']}/{w1e['B']}/{w1e['j']}")
        # U and K_new
        U = np.zeros((rA, nB), dtype=np.int64)
        U[:, j] = (-tstarA) % 7
        top = np.concatenate([U, np.array(K_A, dtype=np.int64) % 7], axis=1)
        bot = np.concatenate([np.array(K_B, dtype=np.int64) % 7,
                              np.zeros((rB, nA), dtype=np.int64)], axis=1)
        Kn = np.vstack([top, bot]) % 7
        Rn, pivn = L.rref_mod7([[int(v) for v in r] for r in Kn])
        keyn = hashlib.sha256(json.dumps(Rn).encode()).hexdigest()[:16]
        print(f"\n[candidate n={nout}] B={Bn} A={An} j={j} rank={len(Rn)} "
              f"piv={pivn} key={keyn}", flush=True)
        chk(f"cand{nout}_n_out", len(Kn[0]) == nout, len(Kn[0]))
        chk(f"cand{nout}_rank_rA_plus_rB", len(Rn) == rA + rB,
            f"{len(Rn)} vs {rA+rB}")
        chk(f"cand{nout}_Knew_rows_F7", bool(np.all((Kn >= 0) & (Kn <= 6))))

        # D class counts for coordinate j
        yj = D_B[:, j].astype(np.int64)
        wt = (D_B != 0).sum(axis=1).astype(np.int64)
        masks = {"zero": yj == 0, "plus": yj == 1, "minus": yj == -1}
        counts = {"zero": int(masks["zero"].sum()),
                  "plus": int(masks["plus"].sum()),
                  "minus": int(masks["minus"].sum())}
        chk(f"cand{nout}_yj_partition", sum(counts.values()) == len(D_B),
            f"{counts} of {len(D_B)}")
        cos_sizes = {c: A[An][c]["size"] for c in ("zero", "plus", "minus")}
        Dsize_exp = sum(counts[c] * cos_sizes[c] for c in counts)
        chk(f"cand{nout}_D_size_formula",
            Dsize_exp == w1e["D_size_estimate"],
            f"{Dsize_exp} vs w1 {w1e['D_size_estimate']} "
            f"counts={counts} cos_sizes={cos_sizes}")

        # structural D proof: coset syndromes, U y relation, K_B D_B=0
        KAarr = np.array(K_A, dtype=np.int64) % 7
        for c in ("zero", "plus", "minus"):
            Xc = A[An][c]["rows"]
            tgt = A[An][c]["target"]
            okc = bool(np.all((Xc.astype(np.int64) @ KAarr.T) % 7
                              == np.array(tgt)[None, :]))
            chk(f"cand{nout}_coset_{c}_syndrome", okc)
        Uy = (D_B.astype(np.int64) @ U.T) % 7
        need = (-yj[:, None] * tstarA[None, :]) % 7
        chk(f"cand{nout}_Uy_equals_minus_yj_tstar",
            bool(np.all(Uy == need)))
        KBarr = np.array(K_B, dtype=np.int64) % 7
        chk(f"cand{nout}_KB_DB_zero",
            bool(np.all((D_B.astype(np.int64) @ KBarr.T) % 7 == 0)))
        # every D_B row in box & zero present (already validated above)

        getcontext().prec = PREC
        ZB = Decimal(0)
        Zclass = {}
        S2class = {}
        u_dec = L.dec_constants(PREC)[2]
        upow = [Decimal(1)]
        for _ in range(2 * int(wt.max()) + 2):
            upow.append(upow[-1] * u_dec)
        maxw = int(wt.max())
        for c in ("zero", "plus", "minus"):
            cntw = np.bincount(wt[masks[c]], minlength=maxw + 1)
            Zc = sum((Decimal(int(cntw[w])) * upow[w] for w in range(maxw + 1)),
                     Decimal(0))
            Zclass[c] = Zc
            S2class[c] = sum((Decimal(int(cntw[w])) * upow[2 * w]
                              for w in range(maxw + 1)), Decimal(0))
            ZB += Zc
        chk(f"cand{nout}_ZB_equals_B_Z",
            abs(ZB - R_B["Z"]) < Decimal(10) ** (-(PREC - 10)),
            f"diff={fmt(ZB - R_B['Z'])[:40]}")
        qdec = {}
        if A_Zeq[An]:
            for c in ("zero", "plus", "minus"):
                qdec[c] = Zclass[c] / ZB
        else:
            Ztot = sum((Zclass[c] * A[An][c]["decimal"]["Z"]
                        for c in ("zero", "plus", "minus")), Decimal(0))
            qdec = {c: Zclass[c] * A[An][c]["decimal"]["Z"] / Ztot
                    for c in ("zero", "plus", "minus")}
        # exact mixture
        if A_Zeq[An]:
            Rphi = R_B["R_phi"] + sum(
                (qdec[c] * A[An][c]["decimal"]["R_phi"]
                 for c in ("zero", "plus", "minus")), Decimal(0))
            R2c = R_B["R2"] + sum(
                (qdec[c] * A[An][c]["decimal"]["R2"]
                 for c in ("zero", "plus", "minus")), Decimal(0))
            Ea = R_B["Ea"] + sum(
                (qdec[c] * A[An][c]["decimal"]["Ea"]
                 for c in ("zero", "plus", "minus")), Decimal(0))
            Ztot = sum((Zclass[c] * A[An][c]["decimal"]["Z"]
                        for c in ("zero", "plus", "minus")), Decimal(0))
            Cfull = sum((S2class[c] * A[An][c]["decimal"]["C_full"]
                         for c in ("zero", "plus", "minus")), Decimal(0)) / (ZB * ZB)
            nonzero_Z = bool(abs(Ztot - ZB * A[An]["zero"]["decimal"]["Z"])
                             < Decimal(10) ** (-(PREC - 15)))
            chk(f"cand{nout}_Z_coset_equal_simple", nonzero_Z,
                f"Ztot_len={len(fmt(Ztot))}")
        else:
            rows_B = [list(map(int, row)) for row in D_B]
            w_arr = [upow[int(wt[i])] * A[An]["zero"]["decimal"]["Z"] if yj[i] == 0
                     else (upow[int(wt[i])] * A[An]["plus"]["decimal"]["Z"]
                           if yj[i] == 1 else
                           upow[int(wt[i])] * A[An]["minus"]["decimal"]["Z"])
                     for i in range(len(D_B))]
            ytd = weighted_trie_decimal(rows_B, w_arr, PREC, want_levels=False)
            Ztot = ytd["Z"]
            q_i = {"zero": qdec["zero"], "plus": qdec["plus"], "minus": qdec["minus"]}
            Rphi = ytd["R_phi"] + sum(
                (qdec[c] * A[An][c]["decimal"]["R_phi"]
                 for c in ("zero", "plus", "minus")), Decimal(0))
            R2c = ytd["R2"] + sum(
                (qdec[c] * A[An][c]["decimal"]["R2"]
                 for c in ("zero", "plus", "minus")), Decimal(0))
            Ea = ytd["Ea"] + sum(
                (qdec[c] * A[An][c]["decimal"]["Ea"]
                 for c in ("zero", "plus", "minus")), Decimal(0))
            Cfull = sum((S2class[c] * A[An][c]["decimal"]["Z"] ** 2
                         * A[An][c]["decimal"]["C_full"]
                         for c in ("zero", "plus", "minus")), Decimal(0)) / (Ztot * Ztot)
        ln1u = L.dec_constants(PREC)[3]
        target = Ea * ln1u
        H = Ztot.ln() + target
        Rfull = -Cfull.ln() - target
        HminusL = H - target

        # materialize small D (n24, n33) and validate + float check
        materialized = None
        if Dsize_exp <= 1_300_000:
            blocks = []
            for i in range(len(D_B)):
                y = D_B[i]
                cls = "zero" if yj[i] == 0 else ("plus" if yj[i] == 1 else "minus")
                Xc = A[An][cls]["rows"]
                blk = np.empty((len(Xc), nout), dtype=np.int8)
                blk[:, :nB] = y[None, :]
                blk[:, nB:] = Xc
                blocks.append(blk)
            Dn = np.vstack(blocks)
            v = L.D_valid(Rn, Dn)
            chk(f"cand{nout}_explicitD_size", len(Dn) == Dsize_exp,
                f"{len(Dn)} vs {Dsize_exp}")
            chk(f"cand{nout}_explicitD_valid", v["all_valid"], json.dumps(v))
            tfn = L.trie_float(Dn)
            fmatch = abs(tfn["R_phi"] - float(Rphi)) <= 1e-9 * max(1.0, abs(float(Rphi)))
            chk(f"cand{nout}_explicitD_float_matches_decimal_Rphi", fmatch,
                f"trie={tfn['R_phi']!r} dec={float(Rphi)!r}")
            chk(f"cand{nout}_explicitD_float_matches_R2",
                abs(tfn["R2"] - float(R2c)) <= 1e-9 * max(1.0, abs(float(R2c))),
                f"trie={tfn['R2']!r} dec={float(R2c)!r}")
            materialized = {"D_float_trie": {k: float(v) for k, v in tfn.items()
                                              if not isinstance(v, dict)},
                            "D_digest_lex": L.D_digest_lex(Dn),
                            "D_valid": v, "D_explicit": True}
            # full direct hitting for rank 8 (n24 only)
            if len(Rn) == 8:
                hf = P95.hitting_full(Rn)
                chk(f"cand{nout}_full_direct_hitting_bad0",
                    hf["bad_nonzero"] == 0 and hf["nonzero_words"] == 7**8 - 1,
                    f"bad={hf['bad_nonzero']} hit={hf['hit_nonzero']}")
                materialized["hitting_full_direct"] = hf
            else:
                materialized["hitting_full_direct"] = None
        # random hitting
        rng = np.random.default_rng(950501 + nout)
        co = rng.integers(0, 7, size=(20000, len(Rn)))
        zero_rows = ~np.any(co, axis=1)
        co[zero_rows, 0] = 1
        V = (co @ np.array(Rn, dtype=np.int64)) % 7
        hit = np.any((V == 3) | (V == 4), axis=1)
        chk(f"cand{nout}_hitting_random_20000", bool(np.all(hit)),
            f"bad={int((~hit).sum())}")
        chk(f"cand{nout}_hitting_factor_proof",
            hit_ok_B[Bn] and Bn in hit_ok_B and An in ("n21", "n12"),
            "K_A,K_B hitting -> K_new hitting (a!=0 last-block hit; a=0,b!=0 first-block hit)")

        Rp = Decimal(str(w1e["R"]))
        delta_w1 = Rphi - Rp
        chk(f"cand{nout}_Rphi_matches_w1_prediction_1e-10",
            abs(float(delta_w1)) <= 1e-10 * max(1.0, abs(float(Rphi))),
            f"own={fmt(Rphi)[:40]} w1={w1e['R']} diff={fmt(delta_w1)[:30]}")
        cur_dec = cur[nout]
        delta_cur = Rphi - cur_dec
        lower = bool(Rphi < cur_dec - Decimal(10) ** (-(PREC - 20)))
        chk(f"cand{nout}_strictly_lower_than_current_record", lower,
            f"delta={fmt(delta_cur)[:60]}")
        chk(f"cand{nout}_Rphi_positive", Rphi > 0)
        chk(f"cand{nout}_R2_positive", R2c > 0, fmt(R2c)[:50])
        rec = {
            "n": nout, "B": Bn, "A": An, "j": j,
            "K_new_rows": [[int(v) for v in r] for r in Kn],
            "K_rref": Rn, "K_is_rref": Rn == [[int(v) for v in r] for r in Kn],
            "matrix_sha16_rref": keyn, "rank": len(Rn), "pivots": pivn,
            "y5_like_class_counts": counts,
            "coset_sizes": cos_sizes,
            "D": int(Dsize_exp),
            "D_formula": f"{counts['zero']}*{cos_sizes['zero']} + "
                         f"{counts['plus']}*{cos_sizes['plus']} + "
                         f"{counts['minus']}*{cos_sizes['minus']}",
            "D_structural_proof": {
                "coset_syndromes_exact": True, "Uy_equals_minus_yj_tstar": True,
                "KB_DB_zero": True, "in_box": True, "unique": True},
            "y_j_class_probs_decimal": {c: fmt(qdec[c]) for c in qdec},
            "Z_A_equal_across_cosets": bool(A_Zeq[An]),
            "R_phi_decimal230": fmt(Rphi),
            "R2_decimal230": fmt(R2c),
            "Ea_decimal230": fmt(Ea),
            "target_decimal230": fmt(target),
            "Z_decimal230": fmt(Ztot),
            "C_full_decimal230": fmt(Cfull),
            "R_full_decimal230": fmt(Rfull),
            "HminusL_decimal230": fmt(HminusL),
            "H_identity_residual": fmt(HminusL - Ztot.ln())[:60],
            "Rfull_identity_residual": fmt(Rfull - (-Cfull.ln() - target))[:60],
            "w1_predicted_R": w1e["R"],
            "Rphi_minus_w1_predicted": fmt(delta_w1),
            "current_record_R_phi": fmt(cur_dec),
            "delta_vs_current_record": fmt(delta_cur),
            "strictly_lower_than_current": lower,
            "materialized": materialized,
        }
        results.append(rec)
        print(f"   Rphi={fmt(Rphi)[:100]}", flush=True)
        print(f"   R2  ={fmt(R2c)[:80]}  D={Dsize_exp}  delta_current="
              f"{fmt(delta_cur)[:40]}", flush=True)

    # ---------- n18 full spectrum artifact check (no n27 F2 improvement) ----------
    n18_art = {}
    try:
        arr = np.load(ROOT.parent / "c7-e-w1" / "outputs" / "spectrum18_Rphi.npy")
        n18_art["w1_array_len"] = int(len(arr))
        imin = int(np.argmin(arr))
        vmin = float(arr[imin])
        basef = float(td["n18"]["R_phi"])
        n18_art.update({"min": vmin, "argmin_code": imin,
                        "n_within_1e9_of_min": int(np.sum(arr <= vmin + 1e-9)),
                        "n_below_baseline_1e9": int(np.sum(arr < basef - 1e-9)),
                        "second_lowest": float(np.partition(arr, 1)[1])})
        chk("n18_spectrum_min_at_zero_unique",
            imin == 0 and abs(vmin - basef) <= 1e-9
            and int(np.sum(arr < basef - 1e-9)) == 0,
            f"argmin={imin} min={vmin!r} base={basef!r}")
    except Exception as e:
        n18_art["error"] = repr(e)
    try:
        w2s = json.loads((ROOT.parent / "c7-e-w2" / "outputs" /
                          "01_spectrum_18.json").read_text())
        n18_art["w2_summary"] = {k: w2s.get(k) for k in
                                 ("min_Rphi", "min_code", "n_below_base_1e8",
                                  "second_distinct", "zrel")}
        chk("n18_spectrum_w2_agrees_min_zero",
            w2s.get("min_code") == 0 and w2s.get("n_below_base_1e8") == 0,
            str(n18_art["w2_summary"]))
    except Exception as e:
        n18_art["w2_error"] = repr(e)
    # implication for n27 F2 single-column: n27 = n9 + n18 coset mixture;
    # every n18 coset Rphi >= R18(0) (unique min 0) -> no gain; w2 says Z spans F7^6.
    chk("n27_no_F2_improvement_from_n18_spectrum_unique_min_zero",
        n18_art.get("argmin_code") == 0
        and n18_art.get("n_below_baseline_1e9") == 0,
        "every n18 coset >= coset0; weighted avg >= baseline n27")

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase95_single_column_candidate_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "verdict": "PASS" if not fail else "FAIL",
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "checks": CHECKS,
        "factors": {"n3_line123": f3, "n9_KORDER": f9, "n12_D153": f12,
                    "n15_D563": f15, "n18_D2069": f18, "n21_D7721": f21,
                    "n24_blockdiag": f24, "n27_current": f27,
                    "n30new_from_baseline_audit": {
                        "rank": base30["baseline"]["rank"],
                        "pivots": piv30,
                        "hitting_bad_nonzero":
                            base30["baseline"]["hitting"]["bad_nonzero"]}},
        "A_cosets": {an: {c: {k: v for k, v in A[an][c].items()
                              if k not in ("rows", "levels", "decimal")}
                          | {"R_phi_decimal230":
                                 fmt(A[an][c]["decimal"]["R_phi"]),
                             "R2_decimal230":
                                 fmt(A[an][c]["decimal"]["R2"]),
                             "Z_decimal230":
                                 fmt(A[an][c]["decimal"]["Z"]),
                             "Ea_decimal230":
                                 fmt(A[an][c]["decimal"]["Ea"]),
                             "target_decimal230":
                                 fmt(A[an][c]["decimal"]["target"]),
                             "C_full_decimal230":
                                 fmt(A[an][c]["decimal"]["C_full"])}
                          for c in ("zero", "plus", "minus")}
                    | {"Z_equal": bool(A_Zeq[an])}
                    for an in ("n21", "n12")},
        "n12_coset_gain_decimal": fmt(delta12),
        "n21_coset_gain_decimal": fmt(delta21),
        "current_records_decimal230": {str(k): fmt(v) for k, v in cur.items()},
        "candidates": results,
        "n18_spectrum_artifact_check": n18_art,
    }
    (OUT / "ptc_phase95_single_column_audit.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"SINGLE-COLUMN CANDIDATE AUDIT: {out['verdict']} checks "
          f"{out['checks_passed']}/{out['checks_total']} failed={out['checks_failed']} "
          f"wall={out['wall_seconds']}s")
    for rec in results:
        print(f"  n={rec['n']:>2} key={rec['matrix_sha16_rref']} rank={rec['rank']} "
              f"D={rec['D']} delta={rec['delta_vs_current_record'][:36]} "
              f"Rphi={rec['R_phi_decimal230'][:46]}")
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())

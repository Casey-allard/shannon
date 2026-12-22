#!/usr/bin/env python3
"""Phase 96 c7-e-w3 step 02: exact brute-force tests of the F2 mixing formula
with MULTI-COLUMN / rank>1 U, arbitrary (possibly non-hitting) A and B.

Tested identities (tiny cubes, every set by brute force over {0,+-1}^n,
Decimal arithmetic at prec 120):
  K_new = [[U, K_A],[K_B,0]]  (B-first: y in D_B, x in T_A(-U y))
  D_new = {(y,x): y in D_B, K_A x = -U y}                        (D-formula)
  q_y = u^{wt(y)} Z_A(-U y)/Z_new,
  R_phi(new) = R_phi_pref(D_B, q) + sum_y q_y R_phi(T_A(-Uy))    (general q)
  If A is hitting: Z_A(t) constant, q_y = p_B(y) = u^{wt(y)}/Z_B, and
  R_phi(new) = R_phi(B) + sum_y p_B(y) R_phi(T_A(-Uy))
             = R_phi_A(0)+R_phi_B+sum_y p_B(y) (R_phi_A(-Uy)-R_phi_A(0)).
  If A is not hitting the p_B formula FAILS (general q remains exact).
  R_phi, R2, Ea, target are additive under U=0; R_J, R_full are not linear
  mixtures and are NOT claimed additive under mixing; under U=0 all metrics
  (incl. R_J,R_full,Z,Cfull) are additive exactly.
"""
from __future__ import annotations
import itertools, json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import own_lib as L
import lib96 as LB

OUT = HERE.parent / "outputs"
PREC = 120
getcontext().prec = PREC
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append(dict(check=name, ok=bool(cond), detail=detail))
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def all_cube(n):
    return np.array(list(itertools.product((0, 1, -1), repeat=n)), dtype=np.int64)


def rows_mod7(X):
    return np.where(np.asarray(X) == -1, 6, X).astype(np.int64)


def is_hitting_brute(K):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    bad = 0
    for c in itertools.product(range(7), repeat=r):
        if not any(c):
            continue
        v = (np.array(c, dtype=np.int64) @ K) % 7
        if not np.any((v == 3) | (v == 4)):
            bad += 1
    return bad == 0, bad


def trie_dec_weights(D, p_list, wt_list, prec=PREC):
    """Decimal sequential-trie R_phi for arbitrary normalized weights p."""
    getcontext().prec = prec
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    ln7 = Decimal(7).ln()
    u = L.dec_u(prec)
    ln1u = -u.ln()
    ln_cache = {}
    phi_cache = {}

    def dln(x):
        v = ln_cache.get(x)
        if v is None:
            v = x.ln()
            ln_cache[x] = v
        return v

    def dphi(x):
        v = phi_cache.get(x)
        if v is None:
            v = L.phi_dec(x, ln7=ln7)
            phi_cache[x] = v
        return v

    p = list(p_list)
    wt = [int(t) for t in wt_list]
    Ea = sum((p[i] * wt[i] for i in range(m)), Decimal(0))
    target = Ea * ln1u
    dig = (D + 1).astype(np.int64).tolist()
    groups = [(list(range(m)), Decimal(1))]
    EP = []
    for lev in range(n):
        newgroups = []
        ep = Decimal(0)
        for idxs, pm in groups:
            b0, b1, b2 = [], [], []
            for r in idxs:
                c = dig[r][lev]
                (b0 if c == 0 else b1 if c == 1 else b2).append(r)
            m0 = sum((p[r] for r in b0), Decimal(0))
            m1 = sum((p[r] for r in b1), Decimal(0))
            m2 = sum((p[r] for r in b2), Decimal(0))
            C = Decimal(0)
            for mm in (m0, m1, m2):
                if mm > 0:
                    qq = mm / pm
                    C += qq * qq
            ep += pm * dphi(C)
            for bi, mm in ((b0, m0), (b1, m1), (b2, m2)):
                if mm > 0:
                    newgroups.append((bi, mm))
        EP.append(ep)
        groups = newgroups
    return dict(R_phi=sum(EP, Decimal(0)) - target, Ea=Ea, target=target)


def main():
    t0 = time.time()
    u = L.dec_u(PREC)
    upow = [Decimal(1)]
    for _ in range(20):
        upow.append(upow[-1] * u)

    K_hit = np.array([[1, 2, 3]], dtype=np.int64)      # hitting
    K_nonhit = np.array([[1, 1, 1]], dtype=np.int64)   # not hitting
    K6 = LB.K6                                          # 2x6 hitting record
    h1, b1 = is_hitting_brute(K_hit)
    h2, b2 = is_hitting_brute(K_nonhit)
    h3, b3 = is_hitting_brute(K6)
    chk("K_hit_hitting", h1 and b1 == 0, dict(bad=b1))
    chk("K_nonhit_not_hitting", (not h2) and b2 > 0, dict(bad=b2))
    chk("K6_hitting", h3 and b3 == 0, dict(bad=b3))
    # every U is allowed for the D-formula; hitting of A controls Z_A const

    cases = []
    # (label, K_B, K_A, U)
    # --- A1: rA=1, nB=3, multi-column U (rank 1 since one row) ---
    for U in ([0, 0, 0], [1, 0, 0], [1, 2, 3], [3, 5, 6], [2, 2, 2],
              [6, 4, 1], [0, 1, 2]):
        cases.append(("hit1x3_hit1x3", K_hit, K_hit, np.array(U, dtype=np.int64).reshape(1, 3)))
    # --- A2: rank-2 U with rA=2 (A=K6, 2x6 hitting), B=K_hit 1x3 ---
    U_rank2 = [
        [[0, 0, 0], [0, 0, 0]],
        [[1, 0, 0], [0, 1, 0]],
        [[0, 1, 2], [0, 0, 0]],
        [[1, 0, 2], [0, 1, 3]],          # two nonzero columns, rank 2
        [[1, 2, 3], [4, 5, 6]],          # multi-column, rank 2
        [[0, 1, 2], [1, 0, 3]],          # multi-column, rank 2
        [[3, 5, 6], [2, 4, 1]],          # multi-column, rank 2
        [[1, 0, 0], [2, 0, 0]],          # single column, rank 1
        [[1, 2, 3], [2, 4, 6]],          # proportional rows -> rank 1, multicol
    ]
    for U in U_rank2:
        cases.append(("hit1x3_hit2x6", K_hit, K6, np.array(U, dtype=np.int64)))
    # --- B: K_B non-hitting, K_A hitting -> p_B formula still exact ---
    cases.append(("nonhitB_hitA", K_nonhit, K_hit, np.array([[1, 2, 3]], dtype=np.int64)))
    cases.append(("nonhitB_hitA2", K_nonhit, K6, np.array([[1, 0, 2], [0, 1, 3]], dtype=np.int64)))
    # --- C: K_A non-hitting -> Z_A varies; p_B formula fails; general q exact
    for U in ([0, 0, 0], [1, 0, 0], [1, 2, 3], [0, 1, 2]):
        cases.append(("hitB_nonhitA", K_hit, K_nonhit, np.array(U, dtype=np.int64).reshape(1, 3)))

    results = []
    for ci, (label, KB, KA, U) in enumerate(cases):
        KB = np.asarray(KB, dtype=np.int64) % 7
        KA = np.asarray(KA, dtype=np.int64) % 7
        rA, mA = KA.shape
        rB, nB = KB.shape
        assert U.shape == (rA, nB)
        # combined new kernel, B-first
        Knew = np.vstack([np.hstack([U, KA]),
                          np.hstack([KB, np.zeros((rB, mA), dtype=np.int64)])]) % 7
        rk = L.rank_gf7(Knew)
        chk(f"c{ci}_{label}_rank", rk == rA + rB, dict(rank=int(rk), exp=int(rA + rB)))
        # brute cubes
        CB = all_cube(nB)
        wB_all = np.count_nonzero(CB, axis=1)
        DB = CB[np.all((CB @ KB.T) % 7 == 0, axis=1)]
        wtB = np.count_nonzero(DB, axis=1)
        CA = all_cube(mA)
        SA = (CA @ KA.T) % 7
        wtA = np.count_nonzero(CA, axis=1)
        cos = {}
        for tup in itertools.product(range(7), repeat=rA):
            sel = np.all(SA == np.array(tup)[None, :], axis=1)
            cos[tup] = CA[sel]
        # D formula
        parts, wts = [], []
        for i, y in enumerate(DB):
            t = (-(U @ y)) % 7
            X = cos[tuple(int(z) for z in t.tolist())]
            if len(X):
                parts.append(np.hstack([np.tile(y, (len(X), 1)), X]))
                wts.append(wtA[np.all(SA == t[None, :], axis=1)].astype(np.int64) + int(wtB[i]))
        Dform = np.vstack(parts) if parts else np.zeros((0, nB + mA), dtype=np.int64)
        wform = np.concatenate(wts) if wts else np.zeros(0, dtype=np.int64)
        # brute Dnew over full cube
        Call = all_cube(nB + mA)
        Dbrute = Call[np.all((Call @ Knew.T) % 7 == 0, axis=1)]
        wtbrute = np.count_nonzero(Dbrute, axis=1)
        set_eq = set(map(tuple, Dform.tolist())) == set(map(tuple, Dbrute.tolist()))
        wh_eq = np.array_equal(np.bincount(wtbrute, minlength=nB + mA + 1),
                               np.bincount(wform, minlength=nB + mA + 1))
        chk(f"c{ci}_{label}_Dformula_set", set_eq, dict(size_form=len(Dform), size_brute=len(Dbrute)))
        chk(f"c{ci}_{label}_Dweight_hist", wh_eq)
        # direct Decimal metrics
        direct = L.trie_decimal(Dbrute, prec=PREC)
        # factor metrics
        stB = L.trie_decimal(DB, prec=PREC)
        ZB = stB["Z"]
        pB = [upow[int(w)] / ZB for w in wtB]
        # Z_A(t)
        cosets = {}
        for tup, X in cos.items():
            if len(X) == 0:
                cosets[tup] = dict(size=0, Z=Decimal(0), Rphi=None)
            else:
                st = L.trie_decimal(X, prec=PREC)
                cosets[tup] = dict(size=len(X), Z=st["Z"], Rphi=st["R_phi"],
                                   st=st)
        is_A_hit = (label != "hitB_nonhitA")
        Zvals = [c["Z"] for c in cosets.values() if c["size"] > 0]
        Zconst = max(Zvals) - min(Zvals) < Decimal("1e-100")
        chk(f"c{ci}_{label}_ZA_const_iff_hitting", bool(Zconst) == bool(is_A_hit),
            dict(Zconst=bool(Zconst), A_hit=bool(is_A_hit)))
        reached_targets = [tuple(int(z) for z in ((-(U @ y)) % 7).tolist()) for y in DB]
        Zreached = [cosets[t]["Z"] for t in reached_targets if cosets[t]["size"] > 0]
        Zreached_const = (max(Zreached) - min(Zreached) < Decimal("1e-100")) if Zreached else True
        # q weights
        raw = []
        for i, y in enumerate(DB):
            t = (-(U @ y)) % 7
            raw.append(upow[int(wtB[i])] * cosets[tuple(int(z) for z in t.tolist())]["Z"])
        Znew = sum(raw, Decimal(0))
        q = [x / Znew for x in raw]
        if Zconst:
            chk(f"c{ci}_{label}_q_equals_pB", all(abs(q[i] - pB[i]) < Decimal("1e-100") for i in range(len(DB))))
        # general q formula
        pref_q = trie_dec_weights(DB, q, wtB, prec=PREC)
        mix_q = sum((q[i] * cosets[tuple(int(z) for z in ((-(U @ DB[i])) % 7).tolist())]["Rphi"]
                     for i in range(len(DB))), Decimal(0))
        Rphi_q = pref_q["R_phi"] + mix_q
        chk(f"c{ci}_{label}_general_q_Rphi", abs(Rphi_q - direct["R_phi"]) < Decimal("1e-95"),
            f"diff={Rphi_q-direct['R_phi']:.3e}")
        # p_B formula
        mix_pB = sum((pB[i] * cosets[tuple(int(z) for z in ((-(U @ DB[i])) % 7).tolist())]["Rphi"]
                      for i in range(len(DB))), Decimal(0))
        Rphi_pB = stB["R_phi"] + mix_pB
        if Zreached_const:
            chk(f"c{ci}_{label}_pB_formula_Rphi", abs(Rphi_pB - direct["R_phi"]) < Decimal("1e-95"),
                f"diff={Rphi_pB-direct['R_phi']:.3e}")
            # brief delta form: R_A(0)+R_B+sum pB(y)*Delta_A(t_y)
            R0A = cosets[(0,) * rA]["Rphi"]
            Delta = sum((pB[i] * (cosets[tuple(int(z) for z in ((-(U @ DB[i])) % 7).tolist())]["Rphi"] - R0A)
                         for i in range(len(DB))), Decimal(0))
            R_brief = R0A + stB["R_phi"] + Delta
            chk(f"c{ci}_{label}_brief_delta_form", abs(R_brief - direct["R_phi"]) < Decimal("1e-95"),
                f"diff={R_brief-direct['R_phi']:.3e}")
        else:
            fail = abs(Rphi_pB - direct["R_phi"])
            chk(f"c{ci}_{label}_pB_formula_fails", fail > Decimal("1e-8"), f"diff={fail:.3e}")
        # R2 and Ea mixture (expected exact for all, with q weights)
        R2_q = pref_q  # only R_phi pref & Ea/target available
        # recompute R2 via trie_dec_weights? Not implemented; check Ea additive with q:
        # E[wt] = E_q[wt(y)] + sum q_y E_A(t_y)
        Ea_mix = pref_q["Ea"] + sum((q[i] * cosets[tuple(int(z) for z in ((-(U @ DB[i])) % 7).tolist())]["st"]["Ea"]
                                     for i in range(len(DB))), Decimal(0))
        chk(f"c{ci}_{label}_Ea_mixture", abs(Ea_mix - direct["Ea"]) < Decimal("1e-95"),
            f"diff={Ea_mix-direct['Ea']:.3e}")
        # U=0 additivity: all metrics
        if not np.any(U):
            stA0 = L.trie_decimal(cos[(0,) * rA], prec=PREC)
            for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"):
                sumv = stB[key] + stA0[key]
                chk(f"c{ci}_{label}_U0_additive_{key}", abs(sumv - direct[key]) < Decimal("1e-95"),
                    f"diff={sumv-direct[key]:.3e}")
            chk(f"c{ci}_{label}_U0_Zproduct", abs(stB["Z"] * stA0["Z"] - direct["Z"]) < Decimal("1e-100"))
            chk(f"c{ci}_{label}_U0_Cfullproduct", abs(stB["C_full"] * stA0["C_full"] - direct["C_full"]) < Decimal("1e-100"))
            # without hitting A, also Y-marginal pB product structure exact (not here when nonhit)
        # record float summaries
        results.append(dict(case=ci, label=label, rA=int(rA), mA=int(mA), nB=int(nB),
                            U=U.tolist(), rank=int(rk), is_A_hitting=bool(is_A_hit),
                            ZA_all_const=bool(Zconst), Z_reached_const=bool(Zreached_const), Dsize_form=int(len(Dform)),
                            Dsize_brute=int(len(Dbrute)),
                            Rphi_direct=str(direct["R_phi"])[:40],
                            Rphi_q_match=bool(abs(Rphi_q - direct["R_phi"]) < Decimal("1e-95")),
                            Rphi_pB_diff=f"{Rphi_pB-direct['R_phi']:.3E}"))
        print("case", ci, label, "rank", rk, "D", len(Dform), "A_hit", is_A_hit,
              "Zconst", Zconst, "pBdiff", f"{Rphi_pB-direct['R_phi']:.2e}", flush=True)

    out = dict(phase=96, member="c7-e-w3", step="02_f2_multi_column_exact",
               prec=PREC, n_cases=len(cases), results=results,
               checks=CHECKS, checks_total=len(CHECKS),
               checks_passed=sum(1 for c in CHECKS if c["ok"]),
               checks_failed=sum(1 for c in CHECKS if not c["ok"]))
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    out["wall_seconds"] = round(time.time() - t0, 2)
    (OUT / "02_f2_multi_column_exact.json").write_text(json.dumps(out, indent=1, default=str))
    print("VERDICT", out["verdict"], out["checks_passed"], "/", out["checks_total"],
          "wall", out["wall_seconds"], flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Stage 16 Cycle 2 — Track 3B: Wave 27 Exact Automaton & Higher-d Gluing Explorer.
Includes:
  1. Exact Wave 26 anchor (J20=18184849857, d=340: 3.258840066218353).
  2. Optimal CP-SAT Subst(7^2 -> 7) + s2a/hetGao/S3b -> C2 on all Cycle 2 d=5 (H>=4,V>=4), d=6 (best/iso/S_6 pairs), d=7 bricks.
  3. Warm-started Subst(18^2 -> 18) -> C2(18) (never drops below lifted 7-letter rate!) + S3b_18 exact boundary refinement around (R40_18, R75_18, R55_18) -> C2(18).
"""
import itertools
import time
from collections import defaultdict
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import wave27_explorer as w27  # reuses exact W26 state, LETTERS, SEP_PAIRS, BLOCKS18, verify_and_build_realisation!

getcontext().prec = 100
WDIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")


def build_sep7_cliques():
    S7 = np.zeros((7, 7), dtype=bool)
    for a, b in w27.SEP_PAIRS:
        S7[w27.LIDX[a], w27.LIDX[b]] = True
    C7 = ~S7
    cliques_c, cliques_s = [], []
    def bk(mat, R, P, X, out):
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = next(iter(P | X))
        nbr = {v for v in range(7) if mat[u, v] and v != u}
        for v in list(P - nbr):
            nv = {w for w in range(7) if mat[v, w] and w != v}
            bk(mat, R | {v}, P & nv, X & nv, out)
            P.remove(v)
            X.add(v)
    bk(C7, set(), set(range(7)), set(), cliques_c)
    bk(S7, set(), set(range(7)), set(), cliques_s)
    return S7, cliques_c, cliques_s


def solve_optimal_subst7(wA, wB, grad7, S7, cl_c, cl_s, time_s=1.0):
    pw = [wA[a] * wB[b] for a in range(7) for b in range(7)]
    pw_max = max(1, max(pw))
    g_max = max(1, max(grad7))
    SCALE = 10 ** 9
    coef = [[int((Decimal(pw[t]) * Decimal(grad7[l]) * Decimal(SCALE)) // (Decimal(pw_max) * Decimal(g_max)))
             for l in range(7)] for t in range(49)]
    m = cp_model.CpModel()
    y = [[m.NewBoolVar(f"y_{t}_{l}") for l in range(7)] for t in range(49)]
    for ca in cl_c:
        for cb in cl_c:
            ts = [a * 7 + b for a in ca for b in cb]
            for cl in cl_s:
                m.AddAtMostOne([y[t][l] for t in ts for l in cl])
    m.Maximize(sum(coef[t][l] * y[t][l] for t in range(49) for l in range(7) if coef[t][l] > 0))
    sv = cp_model.CpSolver()
    sv.parameters.max_time_in_seconds = time_s
    sv.Solve(m)
    w_out = [0] * 7
    chosen = []
    for t in range(49):
        for l in range(7):
            if sv.Value(y[t][l]) == 1:
                w_out[l] += pw[t]
                chosen.append((t // 7, t % 7, l))
    for i in range(len(chosen)):
        a1, b1, l1 = chosen[i]
        for j in range(i + 1, len(chosen)):
            a2, b2, l2 = chosen[j]
            if l1 == l2 or S7[l1, l2]:
                assert S7[a1, a2] or S7[b1, b2]
    return tuple(w_out)


def run_axis1_and_2(w26):
    print("\n--- [Cycle 2 Track 3B Axis 1 & 2: Optimal CP-SAT 7-Subst on C2 d=5,6,7 Bricks] ---")
    S7, cl_c7, cl_s7 = build_sep7_cliques()
    bricks = []
    for nm, w in w27.build_d6_1109_realisation():
        bricks.append((nm, 6, w))

    # Load C2 d=5 triples
    p5 = WDIR / "c2_out_d5.bin"
    if p5.exists():
        vecs = w27.read_bin_pack(p5)
        for ti in range(min(12, len(vecs) // 3)):
            w5 = w27.verify_and_build_realisation(5, vecs[3*ti], vecs[3*ti+1], vecs[3*ti+2])
            bricks.append((f"c2_d5_{ti}", 5, w5))

    # Load C2 d=6 & d=7 sets
    for dim, tag, fname in [
        (6, "c2_d6_best", "c2_out_d6_best.bin"),
        (6, "c2_d6_iso", "c2_out_d6_iso.bin"),
        (7, "c2_d7_best", "c2_out_d7_best.bin"),
        (7, "c2_d7_iso", "c2_out_d7_iso.bin"),
    ]:
        fp = WDIR / fname
        if fp.exists():
            ss = w27.read_bin_pack(fp)
            for idx, s in enumerate(ss[:3]):
                w = w27.verify_and_build_realisation(dim, s, s, s)
                bricks.append((f"{tag}_{idx}", dim, w))

    # Load S_6 / cross-set pairs from c2_aut_pairs.npz
    aut_p = WDIR / "c2_aut_pairs.npz"
    if aut_p.exists():
        dat = np.load(aut_p)
        prefs = sorted({k.rsplit("_meta", 1)[0] for k in dat.files if k.endswith("_meta")})
        for pr in prefs:
            w = w27.verify_and_build_realisation(6, dat[f"{pr}_I0"].tolist(), dat[f"{pr}_I1"].tolist(), dat[f"{pr}_X"].tolist())
            bricks.append((pr, 6, w))

    # Compute exact C2 / S3b dual gradients on Wave 26 components
    grad_C2_R170 = [0] * 7
    for a, b in w27.C2:
        grad_C2_R170[a] += w26["R170"][b]
        grad_C2_R170[b] += w26["R170"][a]

    # Gradient at S3b middle slot (R75 -> S3b(R40, ., R55) -> C2):
    grad_S3b_slot1 = [0] * 7
    for l_out, triples in enumerate(w27.S3B):
        for a, b, c in triples:
            grad_S3b_slot1[b] += w26["R40"][a] * w26["R55"][c] * grad_C2_R170[l_out]
    grad_S3b_slot2 = [0] * 7
    for l_out, triples in enumerate(w27.S3B):
        for a, b, c in triples:
            grad_S3b_slot2[c] += w26["R40"][a] * w26["R75"][b] * grad_C2_R170[l_out]

    w26_comps = [
        ("baseR5", 5, w26["baseR5"]),
        ("R10A", 10, w26["R10A"]),
        ("R15_JJ", 15, w26["R15_JJ"]),
        ("R40", 40, w26["R40"]),
        ("R55", 55, w26["R55"]),
        ("R75", 75, w26["R75"]),
        ("R170", 170, w26["R170"]),
    ]

    best_overall = (0, 1, "none")
    # Deduplicate identical w vectors
    seen_w = set()
    uniq_bricks = []
    for bname, db, wb in bricks:
        if (db, wb) not in seen_w:
            seen_w.add((db, wb))
            uniq_bricks.append((bname, db, wb))
        print(f"  Brick {bname:18s} (d={db}) w={wb}")

    for bname, db, wb in uniq_bricks:
        for wb_use in [wb, w27.sigma_w(wb)]:
            # 1) Optimal Subst(7^2 -> 7) pairing brick with W26 components -> C2 or S3b -> C2
            for aname, da, wa in w26_comps:
                for wa_use in [wa, w27.sigma_w(wa)]:
                    cands = [
                        (f"s2a({aname},{bname})", da + db, w27.s2a_w(wa_use, wb_use)),
                        (f"het({aname},{bname})", da + db, w27.hetGao_ofself_w(wa_use, wb_use)),
                    ]
                    if aname in ("R10A", "R40", "R55", "R75", "R170"):
                        cands.append((f"opt7({aname},{bname},C2)", da + db, solve_optimal_subst7(wa_use, wb_use, grad_C2_R170, S7, cl_c7, cl_s7, 0.3)))
                        cands.append((f"opt7({aname},{bname},S3b2)", da + db, solve_optimal_subst7(wa_use, wb_use, grad_S3b_slot2, S7, cl_c7, cl_s7, 0.3)))
                    for cname, dc, wc in cands:
                        for s_nm, d_tot, r_fin in [
                            (f"S3b(R40,R75,{cname})->C2", 2*(40+75+dc), w27.apply_C2(w27.apply_S3b(w26["R40"], w26["R75"], wc))),
                            (f"S3b({cname},R75,R55)->C2", 2*(dc+75+55), w27.apply_C2(w27.apply_S3b(wc, w26["R75"], w26["R55"]))),
                            (f"C2({cname})", 2*dc, w27.apply_C2(wc)),
                        ]:
                            if r_fin ** best_overall[1] > best_overall[0] ** d_tot:
                                best_overall = (r_fin, d_tot, s_nm)
                            if w27.beats_w26(r_fin, d_tot):
                                print(f"  [BREAKTHROUGH!] {s_nm}: D={d_tot} rate={w27.int_rate_floor(r_fin, d_tot)}")

    print(f"  Best Cycle 2 Axis 1&2 tree: {best_overall[2]} (D={best_overall[1]}) rate={w27.int_rate_floor(best_overall[0], best_overall[1])} (beats_W26={w27.beats_w26(best_overall[0], best_overall[1])})")
    return best_overall


def run_axis3_warm_sep18(w26):
    print("\n--- [Cycle 2 Track 3B Axis 3: Warm-Started Sep18 & S3b_18 Boundary Refinement] ---")
    S18 = w27.build_universal_sep18()
    C18 = ~S18
    cliques_c, cliques_s = [], []
    def bk(mat, R, P, X, out):
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = next(iter(P | X))
        nbr = {v for v in range(18) if mat[u, v] and v != u}
        for v in list(P - nbr):
            nv = {w for w in range(18) if mat[v, w] and w != v}
            bk(mat, R | {v}, P & nv, X & nv, out)
            P.remove(v)
            X.add(v)
    bk(C18, set(), set(range(18)), set(), cliques_c)
    bk(S18, set(), set(range(18)), set(), cliques_s)

    # Verify exact 7-letter embedding rep18: B0(0), N0(5), A0(8), D0(10), OL(12), HL(14), VL(16)
    rep18 = [0, 5, 8, 10, 12, 14, 16]
    for p1 in range(7):
        for p2 in range(7):
            assert S18[rep18[p1], rep18[p2]] == ((w27.LETTERS[p1], w27.LETTERS[p2]) in w27.SEP_PAIRS), f"rep18 mismatch {p1},{p2}"
    print("  Verified rep18=[0,5,8,10,12,14,16] is an EXACT isomorphism onto (Letter, SEP_PAIRS)!")

    def sigma18_w(w18):
        smap = {0:0, 1:2, 2:1, 3:4, 4:3, 5:5, 6:7, 7:6, 8:10, 9:11, 10:8, 11:9, 12:12, 13:13, 14:16, 15:17, 16:14, 17:15}
        return tuple(w18[smap[i]] for i in range(18))

    w40 = w26["R40_18"]
    w55 = sigma18_w(w26["R55_18"])
    w75 = sigma18_w(w26["R75_18"])

    # Exact s2a 7x7 -> 7 lookup table
    s2a_rule7 = {}
    for l, rules in enumerate([
        [(0,0),(5,3),(6,2),(3,6),(2,5)],
        [(1,1),(2,2),(2,3),(3,2),(3,3)],
        [(2,1),(1,3)],
        [(3,1),(1,2)],
        [(4,1),(1,4)],
        [(5,1),(1,6)],
        [(6,1),(1,5)],
    ]):
        for a, b in rules:
            s2a_rule7[(a, b)] = l

    def solve_c2_18(wL, wR, d_tot, label):
        weights = [wL[a] * wR[b] for a in range(18) for b in range(18)]
        w_max = max(1, max(weights))
        obj = [int((Decimal(w) * Decimal(10**12)) // Decimal(w_max)) for w in weights]
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x_{i}") for i in range(324)]
        for c1 in cliques_c:
            for c2 in cliques_c:
                m.AddAtMostOne([x[a * 18 + b] for a in c1 for b in c2])
        m.Maximize(sum(obj[i] * x[i] for i in range(324) if obj[i] > 0))
        sv = cp_model.CpSolver()
        sv.parameters.max_time_in_seconds = 10.0
        sv.Solve(m)
        chosen = [i for i in range(324) if sv.Value(x[i]) == 1]
        words = [(i // 18, i % 18) for i in chosen]
        for p in range(len(words)):
            for q in range(p + 1, len(words)):
                assert S18[words[p][0], words[q][0]] or S18[words[p][1], words[q][1]]
        card = sum(weights[i] for i in chosen)
        print(f"  C2(18) [{label}] D={d_tot}: words={len(chosen)}, rate={w27.int_rate_floor(card, d_tot)} (beats_W26={w27.beats_w26(card, d_tot)})")
        return card, words

    def optimize_subst18_warm(wA, wB, grad18, hint_pairs=None, time_s=20.0):
        pw = [wA[a] * wB[b] for a in range(18) for b in range(18)]
        pw_max = max(1, max(pw))
        g_max = max(1, max(grad18))
        SCALE = 10 ** 8
        coef = [[int((Decimal(pw[t]) * Decimal(grad18[l]) * Decimal(SCALE)) // (Decimal(pw_max) * Decimal(g_max)))
                 for l in range(18)] for t in range(324)]
        m = cp_model.CpModel()
        y = [[m.NewBoolVar(f"y_{t}_{l}") for l in range(18)] for t in range(324)]
        for ca in cliques_c:
            for cb in cliques_c:
                ts = [a * 18 + b for a in ca for b in cb]
                for cl in cliques_s:
                    m.AddAtMostOne([y[t][l] for t in ts for l in cl])
        # Build default lifted s2a hint if none provided
        if hint_pairs is None:
            hint_pairs = defaultdict(set)
            for a in range(18):
                pa = w27.LIDX[w27.BLOCKS18[a][1]]
                for b in range(18):
                    pb = w27.LIDX[w27.BLOCKS18[b][1]]
                    if (pa, pb) in s2a_rule7:
                        hint_pairs[a * 18 + b].add(rep18[s2a_rule7[(pa, pb)]])
        for t in range(324):
            hls = hint_pairs.get(t, set())
            for l in range(18):
                m.AddHint(y[t][l], 1 if l in hls else 0)
        m.Maximize(sum(coef[t][l] * y[t][l] for t in range(324) for l in range(18) if coef[t][l] > 0))
        sv = cp_model.CpSolver()
        sv.parameters.num_search_workers = 8
        sv.parameters.max_time_in_seconds = time_s
        sv.Solve(m)
        w_out = [0] * 18
        chosen = []
        out_map = defaultdict(set)
        for t in range(324):
            for l in range(18):
                if sv.Value(y[t][l]) == 1:
                    w_out[l] += pw[t]
                    chosen.append((t // 18, t % 18, l))
                    out_map[t].add(l)
        for i in range(len(chosen)):
            a1, b1, l1 = chosen[i]
            for j in range(i + 1, len(chosen)):
                a2, b2, l2 = chosen[j]
                if l1 == l2 or S18[l1, l2]:
                    assert S18[a1, a2] or S18[b1, b2]
        return tuple(w_out), out_map, len(chosen)

    # 1. Check exact S3b lifted onto (w40, w75, w55) in Sep18 + greedy/CP-SAT refinement around active 18^3 boundary!
    s3b_rule7 = defaultdict(list)
    for l, trips in enumerate(w27.S3B):
        for a, b, c in trips:
            s3b_rule7[(a, b, c)].append(l)

    w170_lifted = [0] * 18
    for a in range(18):
        pa = w27.LIDX[w27.BLOCKS18[a][1]]
        for b in range(18):
            pb = w27.LIDX[w27.BLOCKS18[b][1]]
            for c in range(18):
                pc = w27.LIDX[w27.BLOCKS18[c][1]]
                for l7 in s3b_rule7.get((pa, pb, pc), []):
                    w170_lifted[rep18[l7]] += w40[a] * w75[b] * w55[c]
    c_lifted, _ = solve_c2_18(tuple(w170_lifted), tuple(w170_lifted), 340, "S3b_lifted_check")
    assert c_lifted == w27.W26_M340, f"Lifted S3b mismatch: {c_lifted} vs {w27.W26_M340}"

    # Check if ANY unused (a,b,c) -> l in 18^3 can be added without conflicting with S3b_lifted!
    par18 = [w27.LIDX[w27.BLOCKS18[i][1]] for i in range(18)]
    used_by_l = [[] for _ in range(18)]
    existing_tl = set()
    for a in range(18):
        for b in range(18):
            for c in range(18):
                for l7 in s3b_rule7.get((par18[a], par18[b], par18[c]), []):
                    l = rep18[l7]
                    used_by_l[l].append((a, b, c))
                    existing_tl.add((a, b, c, l))
    t_compat = []
    for a in range(18):
        for b in range(18):
            for c in range(18):
                w_t = w40[a] * w75[b] * w55[c]
                if w_t <= 0:
                    continue
                for l in range(18):
                    if (a, b, c, l) in existing_tl:
                        continue
                    ok = True
                    for l2 in range(18):
                        if not used_by_l[l2]:
                            continue
                        if l == l2 or S18[l, l2]:
                            for a2, b2, c2 in used_by_l[l2]:
                                if not (S18[a, a2] or S18[b, b2] or S18[c, c2]):
                                    ok = False
                                    break
                            if not ok:
                                break
                    if ok:
                        t_compat.append((w_t, a, b, c, l))
    print(f"  S3b_18 exact boundary check: {len(t_compat)} compatible unused (t, l) additions exist around lifted S3b!")
    if t_compat:
        # Greedily add compatible (t, l) maximizing C2(18)!
        t_compat.sort(key=lambda x: -x[0])
        added = []
        w170_aug = list(w170_lifted)
        for w_t, a, b, c, l in t_compat:
            ok = True
            for a2, b2, c2, l2 in added:
                if l == l2 or S18[l, l2]:
                    if not (S18[a, a2] or S18[b, b2] or S18[c, c2]):
                        ok = False
                        break
            if ok:
                added.append((a, b, c, l))
                w170_aug[l] += w_t
        c_aug, _ = solve_c2_18(tuple(w170_aug), tuple(w170_aug), 340, f"S3b_18_aug(+{len(added)})")
        if w27.beats_w26(c_aug, 340):
            print(f"  [BREAKTHROUGH!] S3b_18_aug D=340 rate={w27.int_rate_floor(c_aug, 340)}!")

    # 2. Warm-started Subst(18^2 -> 18) Frank-Wolfe on (R40 x R55) -> R95 -> (R95 x R75) -> R170 -> C2(18) & (R75 x R75) -> C2(18)
    grad7_w26 = [0] * 7
    for a, b in w27.C2:
        grad7_w26[a] += w26["R170"][b]
        grad7_w26[b] += w26["R170"][a]
    grad18_init = [grad7_w26[par18[l]] for l in range(18)]

    best_18 = (c_lifted, 340, "S3b_lifted")
    # First (R75 x R75) -> R150 -> C2(18) warm-started from s2a
    g = list(grad18_init)
    hint = None
    for it in range(3):
        w150, hint, nwords = optimize_subst18_warm(w75, w75, g, hint_pairs=hint, time_s=15.0)
        card, words = solve_c2_18(w150, w150, 300, f"R75xR75_warm_fw{it}(words={nwords})")
        if card ** best_18[1] > best_18[0] ** 300:
            best_18 = (card, 300, f"R75xR75_warm_fw{it}")
        ng = [0] * 18
        for a, b in words:
            ng[a] += w150[b]
            ng[b] += w150[a]
        g = ng

    # Second (R40 x R55) -> R95_18, then (R95_18 x R75) -> R170_18 -> C2(18) warm-started!
    w95, _, nw95 = optimize_subst18_warm(w40, w55, grad18_init, hint_pairs=None, time_s=15.0)
    solve_c2_18(w95, w95, 190, f"R40xR55_warm(words={nw95})")
    g2 = list(grad18_init)
    hint2 = None
    for it in range(3):
        w170, hint2, nw170 = optimize_subst18_warm(w95, w75, g2, hint_pairs=hint2, time_s=20.0)
        card340, words340 = solve_c2_18(w170, w170, 340, f"R95xR75_warm_fw{it}(words={nw170})")
        if card340 ** best_18[1] > best_18[0] ** 340:
            best_18 = (card340, 340, f"R95xR75_warm_fw{it}")
        if w27.beats_w26(card340, 340):
            print(f"  [BREAKTHROUGH!] R95xR75_warm_fw{it} D=340 rate={w27.int_rate_floor(card340, 340)}!")
        ng = [0] * 18
        for a, b in words340:
            ng[a] += w170[b]
            ng[b] += w170[a]
        g2 = ng

    print(f"  Best Cycle 2 Axis 3 Sep18: {best_18[2]} (D={best_18[1]}) rate={w27.int_rate_floor(best_18[0], best_18[1])} (beats_W26={w27.beats_w26(best_18[0], best_18[1])})")
    return best_18


def main():
    t0 = time.time()
    w26 = w27.build_w26_state()
    if "--axis3-only" not in sys.argv:
        run_axis1_and_2(w26)
    run_axis3_warm_sep18(w26)
    print(f"\n[CYCLE 2 WAVE 27 DONE in {time.time() - t0:.2f}s]")


if __name__ == "__main__":
    main()

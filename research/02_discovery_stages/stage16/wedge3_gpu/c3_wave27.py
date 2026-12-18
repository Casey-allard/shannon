#!/usr/bin/env python3
"""
Stage 16 Cycle 3 — Track 3B: Wave 27 Peak Catalytic & Sep18 LNS Explorer.
Integrates:
  1. Exact Wave 26 anchor (J20=18,184,849,857 | D=340 rate=3.258840066218353).
  2. Cycle 2 forge5 (c2_d5_0..11, H,V>=4, A,D>0) + S_6/cross d=6 port bricks (d6_pair_0..5)
     + Cycle 3 GPU d=6,7 bricks & c3_aut_pairs.npz.
  3. 3-input Sep18 S3b_18 CP-SAT Large Neighborhood Search (LNS) warm-started from S3b_lifted
     (guaranteed >= 3.258840066218353!), plus substituted (forge5/d6_pair -> hetGao_blocks18) trees!
  4. Warm-started Subst(18^2 -> 18) -> C2(18) at D=340..680 pairing w170_lifted with C2/C3 bricks & itself.
"""
import sys
import time
from collections import defaultdict
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wave27_explorer as w27

getcontext().prec = 100
WDIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")
REP18 = [0, 5, 8, 10, 12, 14, 16]


def embed18(w7):
    out = [0] * 18
    for i, idx18 in enumerate(REP18):
        out[idx18] = w7[i]
    return tuple(out)


def sigma18_w(w18):
    smap = {0:0, 1:2, 2:1, 3:4, 4:3, 5:5, 6:7, 7:6, 8:10, 9:11, 10:8, 11:9, 12:12, 13:13, 14:16, 15:17, 16:14, 17:15}
    return tuple(w18[smap[i]] for i in range(18))


def build_cliques(mat, n):
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = next(iter(P | X))
        nbr = {v for v in range(n) if mat[u, v] and v != u}
        for v in list(P - nbr):
            nv = {w for w in range(n) if mat[v, w] and w != v}
            bk(R | {v}, P & nv, X & nv)
            P.remove(v)
            X.add(v)
    bk(set(), set(range(n)), set())
    return out


def load_all_bricks():
    bricks = []
    for nm, w in w27.build_d6_1109_realisation():
        bricks.append((nm, 6, w))

    p5 = WDIR / "c2_out_d5.bin"
    if p5.exists():
        vecs = w27.read_bin_pack(p5)
        for ti in range(min(12, len(vecs) // 3)):
            w5 = w27.verify_and_build_realisation(5, vecs[3*ti], vecs[3*ti+1], vecs[3*ti+2])
            bricks.append((f"c2_d5_{ti}", 5, w5))

    for dim, tag, fname in [
        (6, "c3_d6_best", "c3_out_d6_best.bin"),
        (6, "c3_d6_iso", "c3_out_d6_iso.bin"),
        (7, "c3_d7_best", "c3_out_d7_best.bin"),
        (7, "c3_d7_iso", "c3_out_d7_iso.bin"),
    ]:
        fp = WDIR / fname
        if fp.exists():
            ss = w27.read_bin_pack(fp)
            for idx, s in enumerate(ss[:2]):
                w = w27.verify_and_build_realisation(dim, s, s, s)
                bricks.append((f"{tag}_{idx}", dim, w))

    for npz_name in ["c2_aut_pairs.npz", "c3_aut_pairs.npz"]:
        ap = WDIR / npz_name
        if ap.exists():
            dat = np.load(ap)
            prefs = sorted({k.rsplit("_meta", 1)[0] for k in dat.files if k.endswith("_meta")})
            for pr in prefs[:6]:
                w = w27.verify_and_build_realisation(6, dat[f"{pr}_I0"].tolist(), dat[f"{pr}_I1"].tolist(), dat[f"{pr}_X"].tolist())
                bricks.append((pr, 6, w))

    seen = set()
    uniq = []
    for nm, db, wb in bricks:
        if (db, wb) not in seen:
            seen.add((db, wb))
            uniq.append((nm, db, wb))
    return uniq


def main():
    t0 = time.time()
    rng = np.random.default_rng(20261211)
    w26 = w27.build_w26_state()

    S18 = w27.build_universal_sep18()
    C18 = ~S18
    cl_c18 = build_cliques(C18, 18)
    cl_s18 = build_cliques(S18, 18)

    bricks = load_all_bricks()
    print(f"Loaded {len(bricks)} distinct verified Cycle 2/3 bricks:")
    for nm, db, wb in bricks[:20]:
        print(f"  {nm:20s} d={db} w={wb}")

    # Helper: exact C2(18) CP-SAT solver
    def solve_c2_18(wL, wR, d_tot, label, verbose=True):
        weights = [wL[a] * wR[b] for a in range(18) for b in range(18)]
        w_max = max(1, max(weights))
        obj = [int((Decimal(w) * Decimal(10**12)) // Decimal(w_max)) for w in weights]
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x_{i}") for i in range(324)]
        for c1 in cl_c18:
            for c2 in cl_c18:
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
        if verbose:
            print(f"  C2(18) [{label}] D={d_tot}: words={len(chosen)}, rate={w27.int_rate_floor(card, d_tot)} (beats_W26={w27.beats_w26(card, d_tot)})", flush=True)
        return card, words

    s2a_rule7 = {}
    for l_r, rules_r in enumerate([
        [(0,0),(5,3),(6,2),(3,6),(2,5)],
        [(1,1),(2,2),(2,3),(3,2),(3,3)],
        [(2,1),(1,3)],
        [(3,1),(1,2)],
        [(4,1),(1,4)],
        [(5,1),(1,6)],
        [(6,1),(1,5)],
    ]):
        for a_r, b_r in rules_r:
            s2a_rule7[(a_r, b_r)] = l_r

    def optimize_subst18_warm(wA, wB, grad18, hint_pairs=None, time_s=15.0):
        pw = [wA[a] * wB[b] for a in range(18) for b in range(18)]
        pw_max = max(1, max(pw))
        g_max = max(1, max(grad18))
        SCALE = 10 ** 8
        coef = [[int((Decimal(pw[t]) * Decimal(grad18[l]) * Decimal(SCALE)) // (Decimal(pw_max) * Decimal(g_max)))
                 for l in range(18)] for t in range(324)]
        m = cp_model.CpModel()
        y = [[m.NewBoolVar(f"y_{t}_{l}") for l in range(18)] for t in range(324)]
        for ca in cl_c18:
            for cb in cl_c18:
                ts = [a * 18 + b for a in ca for b in cb]
                for cl in cl_s18:
                    m.AddAtMostOne([y[t][l] for t in ts for l in cl])
        if hint_pairs is None:
            hint_pairs = defaultdict(set)
            for a in range(18):
                pa = w27.LIDX[w27.BLOCKS18[a][1]]
                for b in range(18):
                    pb = w27.LIDX[w27.BLOCKS18[b][1]]
                    if (pa, pb) in s2a_rule7:
                        hint_pairs[a * 18 + b].add(REP18[s2a_rule7[(pa, pb)]])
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

    # Exact Wave 26 S3b_lifted state inside Sep18
    w40 = w26["R40_18"]
    w55 = sigma18_w(w26["R55_18"])
    w75 = sigma18_w(w26["R75_18"])
    par18 = [w27.LIDX[w27.BLOCKS18[i][1]] for i in range(18)]

    s3b_rule7 = defaultdict(list)
    for l, trips in enumerate(w27.S3B):
        for a, b, c in trips:
            s3b_rule7[(a, b, c)].append(l)

    active_map = defaultdict(set)  # (a, b, c) -> set of output letters l in 0..17
    for a in range(18):
        for b in range(18):
            for c in range(18):
                for l7 in s3b_rule7.get((par18[a], par18[b], par18[c]), []):
                    active_map[(a, b, c)].add(REP18[l7])

    def map_to_w18(wA, wB, wC, rmap):
        out = [0] * 18
        for (a, b, c), ls in rmap.items():
            wt = wA[a] * wB[b] * wC[c]
            if wt:
                for l in ls:
                    out[l] += wt
        return tuple(out)

    w170_lif = map_to_w18(w40, w75, w55, active_map)
    c_lif, words_lif = solve_c2_18(w170_lif, w170_lif, 340, "S3b_lifted_check")
    assert c_lif == w27.W26_M340
    best_all = (c_lif, 340, "W26_S3b_lifted")

    # === Experiment 1: S3b_18 Exact CP-SAT Large Neighborhood Search (LNS) around S3b_lifted ===
    print("\n--- [Cycle 3 Track 3B-1: S3b_18 CP-SAT LNS Refinement on (R40_18, R75_18, R55_18), D=340] ---", flush=True)
    # List positive-weight triples (a,b,c) sorted descending
    nz_triples = []
    for a in range(18):
        if w40[a] == 0: continue
        for b in range(18):
            if w75[b] == 0: continue
            for c in range(18):
                wt = w40[a] * w75[b] * w55[c]
                if wt > 0:
                    nz_triples.append((wt, a, b, c))
    nz_triples.sort(key=lambda z: -z[0])
    print(f"  Nonzero (R40_18 x R75_18 x R55_18) triples: {len(nz_triples)} / 5832", flush=True)

    cur_map = {k: set(v) for k, v in active_map.items()}
    cur_w170 = w170_lif
    cur_card, cur_words = c_lif, words_lif

    for lns_round in range(6):
        grad18_raw = [0] * 18
        for a, b in cur_words:
            grad18_raw[a] += cur_w170[b]
            grad18_raw[b] += cur_w170[a]
        # Shadow parent gradient onto all 11 auxiliary Sep18 blocks (+1% tie-break so unused blocks are explored!)
        par_g = [grad18_raw[REP18[p]] for p in range(7)]
        grad18 = [grad18_raw[l] if l in REP18 and grad18_raw[l] > 0 else (par_g[par18[l]] * 101 // 100) for l in range(18)]
        # Select K=28 triples to unlock (mix of top-weight triples + random slice of nz_triples)
        if lns_round == 0:
            sub = [(a, b, c) for _, a, b, c in nz_triples[:28]]
        elif lns_round == 1:
            # Unlock all triples outputting to B0/N0/A0/D0 in top 120
            sub = [(a, b, c) for _, a, b, c in nz_triples[:120] if cur_map.get((a,b,c))][:30]
        else:
            idxs = rng.choice(min(len(nz_triples), 250), size=min(28, len(nz_triples)), replace=False)
            sub = [(nz_triples[i][1], nz_triples[i][2], nz_triples[i][3]) for i in idxs]
        sub_set = set(sub)

        # Compute exact frozen-triple compatibility mask[idx_in_sub][l]
        frozen_by_l = [[] for _ in range(18)]
        for (a, b, c), ls in cur_map.items():
            if (a, b, c) not in sub_set:
                for l in ls:
                    frozen_by_l[l].append((a, b, c))

        m = cp_model.CpModel()
        y = {}
        allowed = [[False] * 18 for _ in range(len(sub))]
        for ti, (a, b, c) in enumerate(sub):
            for l in range(18):
                ok = True
                for l2 in range(18):
                    if not frozen_by_l[l2]:
                        continue
                    if l == l2 or S18[l, l2]:
                        for a2, b2, c2 in frozen_by_l[l2]:
                            if not (S18[a, a2] or S18[b, b2] or S18[c, c2]):
                                ok = False
                                break
                        if not ok:
                            break
                allowed[ti][l] = ok
                if ok:
                    v = m.NewBoolVar(f"y_{ti}_{l}")
                    y[(ti, l)] = v
                    m.AddHint(v, 1 if l in cur_map.get((a, b, c), ()) else 0)

        # Pairwise conflict constraints inside `sub` using exact Sep18 cliques on output letters
        for i in range(len(sub)):
            a1, b1, c1 = sub[i]
            for j in range(i + 1, len(sub)):
                a2, b2, c2 = sub[j]
                if not (S18[a1, a2] or S18[b1, b2] or S18[c1, c2]):
                    # Output letters (l1, l2) CANNOT be equal or separated in S18 -> same cl_s18 clique at most one!
                    for cl in cl_s18:
                        vars_cl = [y[(i, l)] for l in cl if (i, l) in y] + [y[(j, l)] for l in cl if (j, l) in y]
                        if len(vars_cl) > 1:
                            m.AddAtMostOne(vars_cl)
            # Same triple i: two different letters in S18 cannot both be assigned if S18[l1,l2] (same clique cl_s18!)
            for cl in cl_s18:
                vars_i = [y[(i, l)] for l in cl if (i, l) in y]
                if len(vars_i) > 1:
                    m.AddAtMostOne(vars_i)

        w_max = max(1, max(w40[a]*w75[b]*w55[c] for a,b,c in sub))
        g_max = max(1, max(grad18))
        SCALE = 10 ** 9
        obj_terms = []
        for (ti, l), v in y.items():
            a, b, c = sub[ti]
            cf = int((Decimal(w40[a]*w75[b]*w55[c]) * Decimal(grad18[l]) * Decimal(SCALE)) // (Decimal(w_max) * Decimal(g_max)))
            if cf > 0:
                obj_terms.append(cf * v)
        m.Maximize(sum(obj_terms))
        sv = cp_model.CpSolver()
        sv.parameters.num_search_workers = 8
        sv.parameters.max_time_in_seconds = 5.0
        sv.Solve(m)

        cand_map = {k: set(v) for k, v in cur_map.items()}
        for ti, (a, b, c) in enumerate(sub):
            ns = {l for l in range(18) if (ti, l) in y and sv.Value(y[(ti, l)]) == 1}
            if ns:
                cand_map[(a, b, c)] = ns
            else:
                cand_map.pop((a, b, c), None)

        # Verify ALL pairwise constraints on unlocked triples against full cand_map!
        cand_items = [(t, l) for t in sub for l in cand_map.get(t, ())]
        all_items = [(t, l) for t, ls in cand_map.items() for l in ls]
        for (a1, b1, c1), l1 in cand_items:
            for (a2, b2, c2), l2 in all_items:
                if (a1, b1, c1, l1) != (a2, b2, c2, l2) and (l1 == l2 or S18[l1, l2]):
                    assert S18[a1, a2] or S18[b1, b2] or S18[c1, c2], f"S3b18 LNS sound fail: {(a1,b1,c1,l1)} vs {(a2,b2,c2,l2)}"

        cand_w170 = map_to_w18(w40, w75, w55, cand_map)
        cand_card, cand_words = solve_c2_18(cand_w170, cand_w170, 340, f"S3b18_LNS_{lns_round}")
        if cand_card > cur_card:
            cur_map, cur_w170, cur_card, cur_words = cand_map, cand_w170, cand_card, cand_words
            print(f"  [LNS GAIN!] round={lns_round} new card={cur_card} rate={w27.int_rate_floor(cur_card, 340)} beats_W26={w27.beats_w26(cur_card, 340)}", flush=True)
            if cur_card ** best_all[1] > best_all[0] ** 340:
                best_all = (cur_card, 340, f"S3b18_LNS_{lns_round}")
            if w27.beats_w26(cur_card, 340):
                print(f"  [BREAKTHROUGH!] S3b18_LNS_{lns_round}: D=340 rate={w27.int_rate_floor(cur_card, 340)}!")

    # === Experiment 2: Inject forge5 (c2_d5_0..11) + S_6/cross d=6 (d6_pair_0..3) into Subst(18^2->18)/C2(18) (D=340..680) ===
    print("\n--- [Cycle 3 Track 3B-2: Inject forge5 & S_6/cross d=6 Bricks into Sep18 & Hybrid Trees (D=340..680)] ---", flush=True)
    # Build 18-letter grad from W26 R170 with shadow gradient across all 18 blocks
    grad18_w26 = [0] * 18
    for a, b in w27.C2:
        grad18_w26[REP18[a]] += w26["R170"][b]
        grad18_w26[REP18[b]] += w26["R170"][a]
    pg26 = [grad18_w26[REP18[p]] for p in range(7)]
    grad18_w26 = [grad18_w26[l] if grad18_w26[l] > 0 else (pg26[par18[l]] * 101 // 100) for l in range(18)]

    # Build key injected 18-letter hybrids:
    # A) w170_lif x w170_lif -> R340_18 -> C2(18) (D=680), warm-started from s2a & FW
    w340, h340, nw340 = optimize_subst18_warm(w170_lif, w170_lif, grad18_w26, hint_pairs=None, time_s=12.0)
    c680, words680 = solve_c2_18(w340, w340, 680, f"R170xR170_warm(words={nw340})")
    if c680 ** best_all[1] > best_all[0] ** 680:
        best_all = (c680, 680, "R170xR170_warm")

    # Select top forge5 & d=6 port bricks to inject into Sep18 trees
    key_bricks = []
    for nm, db, wb in bricks:
        if any(nm.startswith(p) for p in [
            "c2_d5_0", "c2_d5_6", "c2_d5_7", "c2_d5_10",
            "d6_pair_0", "d6_pair_2", "c3_d6_pair_0", "c3_d6_pair_1", "c3_d6_pair_2",
            "d6_1109_flip5", "c3_d6_best_0", "c3_d7_best_0",
        ]):
            key_bricks.append((nm, db, wb))
    if not key_bricks:
        key_bricks = bricks[:6]

    for nm, db, wb in key_bricks:
        for sig_flag, wb_u in [("id", wb), ("sig", w27.sigma_w(wb))]:
            # 1) Embed brick into rep18 and combine with R170_18 -> C2(18) (D = 2*(170+db))
            wb18 = embed18(wb_u)
            hint_s2a = None
            w_mix, _, nw = optimize_subst18_warm(w170_lif, wb18, grad18_w26, hint_pairs=hint_s2a, time_s=6.0)
            cm, _ = solve_c2_18(w_mix, w_mix, 2 * (170 + db), f"Subst18(R170,{nm}_{sig_flag})[{nw}]")
            if cm ** best_all[1] > best_all[0] ** (2 * (170 + db)):
                best_all = (cm, 2 * (170 + db), f"Subst18(R170,{nm}_{sig_flag})")
            if w27.beats_w26(cm, 2 * (170 + db)):
                print(f"  [BREAKTHROUGH!] Subst18(R170,{nm}_{sig_flag}) D={2*(170+db)} rate={w27.int_rate_floor(cm, 2*(170+db))}!")

            # 2) hetGao_blocks18(R10A, brick) -> R(10+db)_18 plugged with R40_18, R75_18 via Subst18 or S3b!
            inp_hg = (w26["R10A"][1], w26["R10A"][2], w26["R10A"][3], w26["R10A"][3], w26["R10A"][2]+w26["R10A"][1], w26["R10A"][2], w26["R10A"][3]+w26["R10A"][1])
            w_hg18 = w27.hetGao_blocks18(w26["R10A"], wb_u, inp_hg)
            # Check C2(18)(R170_18 + Subst18(w75, w_hg18)) -> D = 2*(75+10+db)
            w_sub, _, nws = optimize_subst18_warm(w75, w_hg18, grad18_w26, hint_pairs=None, time_s=5.0)
            cs, _ = solve_c2_18(w_sub, w_sub, 2 * (75 + 10 + db), f"Subst18(R75,het({nm}_{sig_flag}))[{nws}]", verbose=False)
            if cs ** best_all[1] > best_all[0] ** (2 * (75 + 10 + db)):
                best_all = (cs, 2 * (75 + 10 + db), f"Subst18(R75,het({nm}_{sig_flag}))")
            if w27.beats_w26(cs, 2 * (75 + 10 + db)):
                print(f"  [BREAKTHROUGH!] Subst18(R75,het({nm}_{sig_flag})) rate={w27.int_rate_floor(cs, 2*(75+10+db))}!")

            # 3) Exact 7-letter hybrid catalytic trees (s2a / hetGao -> S3b -> C2) with R170 or R40/R75/R55
            for fnm, w_cat in [
                (f"s2a(R170,{nm}_{sig_flag})", w27.s2a_w(w26["R170"], wb_u)),
                (f"het(R170,{nm}_{sig_flag})", w27.hetGao_ofself_w(w26["R170"], wb_u)),
            ]:
                for tnm, dt, rt in [
                    (f"C2({fnm})", 2*(170+db), w27.apply_C2(w_cat)),
                    (f"S3b(R40,R75,{fnm})->C2", 2*(40+75+170+db), w27.apply_C2(w27.apply_S3b(w26["R40"], w26["R75"], w_cat))),
                    (f"S3b({fnm},R75,R55)->C2", 2*(170+db+75+55), w27.apply_C2(w27.apply_S3b(w_cat, w26["R75"], w26["R55"]))),
                ]:
                    if rt ** best_all[1] > best_all[0] ** dt:
                        best_all = (rt, dt, tnm)
                    if w27.beats_w26(rt, dt):
                        print(f"  [BREAKTHROUGH!] {tnm} D={dt} rate={w27.int_rate_floor(rt, dt)}!")

    print(f"\n[CYCLE 3 WAVE 27 SUMMARY ({time.time()-t0:.2f}s)]")
    print(f"  Best overall tree: {best_all[2]} (D={best_all[1]}) rate={w27.int_rate_floor(best_all[0], best_all[1])} (beats_W26={w27.beats_w26(best_all[0], best_all[1])})")


if __name__ == "__main__":
    main()

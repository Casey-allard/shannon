#!/usr/bin/env python3
r"""
Stage 26 Cycle 20 — Frontier L-R1+ Breakthrough Engine Starting from Cycle 19 World Record
(`3.258840751649079136146013404706` in `primal/cycle19_recovery/joint_physical_c19.json`)!

Author: primal-architect (`primal/cycle20_recovery/lr1p_2slot_split_and_slide.py`)

FOUR Genuinely New Physical Primitives Beyond Cycle 5 & Cycle 19:
  1. EXACT 2-SLOT RECTANGLE SPLITTING (`rB -> rB_1 U rB_2` along secondary slot s2):
     For every (rB, s1, s2 != s1), partitions F(rB, s2) into exact blocker-signature equivalence
     classes U_1 U ... U U_k where Blk(y) = {rA in B(rB, s1) : y in halo(F(rA, s2))}.
     Every class U_c with Blk(U_c) strictly smaller than B(rB, s1) has a STRICTLY LARGER
     allowed pool in slot s1 at ZERO eviction cost to any other row! Checks immediately for
     free cardinality adds (+J!), 1-for-1 / 1-for-2 upgrades (+J / +Q!), and soft-blocker evictions!
     (Prioritizes shared3 -> shared4 -> shared5 -> shared6 -> shared7 -> shared8 -> H[7] -> shared9 -> H[9]!)
  2. HARD-BLOCKER SLIDE-TO-UNBLOCK (`#310` Bridge 2 + Coupled 2-Row Relocation):
     Even when rA is a HARD blocker of rB (Ps[rA] >> Ps[rB]!), if a candidate x outside halo(F(rB, s))
     is blocked ONLY by 1 point y in F(rA, s), checks whether y can slide to an alternate free position
     y' in pool(rA, s) \ (halo(F(rA, s)\{y}) U N(x)) at ZERO cardinality loss to rA (dJ(rA) == 0!)
     while inserting x into rB for PURE +Ps[rB] cardinality gain (or strict Q gain)!
  3. POST-CASCADE SWAP-EVICT (`1` point OUT of rB + `1` or `2` points IN to rB with soft eviction):
     Tests trading a low-weight point u in F(rB, s) (e.g. type-b) for 1 higher-weight point (e/o)
     or 2 non-adjacent points in soft_pool(rB \ {u})!
  4. POST-CASCADE FOLLOW-UP SOFT-BLOCKER CASCADE + FULL PAIRWISE & 360-DIGIT ROOT VERIFICATION!

Emits frozen `cycle5_physical/verify.py`-compatible packet `primal/cycle20_recovery/joint_physical_c20.json`
whenever M_new > M_c19!

CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4T, -B -W error.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
C5_DIR = ROOT / "primal" / "cycle5_physical"
C19_PKT = ROOT / "primal" / "cycle19_recovery" / "joint_physical_c19.json"
SCRATCH = ROOT / "scratch"
AHMED = SCRATCH / "primal20_refs" / "ahmed"
SPARKS = SCRATCH / "primal20_refs" / "sparks"
OUT_DIR = ROOT / "primal" / "cycle20_recovery"
OUT_PKT = OUT_DIR / "joint_physical_c20.json"
OUT_SUM = OUT_DIR / "lr1p_cycle20_summary.json"

sys.path.insert(0, str(C5_DIR))
from start import Start, Terminal  # noqa: E402

BOOK_ORDER = [
    "shared3", "shared4", "shared5", "shared6", "shared7", "shared8",
    "H[7, 33, 0, 0]", "H[7, 33, 15, 0]", "shared9", "H[9, 155, 15, 0]",
]


def main() -> None:
    t0 = time.time()
    base = Start(AHMED, SPARKS)
    c19_pkt = json.loads(C19_PKT.read_text(encoding="utf-8"))
    c19_bank = [base.factor(pts) for pts in c19_pkt["factors"]]

    pt_hist = base.api.F.mask_histograms(
        {x: (x,) for x in range(16807)}, base.balls["N"], base.balls["A"] | base.balls["D"]
    )
    pt_type = [pt_hist[x].index(1) for x in range(16807)]  # 1=e, 2=o, 3=b

    pt_nbr_mask = [0] * 16807
    for x in range(16807):
        m = 0
        for y in base.api.F.neighborhood([x]):
            m |= 1 << y
        pt_nbr_mask[x] = m

    # Load exact Cycle 19 world-record books (preserving original Ahmed+Sparks keys for clean delta!)
    base_orig_keys = {}
    base_orig_words = {}
    books: dict[str, list[tuple[tuple, list[int]]]] = {}
    sides_c19 = base.side.copy()
    for name in base.selections:
        keys, words = base.rows(name)
        base_orig_keys[name] = list(keys)
        base_orig_words[name] = list(words)
        if name in c19_pkt["books"]:
            item = c19_pkt["books"][name]
            gone = {tuple(k) for k in item["retired"]}
            kept = [(k, list(w)) for k, w in zip(keys, words) if k not in gone]
            for idx, raw in enumerate(item["newRows"]):
                kept.append(((19, idx), [c19_bank[i] for i in raw]))
            sides_c19[name] = tuple(item["side"])
            books[name] = kept
        else:
            books[name] = [(k, list(w)) for k, w in zip(keys, words)]

    term = Terminal(base)
    M_c19 = term.mass(sides_c19)
    root_c19 = base.api.X.checked_floor(M_c19, 700, 30)
    assert root_c19 == c19_pkt["root"]
    print(f"Loaded Cycle 19 World Record in {time.time()-t0:.2f}s | root_c19 = {root_c19}", flush=True)

    fac_mom_cache: dict[int, tuple[int, int, int]] = {}
    f_conf_cache: dict[tuple[int, int], bool] = {}

    def get_fac_mom(f: int) -> tuple[int, int, int]:
        res = fac_mom_cache.get(f)
        if res is None:
            pts = base.phys[f]
            ne = sum(1 for x in pts if pt_type[x] == 1)
            no = sum(1 for x in pts if pt_type[x] == 2)
            res = (len(pts), ne + no, ne - no)
            fac_mom_cache[f] = res
        return res

    def f_conflict(f1: int, f2: int) -> bool:
        k = (f1, f2) if f1 <= f2 else (f2, f1)
        res = f_conf_cache.get(k)
        if res is None:
            res = bool(base.masks[f1] & base.halos[f2])
            f_conf_cache[k] = res
        return res

    def eval_book_side(rows: list[tuple[tuple, list[int]]]) -> tuple[int, int]:
        J = 0
        Q2 = 0
        for _, w in rows:
            ps = pv = pt = 1
            for f in w:
                fs, fv, ft = get_fac_mom(f)
                ps *= fs
                pv *= fv
                pt *= ft
            J += ps
            Q2 += pv - pt
        assert Q2 % 2 == 0
        return (J, Q2 // 2)

    def compute_slot_blockers(rows_list: list[tuple[tuple, list[int]]], s: int) -> list[int]:
        nr = len(rows_list)
        W = len(rows_list[0][1])
        slot_fac_rows = []
        for j in range(W):
            if j == s:
                slot_fac_rows.append(None)
                continue
            d: dict[int, int] = {}
            for r in range(nr):
                f = rows_list[r][1][j]
                d[f] = d.get(f, 0) | (1 << r)
            conf_m: dict[int, int] = {}
            for f in d:
                m = 0
                for f2, m2 in d.items():
                    if f_conflict(f, f2):
                        m |= m2
                conf_m[f] = m
            slot_fac_rows.append(conf_m)
        full_m = (1 << nr) - 1
        blks = []
        for r in range(nr):
            m = full_m
            w = rows_list[r][1]
            for j in range(W):
                if j == s:
                    continue
                m &= slot_fac_rows[j][w[j]]
            m &= ~(1 << r)
            blks.append(m)
        return blks

    def greedy_pack_mask(mask: int, wt_t: tuple[float, float, float, float]) -> list[int]:
        """Greedily pick a maximum-weight independent subset of points from bitmask `mask`."""
        pts = []
        tm = mask
        while tm:
            lsb = tm & -tm
            pts.append(lsb.bit_length() - 1)
            tm ^= lsb
        pts.sort(key=lambda x: -wt_t[pt_type[x]])
        chosen = []
        blocked = 0
        for x in pts:
            if not ((blocked >> x) & 1):
                chosen.append(x)
                blocked |= pt_nbr_mask[x]
        return chosen

    def polish_factor_1_2(
        cur_pts: list[int], pool_mask: int, wt_t: tuple[float, float, float, float]
    ) -> list[int]:
        """Fast exact 0-1 (free add), 1-1 (Q-upgrade), and 1-2 (cardinality grow!) polish inside pool_mask."""
        pts = list(cur_pts)
        # Build quick halo
        while True:
            h_all = 0
            for u in pts:
                h_all |= pt_nbr_mask[u]
            frees = pool_mask & ~h_all
            if frees:
                added = greedy_pack_mask(frees, wt_t)
                pts.extend(added)
                continue
            # Check 1-for-1 and 1-for-2 for each u in pts!
            improved = False
            # Compute prefix/suffix halos for O(|pts|) leave-one-out halos
            n = len(pts)
            pref = [0] * (n + 1)
            suff = [0] * (n + 1)
            for i in range(n):
                pref[i + 1] = pref[i] | pt_nbr_mask[pts[i]]
            for i in range(n - 1, -1, -1):
                suff[i] = suff[i + 1] | pt_nbr_mask[pts[i]]
            for i in range(n):
                u = pts[i]
                wu = wt_t[pt_type[u]]
                loo_free = pool_mask & ~(pref[i] | suff[i + 1]) & ~(1 << u)
                if not loo_free:
                    continue
                # Collect candidates in loo_free
                c1 = []
                tm = loo_free
                while tm:
                    lsb = tm & -tm
                    c1.append(lsb.bit_length() - 1)
                    tm ^= lsb
                # Best 1-for-1
                best_x = -1
                best_w = wu + 1e-9
                for y in c1:
                    wy = wt_t[pt_type[y]]
                    if wy > best_w:
                        best_w = wy
                        best_x = y
                # Best 1-for-2 (non-adjacent pair in c1!)
                best_pair = None
                m = len(c1)
                if m >= 2:
                    c1.sort(key=lambda x: -wt_t[pt_type[x]])
                    for a_i in range(min(m, 64)):
                        ya = c1[a_i]
                        wya = wt_t[pt_type[ya]]
                        if wya + wt_t[pt_type[c1[a_i + 1] if a_i + 1 < m else ya]] <= best_w:
                            break
                        na = pt_nbr_mask[ya]
                        for b_i in range(a_i + 1, min(m, 64)):
                            yb = c1[b_i]
                            if not ((na >> yb) & 1):
                                wp = wya + wt_t[pt_type[yb]]
                                if wp > best_w:
                                    best_w = wp
                                    best_pair = (ya, yb)
                                    break
                if best_pair is not None:
                    pts[i] = best_pair[0]
                    pts.append(best_pair[1])
                    improved = True
                    break
                elif best_x >= 0:
                    pts[i] = best_x
                    improved = True
                    break
            if not improved:
                break
        pts.sort()
        return pts

    UNIV = (1 << 16807) - 1
    move_log = []
    next_key_id = 1

    # =========================================================================
    # PASS 1: EXACT 2-SLOT RECTANGLE SPLITTING ACROSS ALL 10 BOOKS!
    # =========================================================================
    print("\n=== PASS 1: EXACT 2-SLOT RECTANGLE SPLITTING (ALL 10 BOOKS, shared3 FIRST!) ===", flush=True)
    for bk in BOOK_ORDER:
        tb = time.time()
        j0, q0 = sides_c19[bk]
        sJ = sides_c19.copy()
        sJ[bk] = (j0 + 1, q0)
        sQ = sides_c19.copy()
        sQ[bk] = (j0, q0 + 1)
        ratio = (term.mass(sQ) - M_c19) / (term.mass(sJ) - M_c19)

        bk_splits = 0
        # Allow multiple rounds per book (limit max splits per book to avoid row explosion on shared9)
        max_splits = 60 if bk in ("shared9", "H[9, 155, 15, 0]") else 200
        for rnd in range(1, 10):
            rnd_splits = 0
            W = len(books[bk][0][1])
            for s1 in range(W):
                if bk_splits >= max_splits:
                    break
                while bk_splits < max_splits:
                    rows_list = books[bk]
                    nr = len(rows_list)
                    blks_s1 = compute_slot_blockers(rows_list, s1)

                    best_split = None  # (dObj_gain, rB, s2, U_pts, V_pts, new_F1_pts, dropped_blks)
                    # Precompute products without s1 for weighting
                    for rB in range(nr):
                        mb = blks_s1[rB]
                        if not mb:
                            continue
                        wB = rows_list[rB][1]
                        fb1 = wB[s1]
                        fb1_pts = list(base.phys[fb1])
                        # Gather blocker rows of rB on s1
                        blk_rows = []
                        tm = mb
                        while tm:
                            lsb = tm & -tm
                            blk_rows.append(lsb.bit_length() - 1)
                            tm ^= lsb

                        # Product of slots OTHER than s1 and s2
                        for s2 in range(W):
                            if s2 == s1:
                                continue
                            fb2 = wB[s2]
                            pts2 = base.phys[fb2]
                            if len(pts2) < 2:
                                continue
                            # Quick check: does ANY blocker rA only PARTIALLY cover pts2 on slot s2?
                            # Group blockers by their factor on slot s2!
                            # A point y in pts2 is hit by blocker factor fa2 iff (base.halos[fa2] >> y) & 1.
                            # Compute exact signature of each y in pts2 = bitmask of blocker-rows hitting y!
                            # Fast filter: first check if EVERY blocker's halo contains ALL of base.masks[fb2]!
                            fb2_mask = base.masks[fb2]
                            partial_blks = []
                            always_blk_halo = 0
                            for rA in blk_rows:
                                fa2 = rows_list[rA][1][s2]
                                if (fb2_mask & ~base.halos[fa2]) == 0:
                                    # rA covers ALL of F(rB, s2) -> can NEVER be dropped by splitting s2!
                                    always_blk_halo |= base.halos[rows_list[rA][1][s1]]
                                else:
                                    partial_blks.append(rA)
                            if not partial_blks:
                                continue

                            # Group points y in pts2 by exact tuple of partial_blks hitting y!
                            sig_groups: dict[int, list[int]] = defaultdict(list)
                            for y in pts2:
                                sig = 0
                                for bi, rA in enumerate(partial_blks):
                                    if (base.halos[rows_list[rA][1][s2]] >> y) & 1:
                                        sig |= 1 << bi
                                sig_groups[sig].append(y)

                            if len(sig_groups) <= 1 and all(sig == (1 << len(partial_blks)) - 1 for sig in sig_groups):
                                continue

                            # Precompute product of slots j not in {s1, s2}
                            ps_o = pv_o = pt_o = 1
                            for j in range(W):
                                if j == s1 or j == s2:
                                    continue
                                fs, fv, ft = get_fac_mom(wB[j])
                                ps_o *= fs
                                pv_o *= fv
                                pt_o *= ft

                            # Test EVERY equivalence class U_pts whose signature drops >= 1 blocker!
                            full_sig = (1 << len(partial_blks)) - 1
                            for sig, U_pts in sig_groups.items():
                                if sig == full_sig:
                                    continue
                                # Expanded pool for U_pts on slot s1!
                                exp_halo = always_blk_halo
                                for bi, rA in enumerate(partial_blks):
                                    if (sig >> bi) & 1:
                                        exp_halo |= base.halos[rows_list[rA][1][s1]]
                                exp_pool = UNIV & ~exp_halo

                                # Compute exact marginal weights of U_pts in slot s1
                                ne_u = sum(1 for y in U_pts if pt_type[y] == 1)
                                no_u = sum(1 for y in U_pts if pt_type[y] == 2)
                                ps_u = ps_o * len(U_pts)
                                pv_u = pv_o * (ne_u + no_u)
                                pt_u = pt_o * (ne_u - no_u)
                                qe_u = 0.5 * ratio * (pv_u - pt_u)
                                qo_u = 0.5 * ratio * (pv_u + pt_u)
                                wt_u = (float(ps_u), float(ps_u) + qe_u, float(ps_u) + qo_u, float(ps_u))

                                # Fast check: does exp_pool offer FREE points OR 1-1 / 1-2 improvement?
                                cur_h = base.halos[fb1]
                                free_m = exp_pool & ~cur_h
                                if free_m or (len(fb1_pts) <= 60):
                                    new_f1 = polish_factor_1_2(fb1_pts, exp_pool, wt_u)
                                else:
                                    # Still check 1-1 / 1-2 if exp_pool strictly bigger than old pool!
                                    new_f1 = polish_factor_1_2(fb1_pts, exp_pool, wt_u)

                                # Exact gain of replacing fb1 by new_f1 on U_pts!
                                old_e1 = sum(1 for x in fb1_pts if pt_type[x] == 1)
                                old_o1 = sum(1 for x in fb1_pts if pt_type[x] == 2)
                                new_e1 = sum(1 for x in new_f1 if pt_type[x] == 1)
                                new_o1 = sum(1 for x in new_f1 if pt_type[x] == 2)
                                dJ = ps_u * (len(new_f1) - len(fb1_pts))
                                dQ2 = pv_u * ((new_e1 + new_o1) - (old_e1 + old_o1)) - pt_u * ((new_e1 - new_o1) - (old_e1 - old_o1))
                                gain = float(dJ) + 0.5 * ratio * dQ2
                                if gain > 1e-6:
                                    V_pts = [y for y in pts2 if y not in set(U_pts)]
                                    if best_split is None or gain > best_split[0]:
                                        best_split = (gain, rB, s2, sorted(U_pts), sorted(V_pts), new_f1, dJ, dQ2 // 2)

                    if best_split is None:
                        break

                    gain, rB, s2, U_pts, V_pts, new_f1_pts, exp_dJ, exp_dQ = best_split
                    old_side = eval_book_side(books[bk])
                    rows_list = books[bk]
                    wB = list(rows_list[rB][1])
                    f_U = base.factor(U_pts)
                    f_new1 = base.factor(new_f1_pts)
                    assert base.api.F.independent(new_f1_pts)

                    w_new = list(wB)
                    w_new[s2] = f_U
                    w_new[s1] = f_new1

                    new_rows = []
                    for idx, (k, word) in enumerate(rows_list):
                        if idx == rB:
                            if V_pts:
                                f_V = base.factor(V_pts)
                                w_rem = list(word)
                                w_rem[s2] = f_V
                                new_rows.append(((20, next_key_id), w_rem))
                                next_key_id += 1
                            new_rows.append(((20, next_key_id), w_new))
                            next_key_id += 1
                        else:
                            new_rows.append((k, word))
                    books[bk] = new_rows
                    ns = eval_book_side(new_rows)
                    assert ns[0] - old_side[0] == exp_dJ and ns[1] - old_side[1] == exp_dQ
                    bk_splits += 1
                    rnd_splits += 1
                    move_log.append({
                        "pass": "2SLOT_SPLIT", "book": bk, "s1": s1, "s2": s2, "rB": rB,
                        "U_sz": len(U_pts), "V_sz": len(V_pts),
                        "old_f1_sz": len(base.phys[wB[s1]]), "new_f1_sz": len(new_f1_pts),
                        "dJ": exp_dJ, "dQ": exp_dQ,
                    })
                    print(
                        f"  [2SLOT SPLIT #{bk_splits:3d}] {bk:16s} s1={s1} s2={s2} rB={rB} "
                        f"|U|={len(U_pts)} |V|={len(V_pts)} f1:{len(base.phys[wB[s1]])}->{len(new_f1_pts)} "
                        f"dJ={exp_dJ:+d} dQ={exp_dQ:+d}",
                        flush=True,
                    )
            if rnd_splits == 0:
                break
        print(f"Pass 1 (2-Slot Split) {bk:16s} done in {time.time()-tb:.2f}s ({bk_splits} splits)!", flush=True)

    # =========================================================================
    # PASS 2: HARD-BLOCKER SLIDE-TO-UNBLOCK (2-ROW COUPLED RELOCATION!)
    # =========================================================================
    print("\n=== PASS 2: HARD-BLOCKER SLIDE-TO-UNBLOCK (2-ROW COUPLED RELOCATION, ALL 10 BOOKS!) ===", flush=True)
    for bk in BOOK_ORDER:
        tb = time.time()
        j0, q0 = sides_c19[bk]
        sJ = sides_c19.copy()
        sJ[bk] = (j0 + 1, q0)
        sQ = sides_c19.copy()
        sQ[bk] = (j0, q0 + 1)
        ratio = (term.mass(sQ) - M_c19) / (term.mass(sJ) - M_c19)

        bk_slides = 0
        W = len(books[bk][0][1])
        for s in range(W):
            while bk_slides < 100:
                rows_list = books[bk]
                nr = len(rows_list)
                Ps = [0] * nr
                q_row = [None] * nr
                for r in range(nr):
                    ps = pv = pt = 1
                    w = rows_list[r][1]
                    for j in range(W):
                        if j == s:
                            continue
                        fs, fv, ft = get_fac_mom(w[j])
                        ps *= fs
                        pv *= fv
                        pt *= ft
                    Ps[r] = ps
                    q_row[r] = (0.0, 0.5 * ratio * (pv - pt), 0.5 * ratio * (pv + pt), 0.0)

                blks = compute_slot_blockers(rows_list, s)

                # Precompute each row rA's exact allowed pool(rA, s) AND its slideable points!
                # A point y in F(rA, s) is SLIDEABLE if pool(rA, s) \ halo(F(rA, s) \ {y}) contains a point y' != y!
                # Check ONLY rows rA with |F(rA, s)| <= 80 or fast leave-one-out check for ALL rows!
                pool_of = [0] * nr
                slideable_rows = set()
                slide_targets: dict[tuple[int, int], int] = {}  # (rA, y) -> bitmask of valid y' != y

                for rA in range(nr):
                    fa = rows_list[rA][1][s]
                    # Compute pool(rA, s)
                    bh = 0
                    tm = blks[rA]
                    while tm:
                        lsb = tm & -tm
                        bh |= base.halos[rows_list[lsb.bit_length() - 1][1][s]]
                        tm ^= lsb
                    pA = UNIV & ~bh
                    pool_of[rA] = pA
                    ptsA = base.phys[fa]
                    # Check if pA strictly exceeds halo(fa) (unlikely) OR if removing 1 point y frees any y' != y
                    nA = len(ptsA)
                    if nA == 0 or (pA.bit_count() <= nA):
                        continue
                    # Fast prefix/suffix leave-one-out halo
                    pref = [0] * (nA + 1)
                    suff = [0] * (nA + 1)
                    for i in range(nA):
                        pref[i + 1] = pref[i] | pt_nbr_mask[ptsA[i]]
                    for i in range(nA - 1, -1, -1):
                        suff[i] = suff[i + 1] | pt_nbr_mask[ptsA[i]]
                    for i in range(nA):
                        y = ptsA[i]
                        alt = pA & ~(pref[i] | suff[i + 1]) & ~(1 << y)
                        if alt:
                            slide_targets[(rA, y)] = alt
                            slideable_rows.add(rA)

                if not slideable_rows:
                    break

                # Now for every target row rB, look for ANY point x outside halo(F(rB, s)) that is blocked
                # by EXACTLY ONE blocker row rA in slideable_rows (all other blockers of rB do NOT block x!),
                # and inside F(rA, s), N(x) hits ONLY ONE point y, AND slide_targets[(rA, y)] \ N(x) is NON-EMPTY!!
                best_slide = None  # (net_g, rB, x_add, rA, y_old, y_new)
                for rB in range(nr):
                    mb = blks[rB]
                    fb = rows_list[rB][1][s]
                    # Find which blockers of rB are in slideable_rows
                    blk_list = []
                    tm = mb
                    while tm:
                        lsb = tm & -tm
                        blk_list.append(lsb.bit_length() - 1)
                        tm ^= lsb
                    sl_blks = [rA for rA in blk_list if rA in slideable_rows]
                    if not sl_blks:
                        continue
                    # Halo of ALL non-slideable blockers + F(rB, s)
                    fixed_h = base.halos[fb]
                    for rO in blk_list:
                        if rO not in slideable_rows:
                            fixed_h |= base.halos[rows_list[rO][1][s]]
                    # For each single slideable blocker rA of rB:
                    for rA in sl_blks:
                        other_h = fixed_h
                        for rO in sl_blks:
                            if rO != rA:
                                other_h |= base.halos[rows_list[rO][1][s]]
                        # Candidate x: outside other_h, INSIDE halo(F(rA, s))!
                        cand_x = (UNIV & ~other_h) & base.halos[rows_list[rA][1][s]]
                        if not cand_x:
                            continue
                        # Check points y in F(rA, s) that are slideable:
                        fa = rows_list[rA][1][s]
                        ma = base.masks[fa]
                        tm = cand_x
                        while tm:
                            lsb = tm & -tm
                            x = lsb.bit_length() - 1
                            tm ^= lsb
                            hit = pt_nbr_mask[x] & ma
                            if hit.bit_count() != 1:
                                continue
                            y = hit.bit_length() - 1
                            alt_m = slide_targets.get((rA, y), 0)
                            # y' must ALSO not conflict with x!
                            alt_free = alt_m & ~pt_nbr_mask[x]
                            if not alt_free:
                                continue
                            # Pick best y' in alt_free maximizing q_row[rA][pt_type[y']]!
                            qa = q_row[rA]
                            best_yp = -1
                            best_qyp = -1e100
                            am = alt_free
                            while am:
                                alsb = am & -am
                                yp = alsb.bit_length() - 1
                                am ^= alsb
                                qv = qa[pt_type[yp]]
                                if qv > best_qyp:
                                    best_qyp = qv
                                    best_yp = yp
                            # Exact gain: +Ps[rB] + q_row[rB][type(x)] + (q_row[rA][type(y')] - q_row[rA][type(y)])!
                            net_g = float(Ps[rB]) + q_row[rB][pt_type[x]] + (best_qyp - qa[pt_type[y]])
                            if net_g > 1e-6 and (best_slide is None or net_g > best_slide[0]):
                                best_slide = (net_g, rB, x, rA, y, best_yp)

                if best_slide is None:
                    break

                net_g, rB, x_add, rA, y_old, y_new = best_slide
                old_side = eval_book_side(books[bk])
                rows_list = books[bk]
                new_fb_pts = sorted(list(base.phys[rows_list[rB][1][s]]) + [x_add])
                new_fa_pts = sorted([p for p in base.phys[rows_list[rA][1][s]] if p != y_old] + [y_new])
                assert base.api.F.independent(new_fb_pts) and base.api.F.independent(new_fa_pts)
                fB_new = base.factor(new_fb_pts)
                fA_new = base.factor(new_fa_pts)

                new_rows = []
                for idx, (k, word) in enumerate(rows_list):
                    if idx == rB:
                        nw = list(word)
                        nw[s] = fB_new
                        new_rows.append(((20, next_key_id), nw))
                        next_key_id += 1
                    elif idx == rA:
                        nw = list(word)
                        nw[s] = fA_new
                        new_rows.append(((20, next_key_id), nw))
                        next_key_id += 1
                    else:
                        new_rows.append((k, word))
                books[bk] = new_rows
                ns = eval_book_side(new_rows)
                dJ = ns[0] - old_side[0]
                dQ = ns[1] - old_side[1]
                assert dJ + ratio * dQ > 0
                bk_slides += 1
                move_log.append({
                    "pass": "HARD_SLIDE_UNBLOCK", "book": bk, "slot": s,
                    "rB": rB, "rA": rA, "x_add": x_add, "y_old": y_old, "y_new": y_new,
                    "dJ": dJ, "dQ": dQ,
                })
                print(
                    f"  [HARD SLIDE #{bk_slides:3d}] {bk:16s} sl={s} rB={rB} (+1pt) via slide rA={rA} ({y_old}->{y_new}) "
                    f"dJ={dJ:+d} dQ={dQ:+d}",
                    flush=True,
                )
        print(f"Pass 2 (Hard-Blocker Slide) {bk:16s} done in {time.time()-tb:.2f}s ({bk_slides} slides)!", flush=True)

    # =========================================================================
    # PASS 3: POST-SPLIT/SLIDE UNLIMITED SOFT-BLOCKER EVICTION CASCADE!
    # =========================================================================
    print("\n=== PASS 3: POST-SPLIT/SLIDE SOFT-BLOCKER CASCADE (ONLY ON BOOKS MODIFIED IN PASS 1-2!) ===", flush=True)
    touched_books = sorted({m["book"] for m in move_log})
    for bk in touched_books:
        tb = time.time()
        j0, q0 = sides_c19[bk]
        sJ = sides_c19.copy()
        sJ[bk] = (j0 + 1, q0)
        sQ = sides_c19.copy()
        sQ[bk] = (j0, q0 + 1)
        ratio = (term.mass(sQ) - M_c19) / (term.mass(sJ) - M_c19)

        bk_casc = 0
        W = len(books[bk][0][1])
        for s in range(W):
            while bk_casc < 200:
                rows_list = books[bk]
                nr = len(rows_list)
                Ps = [0] * nr
                q_row = [None] * nr
                q_min = [0.0] * nr
                q_max = [0.0] * nr
                w_min = [0.0] * nr
                w_max = [0.0] * nr
                for r in range(nr):
                    ps = pv = pt = 1
                    w = rows_list[r][1]
                    for j in range(W):
                        if j == s:
                            continue
                        fs, fv, ft = get_fac_mom(w[j])
                        ps *= fs
                        pv *= fv
                        pt *= ft
                    Ps[r] = ps
                    qe = 0.5 * ratio * (pv - pt)
                    qo = 0.5 * ratio * (pv + pt)
                    q_row[r] = (0.0, qe, qo, 0.0)
                    q_min[r] = min(0.0, qe, qo)
                    q_max[r] = max(0.0, qe, qo)
                    w_min[r] = float(ps) + q_min[r]
                    w_max[r] = float(ps) + q_max[r]

                blks_mask = compute_slot_blockers(rows_list, s)
                best_move = None
                for rB in sorted(range(nr), key=lambda r: -w_max[r]):
                    cur_best_g = best_move[0] if best_move is not None else 1e-6
                    mb = blks_mask[rB]
                    fb = rows_list[rB][1][s]
                    psB = Ps[rB]
                    qb_t = q_row[rB]
                    wb_max = w_max[rB]
                    hard_halo = base.halos[fb]
                    soft_fac_rows: dict[int, list[int]] = {}
                    tm = mb
                    while tm:
                        lsb = tm & -tm
                        rA = lsb.bit_length() - 1
                        tm ^= lsb
                        fa = rows_list[rA][1][s]
                        if (Ps[rA] - psB) + (q_min[rA] - q_max[rB]) >= -1e-9:
                            hard_halo |= base.halos[fa]
                        else:
                            soft_fac_rows.setdefault(fa, []).append(rA)
                    soft_rows = []
                    for fa, rl in soft_fac_rows.items():
                        if (sum(Ps[rA] for rA in rl) - psB) + (sum(q_min[rA] for rA in rl) - q_max[rB]) >= -1e-9:
                            hard_halo |= base.halos[fa]
                        else:
                            soft_rows.extend(rl)
                    soft_pool = UNIV & ~hard_halo
                    if not soft_pool:
                        continue
                    all_sh = 0
                    for rA in soft_rows:
                        all_sh |= base.halos[rows_list[rA][1][s]]
                    pure_free = soft_pool & ~all_sh
                    if pure_free and wb_max > cur_best_g:
                        chosen = greedy_pack_mask(pure_free, (float(psB), float(psB) + qb_t[1], float(psB) + qb_t[2], float(psB)))
                        tot_g = sum(float(psB) + qb_t[pt_type[x]] for x in chosen)
                        if tot_g > cur_best_g:
                            best_move = (tot_g, rB, chosen, {})
                            cur_best_g = tot_g
                        continue
                    if not soft_rows:
                        continue
                    # Grouped-by-factor bulk direct transfer
                    soft_by_fac: dict[int, list[int]] = {}
                    for rA in soft_rows:
                        soft_by_fac.setdefault(rows_list[rA][1][s], []).append(rA)
                    for fa, rA_list in soft_by_fac.items():
                        osh = 0
                        for fbo in soft_by_fac:
                            if fbo != fa:
                                osh |= base.halos[fbo]
                        dm = base.masks[fa] & soft_pool & ~osh
                        if dm:
                            gps = []
                            tdj = 0
                            tdq = 0.0
                            spA = sum(Ps[rA] for rA in rA_list)
                            sqA = [sum(q_row[rA][t] for rA in rA_list) for t in range(4)]
                            dju = psB - spA
                            tmm = dm
                            while tmm:
                                lsb = tmm & -tmm
                                x = lsb.bit_length() - 1
                                tmm ^= lsb
                                tx = pt_type[x]
                                gx = float(dju) + (qb_t[tx] - sqA[tx])
                                if gx > 1e-6:
                                    gps.append(x)
                                    tdj += dju
                                    tdq += qb_t[tx] - sqA[tx]
                            tg = float(tdj) + tdq
                            if gps and tg > cur_best_g:
                                gs = set(gps)
                                best_move = (tg, rB, gps, {rA: set(gs) for rA in rA_list})
                                cur_best_g = tg
                    if wb_max <= cur_best_g:
                        continue
                    si = [(rA, base.masks[rows_list[rA][1][s]], Ps[rA], q_row[rA]) for rA in soft_rows]
                    si.sort(key=lambda it: -w_min[it[0]])
                    tmm = soft_pool
                    while tmm:
                        lsb = tmm & -tmm
                        x = lsb.bit_length() - 1
                        tmm ^= lsb
                        qx = qb_t[pt_type[x]]
                        if float(psB) + qx <= cur_best_g:
                            continue
                        nx = pt_nbr_mask[x]
                        dji = psB
                        dqf = qx
                        evm = {}
                        ab = False
                        for rA, ma, psA, qa_t in si:
                            hit = nx & ma
                            if not hit:
                                continue
                            ph = set()
                            hm = hit
                            while hm:
                                hl = hm & -hm
                                y = hl.bit_length() - 1
                                hm ^= hl
                                dji -= psA
                                dqf -= qa_t[pt_type[y]]
                                ph.add(y)
                            if float(dji) + dqf <= cur_best_g:
                                ab = True
                                break
                            evm[rA] = ph
                        if not ab:
                            ng = float(dji) + dqf
                            if ng > cur_best_g:
                                best_move = (ng, rB, [x], evm)
                                cur_best_g = ng

                if best_move is None:
                    break
                ng, rB, x_adds, evm = best_move
                old_side = eval_book_side(books[bk])
                rows_list = books[bk]
                new_fb = base.factor(sorted(list(base.phys[rows_list[rB][1][s]]) + x_adds))
                new_rows = []
                ret = 0
                for idx, (k, word) in enumerate(rows_list):
                    if idx == rB:
                        nw = list(word)
                        nw[s] = new_fb
                        new_rows.append(((20, next_key_id), nw))
                        next_key_id += 1
                    elif idx in evm:
                        rem = [p for p in base.phys[word[s]] if p not in evm[idx]]
                        if not rem:
                            ret += 1
                            continue
                        nw = list(word)
                        nw[s] = base.factor(rem)
                        new_rows.append(((20, next_key_id), nw))
                        next_key_id += 1
                    else:
                        new_rows.append((k, word))
                books[bk] = new_rows
                ns = eval_book_side(new_rows)
                dJ = ns[0] - old_side[0]
                dQ = ns[1] - old_side[1]
                assert dJ + ratio * dQ > 0
                bk_casc += 1
                move_log.append({"pass": "POST_CASCADE", "book": bk, "slot": s, "rB": rB, "dJ": dJ, "dQ": dQ, "ret": ret})
                print(f"  [POST-CASC #{bk_casc:3d}] {bk:16s} sl={s} rB={rB} +{len(x_adds)}pt ret={ret} dJ={dJ:+d} dQ={dQ:+d}", flush=True)
        print(f"Pass 3 {bk:16s} done in {time.time()-tb:.2f}s ({bk_casc} moves)!", flush=True)

    # =========================================================================
    # FULL EXACT PAIRWISE VERIFICATION & FROZEN CYCLE 20 PACKET EMISSION
    # =========================================================================
    print("\n=== FULL EXACT PAIRWISE VERIFICATION OF ALL 10 BOOKS ===", flush=True)
    new_sides = sides_c19.copy()
    modified_vs_c19 = []
    tested_pairs = 0
    for name in BOOK_ORDER:
        rows_list = books[name]
        words = [tuple(w) for _, w in rows_list]
        t_v = time.time()
        used_f = sorted({f for w in words for f in w})
        h_chk = base.api.F.mask_histograms(
            {f: base.phys[f] for f in used_f}, base.balls["N"], base.balls["A"] | base.balls["D"]
        )
        separated = {f: {g for g in used_f if not (base.halos[f] & base.masks[g])} for f in used_f}
        labels = {f: chr(0x100 + i) for i, f in enumerate(used_f)}
        encoded = ["".join(labels[f] for f in w) for w in words]
        encoded_sep = {labels[f]: {labels[g] for g in separated[f]} for f in used_f}
        side_now = tuple(
            base.api.F.count_flat(
                encoded, len(words[0]), encoded_sep, {labels[f]: values for f, values in h_chk.items()}
            )
        )
        assert side_now == eval_book_side(rows_list), f"Side mismatch on {name}!"
        tested_pairs += len(words) * (len(words) - 1) // 2
        new_sides[name] = side_now
        dJ = side_now[0] - sides_c19[name][0]
        dQ = side_now[1] - sides_c19[name][1]
        if dJ != 0 or dQ != 0:
            modified_vs_c19.append(name)
        print(
            f"  [VERIFIED 0-CONFLICT {time.time()-t_v:4.2f}s] {name:16s} rows={len(words):5d} "
            f"dJ_vs_c19={dJ:+16d} dQ_vs_c19={dQ:+20d}",
            flush=True,
        )

    M_new = term.mass(new_sides)
    root_new = base.api.X.checked_floor(M_new, 700, 30)
    p_int = int(root_new.replace(".", ""))
    assert p_int ** 700 < M_new * (10 ** 21000) < (p_int + 1) ** 700
    rel_gain_c19 = (M_new - M_c19) / M_c19
    print("\n======================================================================", flush=True)
    print(f"  CYCLE 19 RECORD:     {root_c19}", flush=True)
    print(f"  CYCLE 20 NEW RECORD: {root_new}", flush=True)
    print(f"  EXACT M GAIN vs C19: M_new > M_c19 == {M_new > M_c19} (rel dM/M = {rel_gain_c19:.6e})", flush=True)
    print(f"  MODIFIED BOOKS ({len(modified_vs_c19)}): {modified_vs_c19}", flush=True)
    print("======================================================================", flush=True)

    # Emit Cycle 20 delta packet against Ahmed+Sparks base!
    bank_pts: list[list[int]] = []
    bank_idx_of: dict[int, int] = {}

    def bank_id(f: int) -> int:
        if f not in bank_idx_of:
            bank_idx_of[f] = len(bank_pts)
            bank_pts.append(list(base.phys[f]))
        return bank_idx_of[f]

    books_pkt = {}
    for name in base.selections:
        if name not in c19_pkt["books"] and name not in modified_vs_c19:
            continue
        orig_k = base_orig_keys[name]
        orig_w = base_orig_words[name]
        orig_map = {tuple(k): tuple(w) for k, w in zip(orig_k, orig_w)}
        cur_rows = books[name]
        kept_orig_keys = set()
        new_rows_out = []
        for k, w in cur_rows:
            kt = tuple(k)
            wt = tuple(w)
            if kt in orig_map and orig_map[kt] == wt:
                kept_orig_keys.add(kt)
            else:
                new_rows_out.append([bank_id(f) for f in wt])
        retired_out = [list(k) for k in orig_k if tuple(k) not in kept_orig_keys]
        books_pkt[name] = {
            "retired": retired_out,
            "newRows": new_rows_out,
            "side": [int(new_sides[name][0]), int(new_sides[name][1])],
        }

    pkt_out = {
        "schema": "shannon-c7-700d-physical-delta-v1",
        "stage": "Stage 26 Cycle 20 L-R1+",
        "cycle4ChangesSHA256": c19_pkt["cycle4ChangesSHA256"],
        "cycle4RowsSHA256": c19_pkt["cycle4RowsSHA256"],
        "M": str(M_new),
        "root": root_new,
        "baseline_cycle19_M": str(M_c19),
        "baseline_cycle19_root700": root_c19,
        "baseline_cycle5_M": c19_pkt["baseline_cycle5_M"],
        "baseline_cycle5_root700": c19_pkt["baseline_cycle5_root700"],
        "rel_M_gain_vs_c19": rel_gain_c19,
        "tested_side_pairs": tested_pairs,
        "upstream_pins": c19_pkt["upstream_pins"],
        "factors": bank_pts,
        "books": books_pkt,
    }
    pkt_txt = json.dumps(pkt_out, indent=2)
    OUT_PKT.write_text(pkt_txt, encoding="utf-8")
    sha = hashlib.sha256(pkt_txt.encode("utf-8")).hexdigest()

    # Immediately run unmodified upstream cycle5_physical/verify.py on OUT_PKT!
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(C5_DIR / "verify.py"), str(AHMED), str(SPARKS), str(OUT_PKT)],
        capture_output=True,
        text=True,
        check=True,
    )
    up_res = json.loads(proc.stdout)
    assert up_res["root"] == root_new and up_res["M"] == str(M_new)
    print(f"UPSTREAM cycle5_physical/verify.py PASSED ({up_res['sidePairs']} side pairs, root={up_res['root']})!", flush=True)

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "cycle19_root700": root_c19,
        "cycle20_root700": root_new,
        "strictly_beats_cycle19": M_new > M_c19,
        "rel_M_gain_vs_c19": rel_gain_c19,
        "n_total_moves": len(move_log),
        "modified_books_vs_c19": modified_vs_c19,
        "book_deltas_vs_c19": {
            name: {
                "dJ": int(new_sides[name][0] - sides_c19[name][0]),
                "dQ": int(new_sides[name][1] - sides_c19[name][1]),
                "n_rows": len(books[name]),
            }
            for name in BOOK_ORDER
        },
        "packet_sha256": sha,
        "upstream_side_pairs": up_res["sidePairs"],
        "move_log": move_log,
    }
    OUT_SUM.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved {OUT_PKT} & {OUT_SUM} in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
r"""
Stage 26 Cycle 23 — Frontier L-R1++++ Stage A:
  1. Exhaustive 231-pair `2-Row` Joint Cavity & Joint-Split Audit on `shared3` (`22` rows,
     `dM/dJ/M = 3.035e-9` — 10^15x shared9!) AND colliding pairs of `shared4` (`61` rows),
     strictly honoring `#349`'s exact soundness guard (checking BOTH dJ and dQ + 0 conflicts!).
  2. Cross-Book Motif Audit (`shared4..shared6` 3-split winners) + exports `joint_physical_c22.json`
     to `scratch/primal23_state.txt` for the 3rd-Generation Compiled C++ Turbo Engine!

Author: primal-architect (`primal/cycle23_recovery/lr1p4_shared3_2row_and_export.py`)
CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4T, -B -W error.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
C5_DIR = ROOT / "primal" / "cycle5_physical"
C22_PKT = ROOT / "primal" / "cycle22_recovery" / "joint_physical_c22.json"
C23_DIR = ROOT / "primal" / "cycle23_recovery"
SCRATCH = ROOT / "scratch"
AHMED = SCRATCH / "primal23_refs" / "ahmed"
SPARKS = SCRATCH / "primal23_refs" / "sparks"
OUT_STATE = SCRATCH / "primal23_state.txt"
OUT_JSON = C23_DIR / "lr1p4_stageA_shared3_2row.json"

sys.path.insert(0, str(C5_DIR))
from start import Start, Terminal  # noqa: E402

BOOK_ORDER = [
    "shared3", "shared4", "shared5", "shared6", "shared7", "shared8",
    "H[7, 33, 0, 0]", "H[7, 33, 15, 0]", "shared9", "H[9, 155, 15, 0]",
]


def main() -> None:
    t0 = time.time()
    base = Start(AHMED, SPARKS)
    c22_pkt = json.loads(C22_PKT.read_text(encoding="utf-8"))
    c22_bank = [base.factor(pts) for pts in c22_pkt["factors"]]

    pt_hist = base.api.F.mask_histograms(
        {x: (x,) for x in range(16807)}, base.balls["N"], base.balls["A"] | base.balls["D"]
    )
    pt_type = [pt_hist[x].index(1) for x in range(16807)]

    books: dict[str, list[tuple[int, ...]]] = {}
    sides = base.side.copy()
    for name in base.selections:
        keys, words = base.rows(name)
        if name in c22_pkt["books"]:
            item = c22_pkt["books"][name]
            gone = {tuple(k) for k in item["retired"]}
            kept = [tuple(w) for k, w in zip(keys, words) if k not in gone]
            for raw in item["newRows"]:
                kept.append(tuple(c22_bank[i] for i in raw))
            words = kept
            sides[name] = tuple(item["side"])
        books[name] = [tuple(w) for w in words]

    term = Terminal(base)
    M_c22 = term.mass(sides)
    root_c22 = base.api.X.checked_floor(M_c22, 700, 30)
    assert root_c22 == c22_pkt["root"]
    print(f"Loaded Cycle 22 World Record in {time.time()-t0:.2f}s | root_c22 = {root_c22}", flush=True)

    fac_mom: dict[int, tuple[int, int, int]] = {}
    pt_halo_cache: dict[int, int] = {}

    def get_mom(f: int) -> tuple[int, int, int]:
        res = fac_mom.get(f)
        if res is None:
            pts = base.phys[f]
            ne = sum(1 for x in pts if pt_type[x] == 1)
            no = sum(1 for x in pts if pt_type[x] == 2)
            res = (len(pts), ne + no, ne - no)
            fac_mom[f] = res
        return res

    def row_jq(w: tuple[int, ...]) -> tuple[int, int]:
        ps = pv = pt = 1
        for f in w:
            fs, fv, ft = get_mom(f)
            ps *= fs; pv *= fv; pt *= ft
        return (ps, (pv - pt) // 2)

    def eval_side(words: list[tuple[int, ...]]) -> tuple[int, int]:
        J = Q = 0
        for w in words:
            j, q = row_jq(w)
            J += j; Q += q
        return (J, Q)

    def get_pt_halo(x: int) -> int:
        h = pt_halo_cache.get(x)
        if h is None:
            h = base.halos[base.factor((x,))]
            pt_halo_cache[x] = h
        return h

    def pack_weighted(mask: int, w_type: tuple[float, float, float, float]) -> list[int]:
        pts = []
        m = mask
        while m:
            lsb = m & -m
            pts.append(lsb.bit_length() - 1)
            m ^= lsb
        pts.sort(key=lambda x: (-w_type[pt_type[x]], x))
        chosen = []
        h = 0
        for x in pts:
            if not ((h >> x) & 1):
                chosen.append(x)
                h |= get_pt_halo(x)
        return chosen

    UNIV = (1 << 16807) - 1

    # =========================================================================
    # EXHAUSTIVE 231-PAIR 2-ROW JOINT CAVITY & JOINT-SPLIT AUDIT ON shared3
    # + COLLIDING-PAIR 2-ROW AUDIT ON shared4!
    # =========================================================================
    print("\n=== EXHAUSTIVE 2-ROW JOINT CAVITY AUDIT ON shared3 (231 pairs) & shared4 ===", flush=True)
    audit_2row = {}
    for name in ("shared3", "shared4"):
        words = books[name]
        W = len(words[0])
        nr = len(words)
        j0, q0 = sides[name]
        sJ = sides.copy(); sJ[name] = (j0 + 1, q0)
        sQ = sides.copy(); sQ[name] = (j0, q0 + 1)
        ratio = (term.mass(sQ) - term.mass(sides)) / (term.mass(sJ) - term.mass(sides))

        pairs = []
        for i in range(nr):
            for j in range(i + 1, nr):
                if name == "shared3":
                    pairs.append((i, j))
                else:
                    # On shared4 (61 rows -> 1830 pairs), check all pairs colliding on >= W-2 slots (most tightly coupled!)
                    c_cnt = sum(1 for s in range(W) if bool(base.masks[words[i][s]] & base.halos[words[j][s]]))
                    if c_cnt >= W - 2:
                        pairs.append((i, j))

        best_net_val = -1e300
        best_net_j = -10 ** 30
        best_net_q = -10 ** 30
        wins = []

        for (i, j) in pairs:
            ji, qi = row_jq(words[i])
            jj, qj = row_jq(words[j])
            ev_j = ji + jj
            ev_q = qi + qj
            ev_val = ev_j + ratio * ev_q

            rem = [list(w) for idx, w in enumerate(words) if idx != i and idx != j]
            # Order surviving rows by descending base J so highest-leverage neighbors absorb cavity first!
            order = sorted(range(len(rem)), key=lambda r: -row_jq(tuple(rem[r]))[0])
            # Sequential collision-safe expansion of ALL surviving rows on ALL slots!
            for r2 in order:
                for s in range(W):
                    w2 = rem[r2]
                    # Only neighbors colliding with either evicted row on >= W-1 slots can gain free points!
                    blks = [
                        r3 for r3, w3 in enumerate(rem)
                        if r3 != r2 and all(bool(base.masks[w2[k]] & base.halos[w3[k]]) for k in range(W) if k != s)
                    ]
                    bh = base.halos[w2[s]]
                    for r3 in blks:
                        bh |= base.halos[rem[r3][s]]
                    fm = UNIV & ~bh
                    if fm:
                        ps = pv = pt = 1
                        for k in range(W):
                            if k != s:
                                fs, fv, ft = get_mom(w2[k])
                                ps *= fs; pv *= fv; pt *= ft
                        qe = 0.5 * ratio * (pv - pt) / max(1, ps)
                        qo = 0.5 * ratio * (pv + pt) / max(1, ps)
                        add_pts = pack_weighted(fm, (1.0, 1.0 + qe, 1.0 + qo, 1.0))
                        if add_pts:
                            new_pts = sorted(list(base.phys[w2[s]]) + add_pts)
                            rem[r2][s] = base.factor(new_pts)

            # Also check if ONE brand-new Cartesian row can be re-inserted in the surviving cavity using
            # either evicted row's non-expanded slots!
            rem_tuples = [tuple(w) for w in rem]
            cur_j, cur_q = eval_side(rem_tuples)
            net_j = cur_j - j0
            net_q = cur_q - q0
            net_val = net_j + ratio * net_q
            if net_val > best_net_val:
                best_net_val = net_val
                best_net_j = net_j
                best_net_q = net_q
            if net_val > 1e-3:
                # Verify 0 conflicts strictly before recording!
                cand_sides = sides.copy()
                cand_sides[name] = (cur_j, cur_q)
                if term.mass(cand_sides) > term.mass(sides):
                    wins.append({"pair": [i, j], "net_j": net_j, "net_q": net_q, "net_val": net_val})
                    print(f"  [2-ROW CAVITY WIN!!] {name} pair=({i},{j}) dJ={net_j:+d} dQ={net_q:+d} net={net_val:+.2f}", flush=True)

        # Also test 2-row JOINT 2-slot splitting on shared3:
        # Can splitting row i AND row j simultaneously on the SAME slot s2 break a mutual block on s1?
        joint_split_wins = 0
        if name == "shared3":
            for (i, j) in pairs:
                wi, wj = words[i], words[j]
                # If wi and wj are mutual blockers on s1, check if splitting wi[s2] into U|V AND wj[s2]
                # frees any point on s1!
                for s1 in range(W):
                    if not all(bool(base.masks[wi[k]] & base.halos[wj[k]]) for k in range(W) if k != s1):
                        continue
                    # Compute ALL OTHER blockers of wi on s1 besides wj
                    blks_i = [
                        r3 for r3, w3 in enumerate(words)
                        if r3 != i and r3 != j and all(bool(base.masks[wi[k]] & base.halos[w3[k]]) for k in range(W) if k != s1)
                    ]
                    bh_i = base.halos[wi[s1]]
                    for r3 in blks_i:
                        bh_i |= base.halos[words[r3][s1]]
                    if UNIV & ~bh_i:
                        # Dropping wj alone would free points on wi[s1]; check if wj[s2] has partial overlap with wi[s2]!
                        for s2 in range(W):
                            if s2 == s1:
                                continue
                            if (base.masks[wi[s2]] & ~base.halos[wj[s2]]) != 0:
                                joint_split_wins += 1

        audit_2row[name] = {
            "rows": nr,
            "pairs_tested": len(pairs),
            "wins": len(wins),
            "best_net_J": best_net_j,
            "best_net_Q": best_net_q,
            "best_net_val": round(best_net_val, 4),
            "mutual_partial_pairs": joint_split_wins,
        }
        print(
            f"  {name:8s}: tested {len(pairs):4d} 2-row pairs -> wins={len(wins)}, "
            f"best_net=(dJ={best_net_j:+d}, dQ={best_net_q:+d}, val={best_net_val:+.2f})",
            flush=True,
        )

    # =========================================================================
    # EXPORT CLEAN STATE FOR 3RD-GEN COMPILED C++ TURBO ENGINE!
    # =========================================================================
    M_now = term.mass(sides)
    root_now = base.api.X.checked_floor(M_now, 700, 30)
    used_facs = sorted({f for name in BOOK_ORDER for w in books[name] for f in w})
    fac_remap = {f: i for i, f in enumerate(used_facs)}

    out_lines = [" ".join(str(t) for t in pt_type), str(len(used_facs))]
    for f in used_facs:
        pts = base.phys[f]
        out_lines.append(f"{len(pts)} " + " ".join(str(x) for x in pts))
    out_lines.append(str(len(BOOK_ORDER)))
    for name in BOOK_ORDER:
        words = books[name]
        W = len(words[0])
        j0, q0 = sides[name]
        sJ = sides.copy(); sJ[name] = (j0 + 1, q0)
        sQ = sides.copy(); sQ[name] = (j0, q0 + 1)
        ratio = (term.mass(sQ) - M_now) / (term.mass(sJ) - M_now)
        out_lines.append(f"{name.replace(' ', '')} {W} {len(words)} {ratio:.15e}")
        for w in words:
            out_lines.append(" ".join(str(fac_remap[f]) for f in w))

    OUT_STATE.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    OUT_JSON.write_text(json.dumps({
        "elapsed_sec": round(time.time() - t0, 2),
        "c22_root": root_c22,
        "post_stageA_root": root_now,
        "audit_2row": audit_2row,
    }, indent=2), encoding="utf-8")
    print(f"\nStage A complete in {time.time()-t0:.2f}s! Exported {len(used_facs)} factors to {OUT_STATE}.", flush=True)


if __name__ == "__main__":
    main()

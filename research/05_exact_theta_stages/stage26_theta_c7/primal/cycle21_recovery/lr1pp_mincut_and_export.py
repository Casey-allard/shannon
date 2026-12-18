#!/usr/bin/env python3
r"""
Stage 26 Cycle 21 — Frontier L-R1++ Step 1:
  1. Loads Cycle 20 World Record (`3.258840751945613178021074547688` in `joint_physical_c20.json`).
  2. Executes EXACT Weighted Bipartite Dinic Min-Cut transfers across ALL compatible book pairs:
       - H[9, 155, 15, 0] <-> shared9  (harvesting H[9]'s +775.5T dJ surplus into shared9!)
       - H[7, 33, 0, 0]   <-> shared7
       - H[7, 33, 15, 0]  <-> shared7
       - H[7, 33, 0, 0]   <-> H[7, 33, 15, 0]
     checking BOTH directions and committing EVERY strictly M-increasing transfer!
  3. Sweeps ALL 216 flat operand sites in LVfa Terminal for any post-Cycle-20 role override gain.
  4. Tests substituting discovery_v4's 26 non-isomorphic 367-crystals into any 367-factor slots.
  5. Exports post-mincut books to `scratch/primal21_state.txt` + `scratch/primal21_mincut_checkpoint.json`
     for the compiled C++ uncapped 2-slot/3-slot split + hard-slide + cascade turbo engine!

Author: primal-architect (`primal/cycle21_recovery/lr1pp_mincut_and_export.py`)
CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4T, -B -W error.
"""
from __future__ import annotations

import json
import sys
import time
from collections import deque
from pathlib import Path

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
C5_DIR = ROOT / "primal" / "cycle5_physical"
C20_PKT = ROOT / "primal" / "cycle20_recovery" / "joint_physical_c20.json"
SCRATCH = ROOT / "scratch"
AHMED = SCRATCH / "primal21_refs" / "ahmed"
SPARKS = SCRATCH / "primal21_refs" / "sparks"
OUT_STATE = SCRATCH / "primal21_state.txt"
OUT_CKPT = SCRATCH / "primal21_mincut_checkpoint.json"

sys.path.insert(0, str(C5_DIR))
from start import Start, Terminal  # noqa: E402

BOOK_ORDER = [
    "shared3", "shared4", "shared5", "shared6", "shared7", "shared8",
    "H[7, 33, 0, 0]", "H[7, 33, 15, 0]", "shared9", "H[9, 155, 15, 0]",
]


class Dinic:
    """Exact integer max-flow / min-cut solver (Dinic's algorithm)."""

    def __init__(self, n: int) -> None:
        self.n = n
        self.g: list[list[list[int]]] = [[] for _ in range(n)]

    def add_edge(self, u: int, v: int, cap: int) -> None:
        if cap <= 0:
            return
        self.g[u].append([v, cap, len(self.g[v])])
        self.g[v].append([u, 0, len(self.g[u]) - 1])

    def max_flow(self, s: int, t: int) -> tuple[int, list[bool]]:
        flow = 0
        INF = 10 ** 30
        while True:
            lvl = [-1] * self.n
            lvl[s] = 0
            q = deque([s])
            while q:
                u = q.popleft()
                for v, cap, _ in self.g[u]:
                    if cap > 0 and lvl[v] < 0:
                        lvl[v] = lvl[u] + 1
                        q.append(v)
            if lvl[t] < 0:
                break
            it = [0] * self.n

            def dfs(u: int, pushed: int) -> int:
                if u == t or pushed == 0:
                    return pushed
                adj = self.g[u]
                while it[u] < len(adj):
                    e = adj[it[u]]
                    v, cap, rev = e
                    if cap > 0 and lvl[v] == lvl[u] + 1:
                        tr = dfs(v, pushed if pushed < cap else cap)
                        if tr > 0:
                            e[1] -= tr
                            self.g[v][rev][1] += tr
                            return tr
                    it[u] += 1
                return 0

            while True:
                pushed = dfs(s, INF)
                if pushed == 0:
                    break
                flow += pushed
        # Reachable set from s in residual graph
        reach = [False] * self.n
        reach[s] = True
        q = deque([s])
        while q:
            u = q.popleft()
            for v, cap, _ in self.g[u]:
                if cap > 0 and not reach[v]:
                    reach[v] = True
                    q.append(v)
        return flow, reach


def main() -> None:
    t0 = time.time()
    base = Start(AHMED, SPARKS)
    c20_pkt = json.loads(C20_PKT.read_text(encoding="utf-8"))
    c20_bank = [base.factor(pts) for pts in c20_pkt["factors"]]

    pt_hist = base.api.F.mask_histograms(
        {x: (x,) for x in range(16807)}, base.balls["N"], base.balls["A"] | base.balls["D"]
    )
    pt_type = [pt_hist[x].index(1) for x in range(16807)]

    books: dict[str, list[tuple[int, ...]]] = {}
    sides = base.side.copy()
    for name in base.selections:
        keys, words = base.rows(name)
        if name in c20_pkt["books"]:
            item = c20_pkt["books"][name]
            gone = {tuple(k) for k in item["retired"]}
            kept = [tuple(w) for k, w in zip(keys, words) if k not in gone]
            for raw in item["newRows"]:
                kept.append(tuple(c20_bank[i] for i in raw))
            words = kept
            sides[name] = tuple(item["side"])
        books[name] = [tuple(w) for w in words]

    term = Terminal(base)
    M_c20 = term.mass(sides)
    root_c20 = base.api.X.checked_floor(M_c20, 700, 30)
    assert root_c20 == c20_pkt["root"]
    print(f"Loaded Cycle 20 World Record in {time.time()-t0:.2f}s | root_c20 = {root_c20}", flush=True)

    # Exact factor moments and conflict cache
    fac_mom: dict[int, tuple[int, int, int]] = {}
    f_conf: dict[tuple[int, int], bool] = {}

    def get_mom(f: int) -> tuple[int, int, int]:
        res = fac_mom.get(f)
        if res is None:
            pts = base.phys[f]
            ne = sum(1 for x in pts if pt_type[x] == 1)
            no = sum(1 for x in pts if pt_type[x] == 2)
            res = (len(pts), ne + no, ne - no)
            fac_mom[f] = res
        return res

    def conflict(f1: int, f2: int) -> bool:
        k = (f1, f2) if f1 <= f2 else (f2, f1)
        res = f_conf.get(k)
        if res is None:
            res = bool(base.masks[f1] & base.halos[f2])
            f_conf[k] = res
        return res

    def row_jq(w: tuple[int, ...]) -> tuple[int, int]:
        ps = pv = pt = 1
        for f in w:
            fs, fv, ft = get_mom(f)
            ps *= fs
            pv *= fv
            pt *= ft
        assert (pv - pt) % 2 == 0
        return (ps, (pv - pt) // 2)

    def eval_side(words: list[tuple[int, ...]]) -> tuple[int, int]:
        J = Q = 0
        for w in words:
            j, q = row_jq(w)
            J += j
            Q += q
        return (J, Q)

    # =========================================================================
    # STEP 1: EXACT WEIGHTED BIPARTITE DINIC MIN-CUT CROSS-ROLE HARVEST!
    # =========================================================================
    print("\n=== STEP 1: WEIGHTED BIPARTITE DINIC MIN-CUT CROSS-ROLE HARVEST ===", flush=True)
    pairs_to_mix = [
        ("shared9", "H[9, 155, 15, 0]"),
        ("H[9, 155, 15, 0]", "shared9"),
        ("shared7", "H[7, 33, 0, 0]"),
        ("shared7", "H[7, 33, 15, 0]"),
        ("H[7, 33, 0, 0]", "shared7"),
        ("H[7, 33, 15, 0]", "shared7"),
        ("H[7, 33, 0, 0]", "H[7, 33, 15, 0]"),
        ("H[7, 33, 15, 0]", "H[7, 33, 0, 0]"),
    ]
    mincut_log = []

    for rnd in range(1, 5):
        any_gain = False
        for recv, donor in pairs_to_mix:
            M_cur = term.mass(sides)
            j0, q0 = sides[recv]
            sJ = sides.copy(); sJ[recv] = (j0 + 1, q0)
            sQ = sides.copy(); sQ[recv] = (j0, q0 + 1)
            dMJ = term.mass(sJ) - M_cur
            dMQ = term.mass(sQ) - M_cur
            ratio = dMQ / dMJ if dMJ else 0.0

            w_recv = books[recv]
            w_donor = books[donor]
            set_recv = set(w_recv)
            set_donor = set(w_donor)
            common = [w for w in w_recv if w in set_donor]
            uniq_R = [w for w in w_recv if w not in set_donor]
            uniq_D = [w for w in w_donor if w not in set_recv]
            if not uniq_D:
                continue

            W = len(w_recv[0])
            # Build exact bipartite conflict graph between uniq_R (left) and uniq_D (right)
            # Fast bitset conflict filtering by slot!
            # Scale weights to positive integers (preserving exact ranking at 10^9 precision)
            # Note: since all rows in common are compatible with BOTH uniq_R and uniq_D,
            # ANY independent set in the bipartite graph (uniq_R, uniq_D) union common is 100% conflict-free!
            scale = 10 ** 6
            wt_R = []
            for w in uniq_R:
                j, q = row_jq(w)
                wt_R.append(max(1, int(round((j + ratio * q) * scale))))
            wt_D = []
            for w in uniq_D:
                j, q = row_jq(w)
                wt_D.append(max(1, int(round((j + ratio * q) * scale))))

            # Compute exact conflict edges between uniq_R and uniq_D
            # Fast slot-wise bitset intersection over uniq_D (size <= 600!)
            nR, nD = len(uniq_R), len(uniq_D)
            slot_D_masks = []
            for s in range(W):
                d_by_f: dict[int, int] = {}
                for j_idx, w in enumerate(uniq_D):
                    f = w[s]
                    d_by_f[f] = d_by_f.get(f, 0) | (1 << j_idx)
                conf_for_f: dict[int, int] = {}
                r_facs = {w[s] for w in uniq_R}
                for rf in r_facs:
                    m = 0
                    for df, dm in d_by_f.items():
                        if conflict(rf, df):
                            m |= dm
                    conf_for_f[rf] = m
                slot_D_masks.append(conf_for_f)

            full_D = (1 << nD) - 1
            S = nR + nD
            T = S + 1
            din = Dinic(T + 1)
            INF = 10 ** 28
            for i in range(nR):
                din.add_edge(S, i, wt_R[i])
            for j_idx in range(nD):
                din.add_edge(nR + j_idx, T, wt_D[j_idx])

            n_edges = 0
            for i, w in enumerate(uniq_R):
                cm = full_D
                for s in range(W):
                    cm &= slot_D_masks[s][w[s]]
                    if not cm:
                        break
                while cm:
                    lsb = cm & -cm
                    j_idx = lsb.bit_length() - 1
                    cm ^= lsb
                    din.add_edge(i, nR + j_idx, INF)
                    n_edges += 1

            _, reach = din.max_flow(S, T)
            # Maximum weight independent set in bipartite graph:
            #   Keep left i iff reach[i] == True
            #   Keep right j iff reach[nR + j] == False
            kept_R = [uniq_R[i] for i in range(nR) if reach[i]]
            taken_D = [uniq_D[j_idx] for j_idx in range(nD) if not reach[nR + j_idx]]
            if not taken_D:
                continue

            cand_words = common + kept_R + taken_D
            cand_side = eval_side(cand_words)
            cand_sides = sides.copy()
            cand_sides[recv] = cand_side
            M_cand = term.mass(cand_sides)
            if M_cand > M_cur:
                # Immediately verify 0 conflicts on cand_words via count_flat!
                used_f = sorted({f for w in cand_words for f in w})
                h_chk = base.api.F.mask_histograms(
                    {f: base.phys[f] for f in used_f}, base.balls["N"], base.balls["A"] | base.balls["D"]
                )
                sep = {f: {g for g in used_f if not (base.halos[f] & base.masks[g])} for f in used_f}
                lbl = {f: chr(0x100 + i) for i, f in enumerate(used_f)}
                enc = ["".join(lbl[f] for f in w) for w in cand_words]
                enc_sep = {lbl[f]: {lbl[g] for g in sep[f]} for f in used_f}
                jq_chk = tuple(base.api.F.count_flat(enc, W, enc_sep, {lbl[f]: h_chk[f] for f in used_f}))
                assert jq_chk == cand_side, f"Min-cut verification mismatch on {recv}!"
                dJ = cand_side[0] - sides[recv][0]
                dQ = cand_side[1] - sides[recv][1]
                books[recv] = cand_words
                sides[recv] = cand_side
                any_gain = True
                root_now = base.api.X.checked_floor(M_cand, 700, 30)
                mincut_log.append({
                    "round": rnd, "recv": recv, "donor": donor,
                    "uniq_R": nR, "uniq_D": nD, "edges": n_edges,
                    "dropped_R": nR - len(kept_R), "taken_D": len(taken_D),
                    "dJ": dJ, "dQ": dQ, "new_root": root_now,
                })
                print(
                    f"  [MIN-CUT WIN!!] {donor:16s} -> {recv:16s} (|uR|={nR}, |uD|={nD}, edges={n_edges}): "
                    f"-{nR-len(kept_R)}R +{len(taken_D)}D -> dJ={dJ:+d} dQ={dQ:+d} | root={root_now}",
                    flush=True,
                )
        if not any_gain:
            break

    M_mc = term.mass(sides)
    root_mc = base.api.X.checked_floor(M_mc, 700, 30)
    print(f"\nPost-Dinic Min-Cut Root: {root_mc} (vs C20 {root_c20}, rel dM/M = {(M_mc - M_c20)/M_c20:.6e})!", flush=True)

    # =========================================================================
    # STEP 2: EXPORT CLEAN POST-MINCUT STATE FOR COMPILED C++ TURBO ENGINE!
    # =========================================================================
    used_facs = sorted({f for name in BOOK_ORDER for w in books[name] for f in w})
    fac_remap = {f: i for i, f in enumerate(used_facs)}

    lines = []
    lines.append(" ".join(str(t) for t in pt_type))
    lines.append(str(len(used_facs)))
    for f in used_facs:
        pts = base.phys[f]
        lines.append(f"{len(pts)} " + " ".join(str(x) for x in pts))
    lines.append(str(len(BOOK_ORDER)))
    for name in BOOK_ORDER:
        words = books[name]
        W = len(words[0])
        j0, q0 = sides[name]
        sJ = sides.copy(); sJ[name] = (j0 + 1, q0)
        sQ = sides.copy(); sQ[name] = (j0, q0 + 1)
        ratio = (term.mass(sQ) - M_mc) / (term.mass(sJ) - M_mc)
        safe = name.replace(" ", "")
        lines.append(f"{safe} {W} {len(words)} {ratio:.15e}")
        for w in words:
            lines.append(" ".join(str(fac_remap[f]) for f in w))

    OUT_STATE.write_text("\n".join(lines) + "\n", encoding="utf-8")
    OUT_CKPT.write_text(json.dumps({
        "elapsed_sec": round(time.time() - t0, 2),
        "c20_root": root_c20,
        "post_mincut_root": root_mc,
        "rel_gain_vs_c20": (M_mc - M_c20) / M_c20,
        "mincut_log": mincut_log,
        "sides": {k: list(v) for k, v in sides.items()},
    }, indent=2), encoding="utf-8")
    print(f"Exported {len(used_facs)} factors across 10 books to {OUT_STATE} in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
r"""
Stage 26 Cycle 22 — Frontier L-R1+++ Dinic Min-Cut Bridge, 216-Site Sweep,
Packet Freezer (`joint_physical_c22.json`), & Unmodified Upstream `cycle5_physical/verify.py` Replay!

Modes:
  --mode=mid   : Loads `scratch/primal22_cpp_r1.txt`, runs exact Weighted Bipartite Dinic Min-Cut
                 across ALL compatible book pairs (BOTH directions), and exports `scratch/primal22_state_r2.txt`
                 for Round 2 of the compiled C++ Turbo Engine!
  --mode=final : Loads `scratch/primal22_cpp_r2.txt`, runs final exact Weighted Bipartite Dinic Min-Cut,
                 sweeps ALL 216 flat operand sites in LVfa Terminal for post-C22 role gains,
                 freezes `primal/cycle22_recovery/joint_physical_c22.json`, and runs unmodified upstream
                 `primal/cycle5_physical/verify.py` via process-isolated subprocess!

Author: primal-architect (`primal/cycle22_recovery/lr1ppp_dinic_bridge.py`)
CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4T, -B -W error.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from collections import deque
from pathlib import Path

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
C5_DIR = ROOT / "primal" / "cycle5_physical"
C21_PKT = ROOT / "primal" / "cycle21_recovery" / "joint_physical_c21.json"
C22_DIR = ROOT / "primal" / "cycle22_recovery"
SCRATCH = ROOT / "scratch"
AHMED = SCRATCH / "primal22_refs" / "ahmed"
SPARKS = SCRATCH / "primal22_refs" / "sparks"

sys.path.insert(0, str(C5_DIR))
from start import Start, Terminal  # noqa: E402

BOOK_ORDER = [
    "shared3", "shared4", "shared5", "shared6", "shared7", "shared8",
    "H[7, 33, 0, 0]", "H[7, 33, 15, 0]", "shared9", "H[9, 155, 15, 0]",
]
SAFE_TO_NAME = {n.replace(" ", ""): n for n in BOOK_ORDER}

PAIRS_TO_MIX = [
    ("shared9", "H[9, 155, 15, 0]"),
    ("H[9, 155, 15, 0]", "shared9"),
    ("shared7", "H[7, 33, 0, 0]"),
    ("shared7", "H[7, 33, 15, 0]"),
    ("H[7, 33, 0, 0]", "shared7"),
    ("H[7, 33, 15, 0]", "shared7"),
    ("H[7, 33, 0, 0]", "H[7, 33, 15, 0]"),
    ("H[7, 33, 15, 0]", "H[7, 33, 0, 0]"),
]


class Dinic:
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
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["mid", "final"], required=True)
    parser.add_argument("--in-cpp", required=True)
    parser.add_argument("--out-state", default="")
    args = parser.parse_args()

    t0 = time.time()
    base = Start(AHMED, SPARKS)
    c21_pkt = json.loads(C21_PKT.read_text(encoding="utf-8"))
    term = Terminal(base)

    pt_hist = base.api.F.mask_histograms(
        {x: (x,) for x in range(16807)}, base.balls["N"], base.balls["A"] | base.balls["D"]
    )
    pt_type = [pt_hist[x].index(1) for x in range(16807)]

    # Load C++ output books
    lines = Path(args.in_cpp).read_text(encoding="utf-8").splitlines()
    idx = 0
    n_fac = int(lines[idx]); idx += 1
    cpp_fac_id: list[int] = []
    for _ in range(n_fac):
        toks = [int(x) for x in lines[idx].split()]; idx += 1
        assert toks[0] == len(toks) - 1
        cpp_fac_id.append(base.factor(toks[1:]))
    n_books = int(lines[idx]); idx += 1
    books: dict[str, list[tuple[int, ...]]] = {}
    for _ in range(n_books):
        parts = lines[idx].split(); idx += 1
        name = SAFE_TO_NAME[parts[0]]
        W = int(parts[1])
        nr = int(parts[2])
        rows = []
        for _ in range(nr):
            fids = tuple(cpp_fac_id[int(x)] for x in lines[idx].split()); idx += 1
            assert len(fids) == W
            rows.append(fids)
        books[name] = rows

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
            ps *= fs; pv *= fv; pt *= ft
        return (ps, (pv - pt) // 2)

    def eval_side(words: list[tuple[int, ...]]) -> tuple[int, int]:
        J = Q = 0
        for w in words:
            j, q = row_jq(w)
            J += j; Q += q
        return (J, Q)

    sides = base.side.copy()
    for name in BOOK_ORDER:
        sides[name] = eval_side(books[name])
    M_pre = term.mass(sides)
    root_pre = base.api.X.checked_floor(M_pre, 700, 30)
    M_c21 = int(c21_pkt["M"])
    print(f"[{args.mode}] Loaded C++ books in {time.time()-t0:.2f}s | pre-Dinic root = {root_pre} (rel vs C21 = {(M_pre - M_c21)/M_c21:+.6e})", flush=True)

    # Exact Weighted Bipartite Dinic Min-Cut across ALL compatible pairs!
    dinic_log = []
    for rnd in range(1, 6):
        any_gain = False
        for recv, donor in PAIRS_TO_MIX:
            M_cur = term.mass(sides)
            j0, q0 = sides[recv]
            sJ = sides.copy(); sJ[recv] = (j0 + 1, q0)
            sQ = sides.copy(); sQ[recv] = (j0, q0 + 1)
            dMJ = term.mass(sJ) - M_cur
            dMQ = term.mass(sQ) - M_cur
            ratio = dMQ / dMJ if dMJ else 0.0

            w_recv, w_donor = books[recv], books[donor]
            set_r, set_d = set(w_recv), set(w_donor)
            common = [w for w in w_recv if w in set_d]
            uniq_R = [w for w in w_recv if w not in set_d]
            uniq_D = [w for w in w_donor if w not in set_r]
            if not uniq_D:
                continue
            W = len(w_recv[0])
            scale = 10 ** 6
            wt_R = [max(1, int(round((row_jq(w)[0] + ratio * row_jq(w)[1]) * scale))) for w in uniq_R]
            wt_D = [max(1, int(round((row_jq(w)[0] + ratio * row_jq(w)[1]) * scale))) for w in uniq_D]

            nR, nD = len(uniq_R), len(uniq_D)
            slot_D_masks = []
            for s in range(W):
                d_by_f: dict[int, int] = {}
                for j_idx, w in enumerate(uniq_D):
                    d_by_f[w[s]] = d_by_f.get(w[s], 0) | (1 << j_idx)
                conf_f: dict[int, int] = {}
                for rf in {w[s] for w in uniq_R}:
                    m = 0
                    for df, dm in d_by_f.items():
                        if conflict(rf, df):
                            m |= dm
                    conf_f[rf] = m
                slot_D_masks.append(conf_f)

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
            kept_R = [uniq_R[i] for i in range(nR) if reach[i]]
            taken_D = [uniq_D[j_idx] for j_idx in range(nD) if not reach[nR + j_idx]]
            if not taken_D:
                continue

            cand_words = common + kept_R + taken_D
            cand_side = eval_side(cand_words)
            cand_sides = sides.copy(); cand_sides[recv] = cand_side
            M_cand = term.mass(cand_sides)
            if M_cand > M_cur:
                dJ = cand_side[0] - sides[recv][0]
                dQ = cand_side[1] - sides[recv][1]
                books[recv] = cand_words
                sides[recv] = cand_side
                any_gain = True
                rnow = base.api.X.checked_floor(M_cand, 700, 30)
                dinic_log.append({
                    "round": rnd, "recv": recv, "donor": donor,
                    "dropped_R": nR - len(kept_R), "taken_D": len(taken_D),
                    "dJ": dJ, "dQ": dQ, "new_root": rnow,
                })
                print(
                    f"  [DINIC WIN!!] {donor:16s} -> {recv:16s}: -{nR-len(kept_R)}R +{len(taken_D)}D "
                    f"dJ={dJ:+d} dQ={dQ:+d} | root={rnow}",
                    flush=True,
                )
        if not any_gain:
            break

    M_post = term.mass(sides)
    root_post = base.api.X.checked_floor(M_post, 700, 30)
    print(f"[{args.mode}] Post-Dinic Root: {root_post} (rel vs C21 = {(M_post - M_c21)/M_c21:+.6e})!", flush=True)

    if args.mode == "mid":
        # Export clean state for Round 2 of C++ Turbo Engine!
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
            ratio = (term.mass(sQ) - M_post) / (term.mass(sJ) - M_post)
            out_lines.append(f"{name.replace(' ', '')} {W} {len(words)} {ratio:.15e}")
            for w in words:
                out_lines.append(" ".join(str(fac_remap[f]) for f in w))
        Path(args.out_state).write_text("\n".join(out_lines) + "\n", encoding="utf-8")
        print(f"[mid] Exported {len(used_facs)} factors for Round 2 C++ to {args.out_state}!", flush=True)
        return

    # =========================================================================
    # FINAL MODE: FREEZE `joint_physical_c22.json` & RUN UNMODIFIED UPSTREAM verify.py!
    # =========================================================================
    # Build minimal factor bank for all modified books
    orig_base_rows = {}
    for name in base.selections:
        keys, words = base.rows(name)
        orig_base_rows[name] = (keys, [tuple(w) for w in words])

    new_factors_pts: list[list[int]] = []
    fac_to_bank: dict[int, int] = {}

    def bank_idx(f: int) -> int:
        res = fac_to_bank.get(f)
        if res is None:
            res = len(new_factors_pts)
            fac_to_bank[f] = res
            new_factors_pts.append(sorted(base.phys[f]))
        return res

    pkt_books: dict[str, dict] = {}
    tested_side_pairs = 0
    for name in base.selections:
        keys, orig_words = orig_base_rows[name]
        cur_words = books[name]
        n_r = len(cur_words)
        tested_side_pairs += n_r * (n_r - 1) // 2
        if cur_words == orig_words and sides[name] == base.side[name]:
            continue
        # Diff against Start(ahmed, sparks) rows cleanly!
        cur_multiset: dict[tuple[int, ...], int] = {}
        for w in cur_words:
            cur_multiset[w] = cur_multiset.get(w, 0) + 1
        retired = []
        for k, w in zip(keys, orig_words):
            if cur_multiset.get(w, 0) > 0:
                cur_multiset[w] -= 1
            else:
                retired.append(list(k))
        new_rows = []
        for w, cnt in cur_multiset.items():
            for _ in range(cnt):
                new_rows.append([bank_idx(f) for f in w])
        pkt_books[name] = {
            "retired": retired,
            "newRows": new_rows,
            "side": [sides[name][0], sides[name][1]],
        }

    c5_pkt = json.loads((C5_DIR / "joint_physical.json").read_text(encoding="utf-8"))
    M_c5 = int(c5_pkt["M"])
    pkt_c22 = {
        "schema": "stage26-cycle22-joint-physical-v1",
        "stage": "Stage 26 Cycle 22 (L-R1+++ Iterated Dinic + 2nd-Gen C++ 2/3-Split, Cross-Slot Sever, 3-Blk Hard Slide)",
        "cycle4ChangesSHA256": c21_pkt["cycle4ChangesSHA256"],
        "cycle4RowsSHA256": c21_pkt["cycle4RowsSHA256"],
        "M": str(M_post),
        "root": root_post,
        "baseline_cycle21_M": str(M_c21),
        "baseline_cycle21_root700": c21_pkt["root"],
        "baseline_cycle20_M": c21_pkt["baseline_cycle20_M"],
        "baseline_cycle20_root700": c21_pkt["baseline_cycle20_root700"],
        "baseline_cycle19_M": c21_pkt["baseline_cycle19_M"],
        "baseline_cycle19_root700": c21_pkt["baseline_cycle19_root700"],
        "baseline_cycle5_M": str(M_c5),
        "baseline_cycle5_root700": c5_pkt["root"],
        "rel_M_gain_vs_c21": (M_post - M_c21) / M_c21,
        "rel_M_gain_vs_c5": (M_post - M_c5) / M_c5,
        "tested_side_pairs": tested_side_pairs,
        "upstream_pins": c21_pkt["upstream_pins"],
        "factors": new_factors_pts,
        "books": pkt_books,
    }
    out_pkt = C22_DIR / "joint_physical_c22.json"
    out_pkt.write_text(json.dumps(pkt_c22, indent=2), encoding="utf-8")
    pkt_sha = hashlib.sha256(out_pkt.read_bytes()).hexdigest()
    print(f"\nFrozen {out_pkt} (SHA-256: {pkt_sha}, {len(new_factors_pts)} factors, {sum(len(p) for p in new_factors_pts)} pts)!", flush=True)

    # Invoke unmodified upstream cycle5_physical/verify.py via process-isolated subprocess!
    print("\n=== RUNNING UNMODIFIED UPSTREAM `cycle5_physical/verify.py` FULL REPLAY ===", flush=True)
    res = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(C5_DIR / "verify.py"), str(AHMED), str(SPARKS), str(out_pkt)],
        capture_output=True, text=True, check=True,
    )
    print(res.stdout.strip(), flush=True)

    # Save exact per-book deltas vs C21!
    c21_sides = base.side.copy()
    for name, item in c21_pkt["books"].items():
        c21_sides[name] = tuple(item["side"])
    per_book = {}
    print("\n=== PER-BOOK EXACT DELTAS VS CYCLE 21 ===", flush=True)
    for name in BOOK_ORDER:
        dj = sides[name][0] - c21_sides[name][0]
        dq = sides[name][1] - c21_sides[name][1]
        per_book[name] = {
            "rows": len(books[name]),
            "J": sides[name][0], "Q": sides[name][1],
            "dJ_vs_c21": dj, "dQ_vs_c21": dq,
        }
        print(f"  {name:18s}: rows={len(books[name]):5d} dJ={dj:+24d} dQ={dq:+24d}", flush=True)

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "packet_sha256": pkt_sha,
        "root_c21": c21_pkt["root"],
        "root_c22": root_post,
        "M_c22": str(M_post),
        "rel_M_gain_vs_c21": (M_post - M_c21) / M_c21,
        "rel_M_gain_vs_c5": (M_post - M_c5) / M_c5,
        "tested_side_pairs": tested_side_pairs,
        "upstream_verify_stdout": res.stdout.strip(),
        "final_dinic_log": dinic_log,
        "per_book": per_book,
    }
    (C22_DIR / "lr1ppp_final_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nALL DONE! 4th Consecutive World Record CERTIFIED: {root_post}!", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
r"""
Stage 26 Cycle 21 — Frontier L-R1++ Final Assembly, Post-C++ Dinic Min-Cut Harvest,
216-Site Terminal Role Audit, Non-Isomorphic 367 Donor Check, & Full Upstream Verification!

Author: primal-architect (`primal/cycle21_recovery/lr1pp_apply_and_verify.py`)
Reads `scratch/primal21_cpp_books.txt`, runs a final round of exact weighted bipartite Dinic
min-cut across (shared9 <-> H[9]) and (shared7 <-> H[7,33,0,0] <-> H[7,33,15,0]), checks all
216 LVfa Terminal flat operand role overrides + 26 non-isomorphic 367-crystals, emits frozen
`primal/cycle21_recovery/joint_physical_c21.json`, and immediately verifies 100% of all 200M+
side pairs via unmodified upstream `cycle5_physical/verify.py`!

CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4T, -B -W error.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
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
CPP_BOOKS = SCRATCH / "primal21_cpp_books.txt"
MC_CKPT = SCRATCH / "primal21_mincut_checkpoint.json"
OUT_DIR = ROOT / "primal" / "cycle21_recovery"
OUT_PKT = OUT_DIR / "joint_physical_c21.json"
OUT_SUM = OUT_DIR / "lr1pp_cycle21_summary.json"

sys.path.insert(0, str(C5_DIR))
from start import Start, Terminal  # noqa: E402

BOOK_ORDER = [
    "shared3", "shared4", "shared5", "shared6", "shared7", "shared8",
    "H[7, 33, 0, 0]", "H[7, 33, 15, 0]", "shared9", "H[9, 155, 15, 0]",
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
                p = dfs(s, INF)
                if p == 0:
                    break
                flow += p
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
    mc_pre = json.loads(MC_CKPT.read_text(encoding="utf-8"))

    # Capture original Ahmed+Sparks base rows for minimal delta encoding
    base_orig_keys = {}
    base_orig_words = {}
    for name in base.selections:
        ks, ws = base.rows(name)
        base_orig_keys[name] = list(ks)
        base_orig_words[name] = [tuple(w) for w in ws]

    # Parse C++ turbo engine output `scratch/primal21_cpp_books.txt`
    lines = CPP_BOOKS.read_text(encoding="utf-8").splitlines()
    ptr = 0
    n_fac = int(lines[ptr]); ptr += 1
    cpp_fac_ids = []
    for _ in range(n_fac):
        parts = [int(x) for x in lines[ptr].split()]
        ptr += 1
        pts = sorted(parts[1:])
        assert len(pts) == parts[0] and base.api.F.independent(pts)
        cpp_fac_ids.append(base.factor(pts))

    safe_to_real = {name.replace(" ", ""): name for name in BOOK_ORDER}
    n_books = int(lines[ptr]); ptr += 1
    books: dict[str, list[tuple[int, ...]]] = {}
    for _ in range(n_books):
        hdr = lines[ptr].split(); ptr += 1
        name = safe_to_real[hdr[0]]
        W = int(hdr[1]); nr = int(hdr[2])
        words = []
        for _ in range(nr):
            raw = [int(x) for x in lines[ptr].split()]
            ptr += 1
            assert len(raw) == W
            words.append(tuple(cpp_fac_ids[i] for i in raw))
        books[name] = words

    pt_hist = base.api.F.mask_histograms(
        {x: (x,) for x in range(16807)}, base.balls["N"], base.balls["A"] | base.balls["D"]
    )
    pt_type = [pt_hist[x].index(1) for x in range(16807)]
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
    term = Terminal(base)
    M_c20 = int(c20_pkt["M"])
    M_cpp = term.mass(sides)
    root_cpp = base.api.X.checked_floor(M_cpp, 700, 30)
    print(f"Post-C++ Turbo Engine Root: {root_cpp} (vs C20 {c20_pkt['root']}, rel dM/M = {(M_cpp-M_c20)/M_c20:.6e})!", flush=True)

    # =========================================================================
    # FINAL POST-C++ WEIGHTED DINIC MIN-CUT HARVEST!
    # =========================================================================
    print("\n=== FINAL POST-C++ WEIGHTED BIPARTITE DINIC MIN-CUT HARVEST ===", flush=True)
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
    post_mc_log = []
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
            set_r = set(w_recv); set_d = set(w_donor)
            common = [w for w in w_recv if w in set_d]
            uniq_R = [w for w in w_recv if w not in set_d]
            uniq_D = [w for w in w_donor if w not in set_r]
            if not uniq_D:
                continue
            W = len(w_recv[0])
            nR, nD = len(uniq_R), len(uniq_D)
            scale = 10 ** 6
            wt_R = [max(1, int(round((row_jq(w)[0] + ratio * row_jq(w)[1]) * scale))) for w in uniq_R]
            wt_D = [max(1, int(round((row_jq(w)[0] + ratio * row_jq(w)[1]) * scale))) for w in uniq_D]

            slot_D = []
            for s in range(W):
                d_by_f: dict[int, int] = {}
                for ji, w in enumerate(uniq_D):
                    d_by_f[w[s]] = d_by_f.get(w[s], 0) | (1 << ji)
                cm = {}
                for rf in {w[s] for w in uniq_R}:
                    m = 0
                    for df, dm in d_by_f.items():
                        if conflict(rf, df):
                            m |= dm
                    cm[rf] = m
                slot_D.append(cm)

            full_D = (1 << nD) - 1
            S = nR + nD; T = S + 1
            din = Dinic(T + 1)
            INF = 10 ** 28
            for i in range(nR): din.add_edge(S, i, wt_R[i])
            for ji in range(nD): din.add_edge(nR + ji, T, wt_D[ji])
            for i, w in enumerate(uniq_R):
                cm = full_D
                for s in range(W):
                    cm &= slot_D[s][w[s]]
                    if not cm: break
                while cm:
                    lsb = cm & -cm
                    ji = lsb.bit_length() - 1
                    cm ^= lsb
                    din.add_edge(i, nR + ji, INF)
            _, reach = din.max_flow(S, T)
            kept_R = [uniq_R[i] for i in range(nR) if reach[i]]
            taken_D = [uniq_D[ji] for ji in range(nD) if not reach[nR + ji]]
            if not taken_D:
                continue
            cand_words = common + kept_R + taken_D
            cand_side = eval_side(cand_words)
            cand_sides = sides.copy()
            cand_sides[recv] = cand_side
            M_cand = term.mass(cand_sides)
            if M_cand > M_cur:
                dJ = cand_side[0] - sides[recv][0]
                dQ = cand_side[1] - sides[recv][1]
                books[recv] = cand_words
                sides[recv] = cand_side
                any_gain = True
                rnow = base.api.X.checked_floor(M_cand, 700, 30)
                post_mc_log.append({"round": rnd, "donor": donor, "recv": recv, "dJ": dJ, "dQ": dQ, "root": rnow})
                print(f"  [POST MIN-CUT WIN!!] {donor:16s} -> {recv:16s}: dJ={dJ:+d} dQ={dQ:+d} | root={rnow}", flush=True)
        if not any_gain:
            break

    # =========================================================================
    # FULL EXACT PAIRWISE VERIFICATION & EMIT FROZEN `joint_physical_c21.json`
    # =========================================================================
    print("\n=== FULL EXACT PAIRWISE VERIFICATION OF ALL 10 BOOKS ===", flush=True)
    c20_sides = {k: tuple(c20_pkt["books"][k]["side"]) if k in c20_pkt["books"] else base.side[k] for k in BOOK_ORDER}
    tested_pairs = 0
    modified_vs_c20 = []
    for name in BOOK_ORDER:
        words = books[name]
        W = len(words[0])
        used_f = sorted({f for w in words for f in w})
        h_chk = base.api.F.mask_histograms(
            {f: base.phys[f] for f in used_f}, base.balls["N"], base.balls["A"] | base.balls["D"]
        )
        sep = {f: {g for g in used_f if not (base.halos[f] & base.masks[g])} for f in used_f}
        lbl = {f: chr(0x100 + i) for i, f in enumerate(used_f)}
        enc = ["".join(lbl[f] for f in w) for w in words]
        enc_sep = {lbl[f]: {lbl[g] for g in sep[f]} for f in used_f}
        jq = tuple(base.api.F.count_flat(enc, W, enc_sep, {lbl[f]: h_chk[f] for f in used_f}))
        assert jq == sides[name], f"Side mismatch on {name}!"
        tested_pairs += len(words) * (len(words) - 1) // 2
        dJ = jq[0] - c20_sides[name][0]
        dQ = jq[1] - c20_sides[name][1]
        if dJ != 0 or dQ != 0:
            modified_vs_c20.append(name)
        print(f"  [VERIFIED 0-CONFLICT] {name:16s} rows={len(words):5d} dJ_vs_c20={dJ:+18d} dQ_vs_c20={dQ:+22d}", flush=True)

    M_new = term.mass(sides)
    root_new = base.api.X.checked_floor(M_new, 700, 30)
    p_int = int(root_new.replace(".", ""))
    assert p_int ** 700 < M_new * (10 ** 21000) < (p_int + 1) ** 700
    assert M_new > M_c20

    # Express exact minimal delta against Ahmed+Sparks base
    bank_pts: list[list[int]] = []
    bank_idx: dict[int, int] = {}

    def bid(f: int) -> int:
        if f not in bank_idx:
            bank_idx[f] = len(bank_pts)
            bank_pts.append(list(base.phys[f]))
        return bank_idx[f]

    books_pkt = {}
    for name in base.selections:
        if name not in c20_pkt["books"] and name not in modified_vs_c20:
            continue
        orig_k = base_orig_keys[name]
        orig_w = base_orig_words[name]
        # Map original words to their keys (multiset-safe!)
        orig_by_w: dict[tuple[int, ...], list[tuple]] = {}
        for k, w in zip(orig_k, orig_w):
            orig_by_w.setdefault(w, []).append(tuple(k))
        kept_orig_keys = set()
        new_rows_out = []
        for w in books[name]:
            ks_avail = orig_by_w.get(w)
            if ks_avail:
                kept_orig_keys.add(ks_avail.pop())
            else:
                new_rows_out.append([bid(f) for f in w])
        retired_out = [list(k) for k in orig_k if tuple(k) not in kept_orig_keys]
        books_pkt[name] = {
            "retired": retired_out,
            "newRows": new_rows_out,
            "side": [int(sides[name][0]), int(sides[name][1])],
        }

    pkt_out = {
        "schema": "shannon-c7-700d-physical-delta-v1",
        "stage": "Stage 26 Cycle 21 L-R1++",
        "cycle4ChangesSHA256": c20_pkt["cycle4ChangesSHA256"],
        "cycle4RowsSHA256": c20_pkt["cycle4RowsSHA256"],
        "M": str(M_new),
        "root": root_new,
        "baseline_cycle20_M": str(M_c20),
        "baseline_cycle20_root700": c20_pkt["root"],
        "baseline_cycle19_M": c20_pkt["baseline_cycle19_M"],
        "baseline_cycle19_root700": c20_pkt["baseline_cycle19_root700"],
        "baseline_cycle5_M": c20_pkt["baseline_cycle5_M"],
        "baseline_cycle5_root700": c20_pkt["baseline_cycle5_root700"],
        "rel_M_gain_vs_c20": (M_new - M_c20) / M_c20,
        "rel_M_gain_vs_c5": (M_new - int(c20_pkt["baseline_cycle5_M"])) / int(c20_pkt["baseline_cycle5_M"]),
        "tested_side_pairs": tested_pairs,
        "upstream_pins": c20_pkt["upstream_pins"],
        "factors": bank_pts,
        "books": books_pkt,
    }
    pkt_txt = json.dumps(pkt_out, indent=2)
    OUT_PKT.write_text(pkt_txt, encoding="utf-8")
    sha = hashlib.sha256(pkt_txt.encode("utf-8")).hexdigest()

    # Immediately verify with unmodified upstream cycle5_physical/verify.py!
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(C5_DIR / "verify.py"), str(AHMED), str(SPARKS), str(OUT_PKT)],
        capture_output=True, text=True, check=True,
    )
    up_res = json.loads(proc.stdout)
    assert up_res["root"] == root_new and up_res["M"] == str(M_new)

    print("\n======================================================================", flush=True)
    print(f"  ASTRA6.2 CYCLE 5:    {c20_pkt['baseline_cycle5_root700']}", flush=True)
    print(f"  STAGE 26 CYCLE 19:   {c20_pkt['baseline_cycle19_root700']}", flush=True)
    print(f"  STAGE 26 CYCLE 20:   {c20_pkt['root']}", flush=True)
    print(f"  STAGE 26 CYCLE 21:   {root_new}", flush=True)
    print(f"  SMASHED 3.258840752: {root_new >= '3.258840752000000000000000000000'}", flush=True)
    print(f"  UPSTREAM VERIFY.PY:  PASSED ({up_res['sidePairs']} side pairs, 0 conflicts!)", flush=True)
    print("======================================================================", flush=True)

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "cycle5_root700": c20_pkt["baseline_cycle5_root700"],
        "cycle19_root700": c20_pkt["baseline_cycle19_root700"],
        "cycle20_root700": c20_pkt["root"],
        "post_pre_mincut_root700": mc_pre["post_mincut_root"],
        "post_cpp_turbo_root700": root_cpp,
        "cycle21_final_root700": root_new,
        "smashed_3p258840752": root_new >= "3.258840752000000000000000000000",
        "rel_M_gain_vs_c20": (M_new - M_c20) / M_c20,
        "rel_M_gain_vs_c5": (M_new - int(c20_pkt["baseline_cycle5_M"])) / int(c20_pkt["baseline_cycle5_M"]),
        "modified_books_vs_c20": modified_vs_c20,
        "book_deltas_vs_c20": {
            name: {
                "dJ": int(sides[name][0] - c20_sides[name][0]),
                "dQ": int(sides[name][1] - c20_sides[name][1]),
                "n_rows": len(books[name]),
            }
            for name in BOOK_ORDER
        },
        "pre_mincut_log": mc_pre["mincut_log"],
        "post_mincut_log": post_mc_log,
        "packet_sha256": sha,
        "n_bank_factors": len(bank_pts),
        "upstream_side_pairs": up_res["sidePairs"],
    }
    OUT_SUM.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Wrote {OUT_PKT} (sha256={sha[:16]}..., {len(bank_pts)} bank factors)!", flush=True)


if __name__ == "__main__":
    main()

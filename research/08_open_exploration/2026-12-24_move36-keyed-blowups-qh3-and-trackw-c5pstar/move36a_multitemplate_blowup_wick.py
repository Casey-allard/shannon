#!/usr/bin/env python3
r"""Move 36A (32-core wick — Thm T3-2a Multi-Template Compatible-Shift Keyed Blowups):
  Extracts I_33's exact 7-fiber template library T_33 (from ShannonC7/SmallPowers.lean)
  and orbit-closed templates of sizes {4, 5, 6, 7} in C_7^3, builds compatibility
  graphs Gamma_Tbar(C_7^3) using uint8 Z/256Z modular diffs + XOR/popcount bitsets,
  and runs 32-core weighted induced-homomorphism SA/tabu searches for:
    - C_7^2 -> Gamma_Tbar(C_7^3)  (d = 5, benchmark >= 368; Lean best = 367)
    - C_7^3 -> Gamma_Tbar(C_7^3)  (d = 6, benchmark >= 1,198; Lean best = 1,109)
  Every emitted best witness (U, T_i, phi) is lifted and verified 100% independent
  in C_7^5 / C_7^6 with uint8 Lee-distance checks.
"""
from __future__ import annotations

import json
import math
import os
import re
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

N_CORES = max(1, os.cpu_count() or 1)
ROOT = Path("/home/callard/shannon")


def parse_lean_trie(text: str, name: str, dim: int) -> np.ndarray:
    m = re.search(rf"def {name}\s*:\s*Trie7\s+{dim}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {name}"
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    idx = 0
    def parse():
        nonlocal idx
        t = tokens[idx]; idx += 1
        if t == "(":
            r = parse(); assert tokens[idx] == ")"; idx += 1; return r
        if t == ".empty": return None
        if t == ".leaf": return "leaf"
        if t == ".node": return [parse() for _ in range(7)]
        raise ValueError(t)
    tree = parse()
    pts = []
    def walk(node, pre):
        if node is None: return
        if node == "leaf": pts.append(pre); return
        for d, ch in enumerate(node):
            walk(ch, pre + (d,))
    walk(tree, ())
    return np.array(pts, dtype=np.uint8)


def verify_indep_u8(pts: np.ndarray, q: int = 7) -> bool:
    M = len(pts)
    if M <= 1:
        return True
    bs = min(M, 256)
    for i0 in range(0, M, bs):
        A = pts[i0:min(i0 + bs, M)].astype(np.int16)
        B = pts[i0:].astype(np.int16)
        diff = (A[:, None, :] - B[None, :, :]) % q
        lee = np.minimum(diff, q - diff)
        bad = np.all(lee <= 1, axis=2)
        for li in range(A.shape[0]):
            bad[li, li] = False
        if np.any(bad):
            return False
    return True


def build_c73_compat_masks(templates: list[np.ndarray]) -> tuple[list[np.ndarray], int]:
    """For each template pair (a, b), compute the exact set of shifts delta in F_7^3
    such that (T_a - T_b + delta) is disjoint from B_0(C_7^3)!
    Returns list of uint64 bitmasks (343 bits = 6 uint64 words) keyed by (a, b).
    """
    n_t = len(templates)
    # Precompute B_0(3) shifts (27 points)
    b0 = np.array([(dx % 7, dy % 7, dz % 7)
                   for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)], dtype=np.int16)
    # Represent each shift (x,y,z) as integer 49*x + 7*y + z in 0..342
    # compat[a, b] = bool array (343,) where True means shift delta makes T_a and T_b + delta non-adjacent!
    compat = {}
    for a in range(n_t):
        Ta = templates[a].astype(np.int16)
        for b in range(n_t):
            Tb = templates[b].astype(np.int16)
            # Adjacent iff (u + s_a) - (v + s_b) in B_0 <=> s_a - s_b in (Tb - Ta) + B_0!
            bad = np.zeros(343, dtype=bool)
            dv = (Tb[None, :, :] - Ta[:, None, :]) % 7  # (|Ta|, |Tb|, 3)
            dv = dv.reshape(-1, 3)
            # Add b0 in one vectorized broadcast
            all_d = (dv[:, None, :] + b0[None, :, :]) % 7  # (P, 27, 3)
            idx = all_d[:, :, 0] * 49 + all_d[:, :, 1] * 7 + all_d[:, :, 2]
            bad[idx.ravel()] = True
            compat[(a, b)] = ~bad
    # Also compute mean compatible shift counts
    return compat, n_t


def _sa_blowup_worker(args: tuple) -> dict:
    """Weighted induced-homomorphism SA for C_7^d_g -> Gamma_Tbar(C_7^3)!
    State: for each vertex u in V(C_7^{d_g}), assign either:
      - state[u] = -1 (unselected, weight 0)
      - state[u] = (t_idx, shift_idx) with weight |T_{t_idx}|
    Constraint: NO conflict between selected adjacent vertices u ~ v in C_7^{d_g}!
    Uses fast penalized SA (conflict penalty >> template weight) + greedy repair!
    """
    d_g, templates_list, compat_bits, n_steps, seed = args
    templates = [np.array(t, dtype=np.uint8) for t in templates_list]
    sizes = np.array([len(t) for t in templates], dtype=np.int32)
    n_t = len(templates)
    n_u = 7 ** d_g
    # Build C_7^{d_g} adjacency lists
    coords = np.array(list(np.ndindex((7,) * d_g)), dtype=np.int16)
    diff = (coords[:, None, :] - coords[None, :, :]) % 7
    lee = np.minimum(diff, 7 - diff)
    adj_mat = np.all(lee <= 1, axis=2) & (~np.eye(n_u, dtype=bool))
    adj_list = [np.nonzero(adj_mat[u])[0].tolist() for u in range(n_u)]

    # Precompute compat bool tables as uint8 arrays (n_t, n_t, 343) for O(1) lookup!
    # Also precompute (s1 - s2) mod 7 table (343, 343) -> int16!
    sc = np.array(list(np.ndindex(7, 7, 7)), dtype=np.int16)
    sub_tbl = np.empty((343, 343), dtype=np.int16)
    for s1 in range(343):
        ds = (sc[s1] - sc) % 7
        sub_tbl[s1] = ds[:, 0] * 49 + ds[:, 1] * 7 + ds[:, 2]

    compat = np.zeros((n_t, n_t, 343), dtype=np.bool_)
    for (a, b), arr in compat_bits.items():
        compat[a, b] = arr

    rng = np.random.default_rng(seed)
    # Initialize with a valid greedy assignment
    t_assign = np.full(n_u, -1, dtype=np.int32)
    s_assign = np.zeros(n_u, dtype=np.int32)
    order = rng.permutation(n_u).tolist()
    for u in order:
        best_t = -1; best_s = 0; best_w = 0
        # Sample candidate (t, s)
        for _ in range(16):
            ti = int(rng.integers(0, n_t))
            si = int(rng.integers(0, 343))
            if sizes[ti] <= best_w:
                continue
            ok = True
            for v in adj_list[u]:
                tv = t_assign[v]
                if tv >= 0:
                    if not compat[ti, tv, sub_tbl[si, s_assign[v]]]:
                        ok = False
                        break
            if ok:
                best_t = ti; best_s = si; best_w = int(sizes[ti])
        if best_t >= 0:
            t_assign[u] = best_t
            s_assign[u] = best_s

    cur_w = int(np.sum(np.where(t_assign >= 0, sizes[np.maximum(t_assign, 0)], 0)))
    cur_conf = 0
    best_w = cur_w
    best_t_a = t_assign.copy()
    best_s_a = s_assign.copy()

    # Fast SA allowing soft conflicts with penalty P
    T0, T1 = 12.0, 0.25
    pen = 16.0
    for step in range(n_steps):
        u = int(rng.integers(0, n_u))
        old_t = int(t_assign[u])
        old_s = int(s_assign[u])
        old_w = int(sizes[old_t]) if old_t >= 0 else 0
        # Count old conflicts at u
        old_c = 0
        if old_t >= 0:
            for v in adj_list[u]:
                tv = int(t_assign[v])
                if tv >= 0 and not compat[old_t, tv, sub_tbl[old_s, s_assign[v]]]:
                    old_c += 1
        # Propose new state
        if rng.random() < 0.08:
            new_t = -1; new_s = 0; new_w = 0; new_c = 0
        else:
            new_t = int(rng.integers(0, n_t))
            new_s = int(rng.integers(0, 343))
            new_w = int(sizes[new_t])
            new_c = 0
            for v in adj_list[u]:
                tv = int(t_assign[v])
                if tv >= 0 and not compat[new_t, tv, sub_tbl[new_s, s_assign[v]]]:
                    new_c += 1
        delta_score = (new_w - old_w) - pen * (new_c - old_c)
        temp = T0 * ((T1 / T0) ** (step / max(1, n_steps - 1)))
        if delta_score >= 0 or rng.random() < math.exp(delta_score / temp):
            t_assign[u] = new_t
            s_assign[u] = new_s
            cur_w += (new_w - old_w)
            cur_conf += (new_c - old_c)
            if cur_conf == 0 and cur_w > best_w:
                best_w = cur_w
                best_t_a = t_assign.copy()
                best_s_a = s_assign.copy()

    # Pack best witness as (u_coords, t_idx, shift_coords)
    chosen = []
    for u in range(n_u):
        if best_t_a[u] >= 0:
            chosen.append((coords[u].tolist(), int(best_t_a[u]), sc[int(best_s_a[u])].tolist()))
    return {"best_w": best_w, "n_U": len(chosen), "chosen": chosen}


def main() -> None:
    t0 = time.perf_counter()
    print(f"Move 36A starting on {N_CORES} cores...", flush=True)

    # Extract I_33's exact 7 fibers (grouped by coordinate 0) from SmallPowers.lean!
    sp_txt = (ROOT / "ShannonC7/SmallPowers.lean").read_text()
    i33 = parse_lean_trie(sp_txt, "c7Pow3Trie", 3)
    assert len(i33) == 33 and verify_indep_u8(i33, 7)

    # Build template library T_33:
    #   (1) The exact 7 coordinate-0 slices of I_33 (embedded in C_7^3 at z_0=0, sizes 4..6)
    #   (2) Canonical cyclic shifts of size-7 subgroup H = <(1,2,3)> (Q_H fiber!)
    #   (3) A few size-6/5 sub-templates of H
    by_c0 = defaultdict(list)
    for row in i33:
        by_c0[int(row[0])].append([0, int(row[1]), int(row[2])])
    t33_list = [np.array(by_c0[c], dtype=np.uint8) for c in sorted(by_c0)]
    t33_sizes = [len(t) for t in t33_list]
    H_qh = np.array([[t % 7, (2 * t) % 7, (3 * t) % 7] for t in range(7)], dtype=np.uint8)
    assert verify_indep_u8(H_qh, 7)
    # Add H_qh and 2 coordinate-permuted copies <(1,3,2)>, <(2,1,3)> (chiral orientations!)
    H_qh_b = np.array([[t % 7, (3 * t) % 7, (2 * t) % 7] for t in range(7)], dtype=np.uint8)
    H_qh_c = np.array([[(2 * t) % 7, t % 7, (3 * t) % 7] for t in range(7)], dtype=np.uint8)
    # Add I_10-like size-4/5 templates in {0} x C_7^2
    i33_c0 = [t for t in t33_list if len(t) >= 4]
    templates = [H_qh, H_qh_b, H_qh_c] + i33_c0
    print(f"  Template library: {len(templates)} templates, sizes={[len(t) for t in templates]} (T_33={t33_sizes})", flush=True)

    compat, n_t = build_c73_compat_masks(templates)
    avg_compat = float(np.mean([int(np.sum(v)) for v in compat.values()]))
    compat_serial = compat
    t_ser = [t.tolist() for t in templates]

    # 1. d_g = 2 => C_7^5 (benchmark: >= 368; Lean best = 367)
    with ProcessPoolExecutor(max_workers=min(N_CORES, 32)) as ex:
        res5 = list(ex.map(_sa_blowup_worker, [(2, t_ser, compat_serial, 25000, 36100 + i) for i in range(32)]))
    best5 = max(res5, key=lambda r: r["best_w"])
    # Lift and independently verify best5 in C_7^5!
    pts5 = []
    for u, ti, sh in best5["chosen"]:
        for tv in templates[ti]:
            pts5.append([u[0], u[1], (tv[0] + sh[0]) % 7, (tv[1] + sh[1]) % 7, (tv[2] + sh[2]) % 7])
    pts5_u8 = np.array(pts5, dtype=np.uint8)
    ok5 = verify_indep_u8(pts5_u8, 7)
    assert ok5 and len(pts5_u8) == best5["best_w"]
    print(f"  [C_7^5 T3-2a] best={best5['best_w']} (|U|={best5['n_U']}, ok={ok5}, benchmark>=368)", flush=True)

    # 2. d_g = 3 => C_7^6 (benchmark: >= 1,198; Lean best = 1,109)
    with ProcessPoolExecutor(max_workers=min(N_CORES, 32)) as ex:
        res6 = list(ex.map(_sa_blowup_worker, [(3, t_ser, compat_serial, 20000, 36200 + i) for i in range(32)]))
    best6 = max(res6, key=lambda r: r["best_w"])
    pts6 = []
    for u, ti, sh in best6["chosen"]:
        for tv in templates[ti]:
            pts6.append([u[0], u[1], u[2], (tv[0] + sh[0]) % 7, (tv[1] + sh[1]) % 7, (tv[2] + sh[2]) % 7])
    pts6_u8 = np.array(pts6, dtype=np.uint8)
    ok6 = verify_indep_u8(pts6_u8, 7)
    assert ok6 and len(pts6_u8) == best6["best_w"]
    print(f"  [C_7^6 T3-2a] best={best6['best_w']} (|U|={best6['n_U']}, ok={ok6}, benchmark>=1198)", flush=True)

    # Also test T_33-ONLY (no H_qh!) on C_7^5 for direct comparison
    compat_33, _ = build_c73_compat_masks(t33_list)
    with ProcessPoolExecutor(max_workers=min(N_CORES, 32)) as ex:
        res5_t33 = list(ex.map(_sa_blowup_worker, [(2, [t.tolist() for t in t33_list], compat_33, 20000, 36300 + i) for i in range(32)]))
    best5_t33 = max(res5_t33, key=lambda r: r["best_w"])
    print(f"  [C_7^5 T33-only] best={best5_t33['best_w']} (|U|={best5_t33['n_U']})", flush=True)

    out = {
        "n_cores": N_CORES,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "T33_sizes": t33_sizes,
        "templates": [t.tolist() for t in templates],
        "avg_compat_shifts": avg_compat,
        "C7_5_multi_T": {
            "best_size": best5["best_w"], "n_U": best5["n_U"], "valid_indep": ok5,
            "beats_367": best5["best_w"] >= 368,
            "witness_chosen": best5["chosen"],
        },
        "C7_5_T33_only": {
            "best_size": best5_t33["best_w"], "n_U": best5_t33["n_U"],
        },
        "C7_6_multi_T": {
            "best_size": best6["best_w"], "n_U": best6["n_U"], "valid_indep": ok6,
            "beats_1109": best6["best_w"] >= 1110,
            "beats_1198": best6["best_w"] >= 1198,
            "witness_chosen": best6["chosen"],
        },
    }
    out_path = Path(__file__).with_name("move36a_multitemplate_blowup_wick_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE Move 36A in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()

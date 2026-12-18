#!/usr/bin/env python3
"""
Stage 16 Cycle 3 Seed Pack Builder (d=6, d=7, d=8).
Ingests phase_c2_seeds.json (+ phase_c3_seeds.json if present), c2_out_d6/d7,
stage12 benchmarks (108, 367, 1109, 3686), exact 33-set in C_7^3 -> 367x33=12111,
108x108=11664, twisted 7-slice d=8 lifts, and greedy-repaired near-IS seeds.
Orders seeds explicitly across R=128 (d=6) / R=64 (d=7,8) so first R/2 slots are
strict 0-edge (allow_conf=0) and second R/2 slots carry raw E>0 + tunneling seeds!
"""
import itertools
import json
import struct
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

WDIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")
HANDOFF = Path("/home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs")
S12 = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds")


def read_bin_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<i", data, 0)[0]
    off = 4
    out = []
    for _ in range(n):
        l = struct.unpack_from("<i", data, off)[0]
        off += 4
        arr = list(struct.unpack_from(f"<{l}i", data, off))
        off += 4 * l
        out.append(arr)
    return out


def write_bin_pack(path, sets):
    with open(path, "wb") as f:
        f.write(struct.pack("<i", len(sets)))
        for s in sets:
            f.write(struct.pack("<i", len(s)))
            f.write(struct.pack(f"<{len(s)}i", *s))


def load_txt_ids(path, d):
    pts = np.array([list(map(int, l.split())) for l in open(path)], dtype=np.int32)
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    return sorted(int(v) for v in (pts @ pow7))


def pts_to_ids(pts, d):
    arr = np.asarray(pts, dtype=np.int32)
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    return sorted(set(int(v) for v in (arr @ pow7)))


def count_edges(ids, d):
    if not ids:
        return 0
    nv = 7 ** d
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    arr = np.asarray(ids, dtype=np.int32)
    pts = np.empty((len(arr), d), dtype=np.int32)
    t = arr.copy()
    for k in range(d - 1, -1, -1):
        pts[:, k] = t % 7
        t //= 7
    in_s = np.zeros(nv, dtype=bool)
    in_s[arr] = True
    hits = 0
    for i0 in range(0, len(pts), 256):
        blk = pts[i0:i0 + 256]
        nbrs = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
        hits += int(in_s[nbrs].sum())
    return (hits - len(ids)) // 2


def repair_and_refill(ids, d, rng):
    """Fast CPU greedy repair using local conflict-degree tracking until E==0, then greedy refill."""
    nv = 7 ** d
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    in_s = np.zeros(nv, dtype=bool)
    in_s[ids] = True

    def dec(v):
        c = np.empty(d, dtype=np.int32)
        t = int(v)
        for k in range(d - 1, -1, -1):
            c[k] = t % 7
            t //= 7
        return c

    cur = np.array(sorted(set(ids)), dtype=np.int32)
    pts = np.empty((len(cur), d), dtype=np.int32)
    t = cur.copy()
    for k in range(d - 1, -1, -1):
        pts[:, k] = t % 7
        t //= 7
    # Build induced subgraph adjacency ONCE over conflicting vertices!
    adj = {}
    for i0 in range(0, len(pts), 256):
        blk = pts[i0:i0 + 256]
        nbrs = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
        hits = in_s[nbrs]
        cnts = hits.sum(axis=1) - 1
        for loc in np.flatnonzero(cnts > 0):
            u = int(cur[i0 + loc])
            nbs = [int(x) for x in nbrs[loc][hits[loc]] if int(x) != u]
            adj[u] = set(nbs)

    while adj:
        # Pick highest current conflict degree (random tie-break)
        mx = max(len(nbs) for nbs in adj.values())
        cands = [u for u, nbs in adj.items() if len(nbs) == mx]
        u = int(cands[int(rng.integers(len(cands)))])
        in_s[u] = False
        for w in list(adj.pop(u)):
            if w in adj:
                adj[w].discard(u)
                if not adj[w]:
                    del adj[w]

    cur = np.flatnonzero(in_s).astype(np.int32)

    # Greedy maximal refill around repaired core
    blocked = np.zeros(nv, dtype=bool)
    pts = np.empty((len(cur), d), dtype=np.int32)
    t = cur.copy()
    for k in range(d - 1, -1, -1):
        pts[:, k] = t % 7
        t //= 7
    for i0 in range(0, len(pts), 256):
        blk = pts[i0:i0 + 256]
        blocked[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True
    free_vs = np.flatnonzero(~blocked)
    rng.shuffle(free_vs)
    added = []
    for u in free_vs:
        u_int = int(u)
        if not blocked[u_int]:
            added.append(u_int)
            c = dec(u_int)
            blocked[((c[None, :] + offs) % 7) @ pow7] = True
    out = sorted(cur.tolist() + added)
    assert count_edges(out, d) == 0
    return out


def solve_c7_3_33():
    """Exact alpha(C_7^3) == 33 witness via OR-Tools CP-SAT (<0.1s)."""
    nv = 343
    offs = list(itertools.product((-1, 0, 1), repeat=3))
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(nv)]
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                u = (x0 * 7 + x1) * 7 + x2
                for dx, dy, dz in offs:
                    if (dx, dy, dz) > (0, 0, 0):
                        v = (((x0 + dx) % 7) * 7 + ((x1 + dy) % 7)) * 7 + ((x2 + dz) % 7)
                        m.Add(x[u] + x[v] <= 1)
    m.Maximize(sum(x))
    sv = cp_model.CpSolver()
    sv.parameters.max_time_in_seconds = 5.0
    sv.Solve(m)
    res = [i for i in range(nv) if sv.Value(x[i]) == 1]
    assert len(res) == 33 and count_edges(res, 3) == 0
    return res


def cart_prod_ids(ids_a, d_a, ids_b, d_b):
    b_mul = 7 ** d_b
    return sorted(a * b_mul + b for a in ids_a for b in ids_b)


def load_json_seeds():
    by_d = {6: [], 7: [], 8: []}
    for fn in ["phase_c3_seeds.json", "phase_c2_seeds.json"]:
        fp = HANDOFF / fn
        if not fp.exists():
            continue
        with open(fp) as f:
            dat = json.load(f)
        for key, items in dat.items():
            if not isinstance(items, list):
                continue
            for it in items:
                d = int(it["d"])
                if d not in by_d:
                    continue
                tag = it.get("tag", fn)
                if "purified_pts" in it and it["purified_pts"]:
                    ids = pts_to_ids(it["purified_pts"], d)
                    e = count_edges(ids, d)
                    if e == 0:
                        by_d[d].append(("pure", 0, f"{fn}:{tag}:purified({len(ids)})", ids))
                if "raw_pts" in it and it["raw_pts"]:
                    ids = pts_to_ids(it["raw_pts"], d)
                    e = count_edges(ids, d)
                    by_d[d].append(("raw" if e > 0 else "pure", e, f"{fn}:{tag}:raw({len(ids)},E={e})", ids))
    for d in by_d:
        by_d[d].sort(key=lambda x: (x[1], -len(x[3])))
    return by_d


def pack_to_R(pure_list, raw_list, R, tag):
    """Put STRICT 0-edge seeds in first R//2 slots, prioritized low-E raw + tunneling in second R//2 slots!"""
    assert pure_list, f"No pure 0-edge seeds for {tag}!"
    half = R // 2
    out = [pure_list[i % len(pure_list)] for i in range(half)]
    # Keep raw_list focused on near-IS (E <= 200) whenever available!
    low_e = [ids for e, ids in raw_list if e <= 200]
    chosen_raw = low_e if low_e else [ids for _, ids in raw_list]
    mix = chosen_raw + pure_list[:2]
    out.extend(mix[i % len(mix)] for i in range(R - half))
    assert len(out) == R
    return out


def main():
    rng = np.random.default_rng(20261209)
    jseeds = load_json_seeds()

    # --- D=6 (R=128) ---
    d6_pure = [load_txt_ids(S12 / "seed_d6_1109.txt", 6)]
    for fn in ["c2_out_d6_best.bin", "c2_out_d6_iso.bin"]:
        if (WDIR / fn).exists():
            d6_pure.extend(read_bin_pack(WDIR / fn)[:4])
    d6_raw = []
    for kind, e, nm, ids in jseeds[6]:
        print(f"  [json d=6] {nm}")
        if kind == "pure":
            d6_pure.append(ids)
        else:
            d6_raw.append((e, ids))
            d6_pure.append(repair_and_refill(ids, 6, rng))
    # Verify all d6_pure have 0 edges
    d6_pure = [s for s in d6_pure if count_edges(s, 6) == 0]
    pack6 = pack_to_R(d6_pure, d6_raw, 128, "d=6")
    write_bin_pack(WDIR / "c3_seeds_d6.bin", pack6)
    print(f"Wrote c3_seeds_d6.bin: {len(pack6)} slots ({len(d6_pure)} pure max={max(len(x) for x in d6_pure)}, {len(d6_raw)} raw E>0)")

    # --- D=7 (R=64) ---
    d7_pure = [load_txt_ids(S12 / "seed_d7_3686.txt", 7)]
    for fn in ["c2_out_d7_best.bin", "c2_out_d7_iso.bin"]:
        if (WDIR / fn).exists():
            d7_pure.extend(read_bin_pack(WDIR / fn)[:4])
    d7_raw = []
    for kind, e, nm, ids in jseeds[7]:
        print(f"  [json d=7] {nm}")
        if kind == "pure":
            d7_pure.append(ids)
        else:
            d7_raw.append((e, ids))
            if e <= 200:
                rep = repair_and_refill(ids, 7, rng)
                print(f"    repaired {nm} -> 0-edge {len(rep)}")
                d7_pure.append(rep)
    d7_pure = [s for s in d7_pure if count_edges(s, 7) == 0]
    pack7 = pack_to_R(d7_pure, d7_raw, 64, "d=7")
    write_bin_pack(WDIR / "c3_seeds_d7.bin", pack7)
    print(f"Wrote c3_seeds_d7.bin: {len(pack7)} slots ({len(d7_pure)} pure max={max(len(x) for x in d7_pure)}, {len(d7_raw)} raw E>0)")

    # --- D=8 (R=64) ---
    s3_33 = solve_c7_3_33()
    s5_367 = load_txt_ids(S12 / "seed_d5_367.txt", 5)
    s4_108 = load_txt_ids(S12 / "seed_d4_108.txt", 4)
    s7_3686 = load_txt_ids(S12 / "seed_d7_3686.txt", 7)

    p_367x33 = cart_prod_ids(s5_367, 5, s3_33, 3)      # 12,111 (all 7 slices!)
    p_33x367 = cart_prod_ids(s3_33, 3, s5_367, 5)      # 12,111 permuted axes
    p_108x108 = cart_prod_ids(s4_108, 4, s4_108, 4)    # 11,664
    p_3686x3 = [sl * (7**7) + v for sl in (0, 2, 4) for v in s7_3686]  # 11,058

    d8_pure = [p_367x33, p_33x367, p_108x108, p_3686x3]
    d8_raw = []
    for kind, e, nm, ids in jseeds[8]:
        print(f"  [json d=8] {nm}")
        if kind == "pure":
            d8_pure.append(ids)
        else:
            d8_raw.append((e, ids))
            if e <= 200:
                rep = repair_and_refill(ids, 8, rng)
                print(f"    repaired {nm} -> 0-edge {len(rep)}")
                d8_pure.append(rep)
    d8_pure = [s for s in d8_pure if count_edges(s, 8) == 0]
    pack8 = pack_to_R(d8_pure, d8_raw, 64, "d=8")
    write_bin_pack(WDIR / "c3_seeds_d8.bin", pack8)
    print(f"Wrote c3_seeds_d8.bin: {len(pack8)} slots ({len(d8_pure)} pure max={max(len(x) for x in d8_pure)}, {len(d8_raw)} raw E>0)")


if __name__ == "__main__":
    main()

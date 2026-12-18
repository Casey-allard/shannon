"""Stage 7 Priority #2 driver: build multi-basin (I0, I1, X) seeds, run RTX 4090 joint_asym_bpz, verify exact 5D witness."""
from __future__ import annotations

import glob
import json
import os
import struct
import subprocess
import sys
import time
import numpy as np

CAL_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3"
sys.path.insert(0, CAL_DIR)
import calibrate_and_verify as cal  # noqa: E402

NV = 16807
BASE_NPZ = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/baseR5.npz"
MASKS_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/opus_lb/masks"
CRYSTALS = [
    "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt",
    "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt",
]


def load_txt_ids(path: str) -> list[int]:
    return [int(x) for x in open(path).read().split() if x.strip()]


def greedy_X_from_ports(i0: list[int], i1: list[int], rng: np.random.Generator, prefer: str = "N") -> list[int]:
    """Greedy maximal IS X avoiding F = N[H] & N[V] first."""
    s0, s1 = set(i0), set(i1)
    h_set = s0 - s1
    v_set = s1 - s0
    nh = np.zeros(NV, dtype=bool)
    nv = np.zeros(NV, dtype=bool)
    for u in h_set:
        for nb in cal.closed_nbrs_5d(u):
            nh[nb] = True
    for u in v_set:
        for nb in cal.closed_nbrs_5d(u):
            nv[nb] = True

    tier_n = np.where((~nh) & (~nv))[0]
    tier_d = np.where((~nh) & nv)[0]
    tier_a = np.where(nh & (~nv))[0]
    rng.shuffle(tier_n)
    rng.shuffle(tier_d)
    rng.shuffle(tier_a)
    if prefer == "D":
        order = np.concatenate([tier_n, tier_d, tier_a])
    elif prefer == "A":
        order = np.concatenate([tier_n, tier_a, tier_d])
    else:
        mix = np.concatenate([tier_a, tier_d])
        rng.shuffle(mix)
        order = np.concatenate([tier_n, mix])

    blocked = np.zeros(NV, dtype=bool)
    x_out: list[int] = []
    for u in order:
        uid = int(u)
        if not blocked[uid]:
            x_out.append(uid)
            for nb in cal.closed_nbrs_5d(uid):
                blocked[nb] = True
    return sorted(x_out)


def apply_auto_5d(verts: list[int], perm: tuple[int, ...], signs: tuple[int, ...], shift: tuple[int, ...]) -> list[int]:
    out = []
    for vid in verts:
        c = cal.id_to_v(vid)
        nc = tuple((signs[i] * c[perm[i]] + shift[i]) % 7 for i in range(5))
        out.append(cal.v_to_id(nc))
    return sorted(out)


def build_seeds_bin(seeds_path: str) -> list[tuple[list[int], list[int], list[int], str]]:
    rng = np.random.default_rng(20261205)
    d = np.load(BASE_NPZ)
    b_i0 = sorted(set(int(x) for x in d["B"]) | set(int(x) for x in d["H"]))
    b_i1 = sorted(set(int(x) for x in d["B"]) | set(int(x) for x in d["V"]))
    b_x = sorted(set(int(x) for x in d["N"]) | set(int(x) for x in d["A"]) | set(int(x) for x in d["D"]))

    seeds: list[tuple[list[int], list[int], list[int], str]] = []
    seeds.append((b_i0, b_i1, b_x, "baseR5_3258820"))
    seeds.append((sorted(int(x) for x in d["I0"]), sorted(int(x) for x in d["I1"]), sorted(int(x) for x in d["X"]), "baseR5_i01x"))

    # Add baseR5 under different group symmetries + slight symmetric relaxations
    for k in range(16):
        perm = tuple(int(p) for p in rng.permutation(5))
        signs = tuple(int(s) for s in rng.choice([-1, 1], size=5))
        shift = tuple(int(s) for s in rng.integers(0, 7, size=5))
        seeds.append((
            apply_auto_5d(b_i0, perm, signs, shift),
            apply_auto_5d(b_i1, perm, signs, shift),
            apply_auto_5d(b_x, perm, signs, shift),
            f"baseR5_auto_{k}",
        ))

    # Add asymmetric q=2 ports from masks/ports_q2_b*.json
    port_files = sorted(glob.glob(os.path.join(MASKS_DIR, "ports_q2_b*.json")))
    for pf in port_files:
        pd = json.load(open(pf))
        p0 = [int(x) for x in pd["I0"]]
        p1 = [int(x) for x in pd["I1"]]
        assert cal.verify_indep_5d(p0) and cal.verify_indep_5d(p1), f"Bad seed {pf}"
        tag = os.path.basename(pf).replace(".json", "")
        for pref in ("N", "D", "A"):
            px = greedy_X_from_ports(p0, p1, rng, prefer=pref)
            seeds.append((p0, p1, px, f"{tag}_{pref}"))

    # Add shifted 367 crystals as independent triples (I0, shift(I0), shift2(I0))
    for cp in CRYSTALS:
        cids = load_txt_ids(cp)
        assert len(cids) == 367 and cal.verify_indep_5d(cids)
        cname = os.path.basename(cp).split(".")[0]
        for j in range(4):
            s1 = tuple(int(x) for x in rng.integers(0, 7, size=5))
            s2 = tuple(int(x) for x in rng.integers(0, 7, size=5))
            id_p = (0, 1, 2, 3, 4)
            ones = (1, 1, 1, 1, 1)
            z0 = (0, 0, 0, 0, 0)
            seeds.append((
                apply_auto_5d(cids, id_p, ones, z0),
                apply_auto_5d(cids, id_p, ones, s1),
                apply_auto_5d(cids, id_p, ones, s2),
                f"{cname}_s_{j}",
            ))

    with open(seeds_path, "wb") as f:
        f.write(struct.pack("<i", len(seeds)))
        for i0, i1, x, _ in seeds:
            f.write(struct.pack("<i", len(i0)))
            f.write(struct.pack(f"<{len(i0)}i", *i0))
            f.write(struct.pack("<i", len(i1)))
            f.write(struct.pack(f"<{len(i1)}i", *i1))
            f.write(struct.pack("<i", len(x)))
            f.write(struct.pack(f"<{len(x)}i", *x))
    return seeds


def verify_best_json(json_path: str) -> dict:
    res = json.load(open(json_path))
    i0 = sorted(int(x) for x in res["I0"])
    i1 = sorted(int(x) for x in res["I1"])
    x = sorted(int(x) for x in res["X"])

    ok0 = cal.verify_indep_5d(i0)
    ok1 = cal.verify_indep_5d(i1)
    okx = cal.verify_indep_5d(x)
    s0, s1 = set(i0), set(i1)
    B = sorted(s0 & s1)
    H = sorted(s0 - s1)
    V = sorted(s1 - s0)

    nh = set()
    for u in H:
        nh.update(cal.closed_nbrs_5d(u))
    nv = set()
    for u in V:
        nv.update(cal.closed_nbrs_5d(u))

    N = [u for u in x if u not in nh and u not in nv]
    A = [u for u in x if u in nv and u not in nh]
    D = [u for u in x if u in nh and u not in nv]
    F = [u for u in x if u in nh and u in nv]

    assert cal.verify_indep_5d(B)
    assert cal.verify_indep_5d(N + A + D)
    assert cal.verify_indep_5d(H)
    assert cal.verify_indep_5d(V)
    assert cal.verify_sep_5d(B, H)
    assert cal.verify_sep_5d(B, V)
    assert cal.verify_sep_5d(N, A + D + H + V)
    assert cal.verify_sep_5d(A, D)
    assert cal.verify_sep_5d(H, A)
    assert cal.verify_sep_5d(V, D)

    w5_dict = {"B": len(B), "N": len(N), "A": len(A), "D": len(D), "O": 0, "H": len(H), "V": len(V)}
    rate, info = cal.eval_bpz_tower_rate(w5_dict)
    return {
        "ok_indep": (ok0 and ok1 and okx),
        "lens": [len(i0), len(i1), len(x)],
        "w5": w5_dict,
        "F": len(F),
        "gpu_rate": res["rate"],
        "verified_rate": rate,
        "verified_info": info,
        "diff": abs(res["rate"] - rate),
        "beats_wave25": rate > cal.WAVE25_RATE,
    }


def main() -> None:
    here = os.path.dirname(os.path.abspath(__file__))
    seeds_bin = os.path.join(here, "seeds.bin")
    gpu_bin = os.path.join(here, "joint_asym_bpz")
    secs = sys.argv[1] if len(sys.argv) > 1 else "300"
    reps = sys.argv[2] if len(sys.argv) > 2 else "512"
    out_prefix = os.path.join(here, "run1")

    t0 = time.time()
    seeds = build_seeds_bin(seeds_bin)
    print(f"Built {len(seeds)} seeds into {seeds_bin} in {time.time() - t0:.2f}s", flush=True)

    cmd = [gpu_bin, seeds_bin, out_prefix, str(secs), str(reps)]
    print(f"Launching: {' '.join(cmd)}", flush=True)
    proc = subprocess.run(cmd, check=True)
    print(f"GPU exited with {proc.returncode}", flush=True)

    best_json = out_prefix + "_best.json"
    ver = verify_best_json(best_json)
    print("=== EXACT VERIFICATION OF GPU WINNER ===", flush=True)
    print(json.dumps(ver, indent=2), flush=True)


if __name__ == "__main__":
    main()

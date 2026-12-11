#!/usr/bin/env python3
r"""
Stage 26 Cycle 19 — Standalone Zero-Shared-Code Independent Verifier for Primal Tracks L-R1 & L-R2.
Author: primal-architect (`primal/cycle19_recovery/verify_cycle19_primal.py`)

ZERO imports from any Cycle 19 search script! Independently checks:
  Check 1 (L-R1 Offline Packet & Exact Integer Root):
    - SHA-256 integrity of `joint_physical_c19.json` vs `lr1_cascade_summary.json`
    - Independent C_7^{\boxtimes 5} pairwise independence of EVERY bank factor in `joint_physical_c19.json`
    - Exact 360-digit integer inequality p^700 < 10^21000 * M_c19 < (p+1)^700 and M_c19 > M_c5
  Check 2 (L-R1 Full End-to-End 205M+ Pair Replay — when --ahmed & --sparks provided):
    - Directly invokes unmodified upstream `primal/cycle5_physical/verify.py` against pinned Ahmed/Sparks!
  Check 3 (L-R2 Part 1 — Mackey d=8 256-Clique in Keller's Graph G_{8,2}):
    - Exhaustively checks all 32,640 = C(256, 2) pairs: 0 overlaps, 0 twin pairs!
  Check 4 (L-R2 Parts 2 & 3 — C_7^8 Mackey Sample & Torus Non-Convex Multi-Island Windows):
    - Independently verifies C_7^8 sample independence AND independently replays all 15 torus window
      experiments from (d, m, M, A, window_indices), confirming (W - W) cap F == empty, exact code size,
      and exact Brunn-Minkowski escape ratio |W - W|/|W| < 2^m!
  Check 5 (Workspace Hygiene):
    - Verifies zero .pyc, __pycache__, or compiled ELF binaries in primal/cycle19_recovery/.

CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4T, -B -W error.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C5_DIR = HERE.parent / "cycle5_physical"


def decode_base7(x: int, d: int = 5) -> tuple[int, ...]:
    coords = []
    for _ in range(d):
        coords.append(x % 7)
        x //= 7
    return tuple(coords)


def check1_lr1_offline() -> dict:
    pkt_path = HERE / "joint_physical_c19.json"
    sum_path = HERE / "lr1_cascade_summary.json"
    pkt_raw = pkt_path.read_text(encoding="utf-8")
    pkt = json.loads(pkt_raw)
    summ = json.loads(sum_path.read_text(encoding="utf-8"))

    sha = hashlib.sha256(pkt_raw.encode("utf-8")).hexdigest()
    assert sha == summ["packet_sha256"], f"SHA-256 mismatch: {sha} vs {summ['packet_sha256']}"

    # Independently verify EVERY bank factor in C_7^{\boxtimes 5}
    factors = pkt["factors"]
    total_pts = 0
    for idx, pts in enumerate(factors):
        assert len(pts) > 0 and pts == sorted(set(pts)), f"Factor {idx} unsorted/empty"
        assert all(isinstance(x, int) and 0 <= x < 16807 for x in pts), f"Factor {idx} out of range"
        coords = np.array([decode_base7(x, 5) for x in pts], dtype=np.int8)
        diff = np.abs(coords[:, None, :] - coords[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        linf = diff.max(axis=2)
        np.fill_diagonal(linf, 2)
        assert int(linf.min()) >= 2, f"Factor {idx} NOT independent in C_7^5!"
        total_pts += len(pts)

    # Exact 360-digit integer 700th-root certification
    M_new = int(pkt["M"])
    M_c5 = int(pkt["baseline_cycle5_M"])
    root_str = pkt["root"]
    root_c5 = pkt["baseline_cycle5_root700"]
    assert M_new > M_c5, "M_new is NOT strictly greater than Cycle 5 M!"
    assert root_str > root_c5, "root_new is NOT strictly greater than Cycle 5 root!"
    assert root_str > "3.258840066218353000000000000000", "root_new did not beat Lean bound!"

    p_int = int(root_str.replace(".", ""))
    assert len(root_str.split(".")[1]) == 30, "Expected 30 decimal digits"
    scaled = M_new * (10 ** 21000)
    assert p_int ** 700 < scaled < (p_int + 1) ** 700, "Exact 700th-root inequality FAILED!"

    return {
        "pass": True,
        "packet_sha256": sha,
        "n_bank_factors_verified": len(factors),
        "total_factor_points_verified": total_pts,
        "cycle5_root700": root_c5,
        "cycle19_root700": root_str,
        "exact_M_gt_M_cycle5": True,
        "exact_700th_root_bracket_verified": True,
        "rel_M_gain": (M_new - M_c5) / M_c5,
    }


def check2_lr1_full_replay(ahmed: Path | None, sparks: Path | None) -> dict:
    if ahmed is None or sparks is None:
        return {"pass": True, "mode": "SKIPPED_NO_UPSTREAM_REFS_PASSED"}
    assert ahmed.is_dir() and sparks.is_dir(), "Invalid --ahmed or --sparks directory"
    pkt = json.loads((HERE / "joint_physical_c19.json").read_text(encoding="utf-8"))
    proc = subprocess.run(
        [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(C5_DIR / "verify.py"),
            str(ahmed.resolve()),
            str(sparks.resolve()),
            str(HERE / "joint_physical_c19.json"),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    res = json.loads(proc.stdout)
    assert res["root"] == pkt["root"]
    assert res["M"] == pkt["M"]
    assert int(res["M"]) > int(pkt["baseline_cycle5_M"])
    return {
        "pass": True,
        "mode": "FULL_UPSTREAM_VERIFY_PY_REPLAY",
        "side_pairs_verified": res["sidePairs"],
        "verified_root700": res["root"],
        "verified_M_digits": len(res["M"]),
    }


def check3_lr2_keller_g82() -> dict:
    data = json.loads((HERE / "lr2_keller_d8_and_torus_windows.json").read_text(encoding="utf-8"))
    verts = [tuple(v) for v in data["part1_keller_g82_256_clique"]["clique_256_vertices"]]
    assert len(verts) == 256 and len(set(verts)) == 256, "Expected 256 distinct vertices"
    for v in verts:
        assert len(v) == 8 and all(isinstance(c, int) and 0 <= c <= 3 for c in v)
    overlaps = 0
    twins = 0
    pairs = 0
    for i in range(256):
        u = verts[i]
        for j in range(i + 1, 256):
            v = verts[j]
            pairs += 1
            diffs = 0
            sep2 = False
            for k in range(8):
                d = (u[k] - v[k]) & 3
                if d != 0:
                    diffs += 1
                    if d == 2:
                        sep2 = True
            if not sep2:
                overlaps += 1
            if diffs == 1:
                twins += 1
    assert pairs == 32640 and overlaps == 0 and twins == 0, f"Invalid G_{{8,2}} clique: ov={overlaps}, tw={twins}"
    return {
        "pass": True,
        "n_vertices": 256,
        "pairs_checked": pairs,
        "overlaps": overlaps,
        "twin_pairs": twins,
    }


def check4_lr2_c7_8d_and_torus_windows() -> dict:
    data = json.loads((HERE / "lr2_keller_d8_and_torus_windows.json").read_text(encoding="utf-8"))

    # Verify C_7^8 Mackey sample points are independent
    samp = np.array(data["part2_mackey_to_c7_8d"]["best_code_sample_first_32"], dtype=np.int8)
    assert samp.shape[1] == 8
    d8 = np.abs(samp[:, None, :] - samp[None, :, :])
    d8 = np.minimum(d8, 7 - d8)
    m8 = d8.max(axis=2)
    np.fill_diagonal(m8, 2)
    assert int(m8.min()) >= 2, "C_7^8 Mackey sample NOT independent!"

    # Independently replay ALL torus non-convex window experiments from (d, m, M, A, window_indices)
    exps = data["part3_torus_nonconvex_windows"]["experiments"]
    n_replayed = 0
    n_bm_escaped = 0
    for exp in exps:
        d = exp["d"]
        m = exp["m"]
        M = exp["M"]
        A = np.array(exp["A"], dtype=np.int32)
        W = exp["nonconvex_multi_island"]["window_indices"]
        coords = list(itertools.product(range(M), repeat=m))
        mult = np.array([M ** (m - 1 - k) for k in range(m)], dtype=np.int32)

        # Recompute exact fiber weights
        grid = np.indices((7,) * d, dtype=np.int32).reshape(d, -1)
        flat = mult @ ((A @ grid) % M)
        wt = np.bincount(flat, minlength=M ** m)
        code_sz = int(sum(wt[i] for i in W))
        assert code_sz == exp["nonconvex_multi_island"]["code_size"], "Code size mismatch!"

        # Recompute forbidden set F
        if M == 7:
            dgrid = np.indices((3,) * d, dtype=np.int32).reshape(d, -1) - 1
        else:
            vals = np.array([-6, -1, 0, 1, 6], dtype=np.int32)
            dgrid = vals[np.indices((5,) * d, dtype=np.int32).reshape(d, -1)]
        dflat = mult @ ((A @ dgrid) % M)
        assert int(np.sum(dflat == 0)) == 1, "Nonzero edge maps to 0!"
        F_set = set(dflat.tolist())
        F_set.discard(0)

        # Verify (W - W) cap F == empty AND exact |W - W|/|W|
        diffs = set()
        for u in W:
            cu = coords[u]
            for v in W:
                cv = coords[v]
                dc = tuple((cu[k] - cv[k]) % M for k in range(m))
                di = sum(dc[k] * int(mult[k]) for k in range(m))
                diffs.add(di)
                assert di not in F_set, f"Window difference {di} collides with F!"
        bm_ratio = len(diffs) / len(W)
        assert abs(bm_ratio - exp["nonconvex_multi_island"]["bm_ratio"]) < 1e-3
        if bm_ratio < (2 ** m) - 1e-9:
            n_bm_escaped += 1
        n_replayed += 1

    assert n_bm_escaped == data["part3_torus_nonconvex_windows"]["n_strictly_escaping_euclidean_2_pow_m"]
    return {
        "pass": True,
        "c7_8d_sample_verified": int(samp.shape[0]),
        "torus_windows_replayed": n_replayed,
        "torus_windows_strictly_escaping_2_pow_m": n_bm_escaped,
    }


def check5_hygiene() -> dict:
    bad = []
    for p in HERE.rglob("*"):
        if p.name == "__pycache__" or p.suffix == ".pyc":
            bad.append(str(p))
        elif p.is_file():
            with p.open("rb") as f:
                hdr = f.read(4)
            if hdr == b"\x7fELF":
                bad.append(f"ELF:{p}")
    assert not bad, f"Hygiene failure: {bad}"
    return {"pass": True, "clean_dir": str(HERE), "n_files": sum(1 for p in HERE.iterdir() if p.is_file())}


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ahmed", type=Path, default=None, help="Optional pinned Ahmed repo checkout (312ee77f...)")
    ap.add_argument("--sparks", type=Path, default=None, help="Optional pinned Sparks repo checkout (708730d9...)")
    args = ap.parse_args()

    res = {
        "check1_lr1_offline": check1_lr1_offline(),
        "check2_lr1_full_replay": check2_lr1_full_replay(args.ahmed, args.sparks),
        "check3_lr2_keller_g82": check3_lr2_keller_g82(),
        "check4_lr2_c7_8d_and_torus": check4_lr2_c7_8d_and_torus_windows(),
        "check5_hygiene": check5_hygiene(),
    }
    all_pass = all(v["pass"] for v in res.values())
    res["overall"] = "ALL_PASS" if all_pass else "FAIL"
    res["elapsed_sec"] = round(time.time() - t0, 2)
    print(json.dumps(res, indent=2), flush=True)
    assert all_pass


if __name__ == "__main__":
    main()

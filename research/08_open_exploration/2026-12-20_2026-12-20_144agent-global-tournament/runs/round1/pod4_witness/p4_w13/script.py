#!/usr/bin/env python3
"""p4_w13: d=8 |H|=49 and |H|=7 full-support coset-quotient exploration.

Compiles and runs h_quotient_engine.cpp (cleaning up the temporary binary),
performs independent exact verification in Z_7^8 (all-pairs zero-conflict,
uniqueness, full-support, subgroup invariance, M = |H| * |cosets|), verifies
all 14 full-support |H|=7 isomorphism classes, and compares against archived
M=10,633 (non-full-support |H|=49) and Pow8Lower.lean M=12,119.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
ARCHIVED_M10633 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/d8_M10633.txt"
)
ARCHIVED_V1 = [0, 6, 0, 6, 0, 2, 0, 6]
ARCHIVED_V2 = [0, 6, 0, 5, 0, 1, 0, 1]
POW8_LEAN_M = 12119
STAGE21_M = 12143
ASYMP_M8_THRESH = 3.258840066218353**8


def classify_all_h7_full_support_d8() -> list[dict]:
    """Exact classification of all 14 B_8 x F_7^* classes of full-support |H|=7 in Z_7^8."""
    seen = set()
    rows = []
    for n1 in range(8):
        for n2 in range(8 - n1):
            n3 = 8 - n1 - n2
            if n3 > 7:
                continue
            orb = min((n1, n2, n3), (n2, n3, n1), (n3, n1, n2))
            if orb in seen:
                continue
            seen.add(orb)
            v = [1] * orb[0] + [2] * orb[1] + [3] * orb[2]
            # Exact degree computation via coset projection of B_1 \ {0}
            piv = 0
            inv_p = pow(v[piv], -1, 7)
            free = list(range(1, 8))
            sigma = set()
            for b in itertools.product((-1, 0, 1), repeat=8):
                if not any(b):
                    continue
                t = (b[piv] * inv_p) % 7
                sigma.add(tuple((b[j] - t * v[j]) % 7 for j in free))
            deg = len(sigma)
            # Closed-form check: 6560 - 2^{n_1} when n_3 == 0 (up to cyclic shift), else 6560
            if 0 in orb:
                for a, b_c, c_c in (orb, (orb[1], orb[2], orb[0]), (orb[2], orb[0], orb[1])):
                    if c_c == 0:
                        formula = 6560 - (1 << a)
                        break
            else:
                formula = 6560
            assert deg == formula, (orb, deg, formula)
            rows.append(
                {
                    "profile": list(orb),
                    "generator": v,
                    "deg": deg,
                    "collisions": 6560 - deg,
                    "formula_match": True,
                }
            )
    rows.sort(key=lambda r: (r["deg"], r["profile"]))
    return rows


def verify_pts_all_pairs_numpy(pts: np.ndarray, chunk: int = 256) -> dict:
    """Independent vectorized exact all-pairs conflict & duplicate verifier in C_7^8."""
    M, d = pts.shape
    assert d == 8
    assert pts.min() >= 0 and pts.max() <= 6
    # Encode base-7 integer IDs for exact uniqueness check
    pows = (7 ** np.arange(8, dtype=np.int64))
    ids = pts.astype(np.int64) @ pows
    uniq = int(np.unique(ids).size)
    dups = int(M - uniq)
    # Two distinct vertices conflict iff for ALL 8 coords, diff mod 7 in {0, 1, 6}.
    # Equivalently, NO coordinate has diff mod 7 in {2, 3, 4, 5}.
    conflicts = 0
    for i0 in range(0, M, chunk):
        i1 = min(i0 + chunk, M)
        A = pts[i0:i1, None, :]  # (c, 1, 8)
        # Compare against j >= i0 to halve work
        B = pts[None, i0:, :]    # (1, m-i0, 8)
        diff = (A - B) % 7
        far = (diff >= 2) & (diff <= 5)
        adj = ~far.any(axis=2)  # (c, m-i0)
        # Zero out diagonal and lower triangle within [i0, i1)
        for r in range(i1 - i0):
            adj[r, : r + 1] = False
        conflicts += int(adj.sum())
    return {
        "M": int(M),
        "unique": uniq,
        "duplicates": dups,
        "conflicts": conflicts,
        "pass": (dups == 0 and conflicts == 0),
    }


def load_and_verify_witness_file(path: Path) -> dict:
    """Load exported coset witness, lift to full Z_7^8 set of size |H|*|cosets|, and verify."""
    meta = {}
    gens = []
    free_cols = []
    cosets = []
    with path.open("r", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("# label="):
                for tok in line[2:].split():
                    k, v = tok.split("=")
                    meta[k] = v
            elif line.startswith("# v"):
                gens.append([int(x) for x in line.split(":", 1)[1].split()])
            elif line.startswith("# free_cols:"):
                free_cols = [int(x) for x in line.split(":", 1)[1].split()]
            elif not line.startswith("#"):
                cosets.append(int(line))

    H_size = int(meta["H_size"])
    K = len(cosets)
    r = len(free_cols)
    assert r == (6 if H_size == 49 else 7)

    # Build full subgroup H
    if H_size == 49:
        v1, v2 = gens
        H = np.array(
            [[(a * v1[j] + b * v2[j]) % 7 for j in range(8)] for a in range(7) for b in range(7)],
            dtype=np.int8,
        )
    else:
        v1 = gens[0]
        H = np.array(
            [[(a * v1[j]) % 7 for j in range(8)] for a in range(7)],
            dtype=np.int8,
        )

    # Exact subgroup checks
    H_unique = len({tuple(row) for row in H.tolist()})
    assert H_unique == H_size
    nz_H = H[np.any(H != 0, axis=1)]
    b1_hits = int(np.sum(np.all((nz_H == 0) | (nz_H == 1) | (nz_H == 6), axis=1)))
    support = sorted(int(j) for j in range(8) if np.any(H[:, j] != 0))
    full_support = len(support) == 8

    # Projective point count for |H|=49
    nproj = None
    if H_size == 49:
        inv7 = [0, 1, 4, 5, 2, 3, 6]
        p_set = set()
        for j in range(8):
            a, b = gens[0][j] % 7, gens[1][j] % 7
            if a == 0 and b == 0:
                continue
            p_set.add("inf" if a == 0 else (b * inv7[a]) % 7)
        nproj = len(p_set)

    # Unwrap all cosets into explicit Z_7^8 vertices
    reps = np.zeros((K, 8), dtype=np.int8)
    for idx, cid in enumerate(cosets):
        tmp = cid
        for i in range(r):
            reps[idx, free_cols[i]] = tmp % 7
            tmp //= 7
    pts = (reps[:, None, :] + H[None, :, :]) % 7
    pts = pts.reshape(K * H_size, 8)

    ver = verify_pts_all_pairs_numpy(pts)
    ver.update(
        {
            "file": path.name,
            "label": meta.get("label", ""),
            "H_size": H_size,
            "cosets": K,
            "exact_lift_eq": (ver["M"] == H_size * K),
            "generators": gens,
            "H_unique": H_unique,
            "H_cap_B1_nonzero": b1_hits,
            "support": support,
            "full_support": full_support,
            "nproj": nproj,
            "deg": int(meta.get("deg", -1)),
            "M_root8": float(ver["M"] ** (1.0 / 8.0)),
        }
    )
    assert ver["pass"] and ver["exact_lift_eq"] and b1_hits == 0, ver
    return ver


def verify_archived_m10633() -> dict:
    pts = []
    with ARCHIVED_M10633.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s:
                pts.append([int(x) for x in s.split()])
    arr = np.array(pts, dtype=np.int8)
    ver = verify_pts_all_pairs_numpy(arr)
    H = np.array(
        [
            [(a * ARCHIVED_V1[j] + b * ARCHIVED_V2[j]) % 7 for j in range(8)]
            for a in range(7)
            for b in range(7)
        ],
        dtype=np.int8,
    )
    support = sorted(int(j) for j in range(8) if np.any(H[:, j] != 0))
    # Verify H-invariance on the archived point set
    pows = 7 ** np.arange(8, dtype=np.int64)
    id_set = set((arr.astype(np.int64) @ pows).tolist())
    shifted1 = ((arr + np.array(ARCHIVED_V1, dtype=np.int8)) % 7).astype(np.int64) @ pows
    shifted2 = ((arr + np.array(ARCHIVED_V2, dtype=np.int8)) % 7).astype(np.int64) @ pows
    h_inv = all(int(x) in id_set for x in shifted1) and all(int(x) in id_set for x in shifted2)
    ver.update(
        {
            "source": str(ARCHIVED_M10633.relative_to(REPO_ROOT)),
            "H_size": 49,
            "cosets": ver["M"] // 49,
            "generators": [ARCHIVED_V1, ARCHIVED_V2],
            "support": support,
            "full_support": len(support) == 8,
            "H_invariant": h_inv,
            "deg": 3320,
            "M_root8": float(ver["M"] ** (1.0 / 8.0)),
        }
    )
    return ver


def main() -> int:
    t_start = time.monotonic()
    cpp_src = HERE / "h_quotient_engine.cpp"
    n_threads = min(8, os.cpu_count() or 4)
    sec_h49 = float(os.environ.get("SEC_H49", "4.0"))
    sec_h7 = float(os.environ.get("SEC_H7", "5.0"))

    with tempfile.TemporaryDirectory() as tmpdir:
        bin_path = Path(tmpdir) / "h_quotient_engine"
        compile_cmd = [
            "clang++",
            "-O3",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            "-pthread",
            str(cpp_src),
            "-o",
            str(bin_path),
        ]
        subprocess.run(compile_cmd, check=True)
        run_cmd = [str(bin_path), str(HERE), str(n_threads), str(sec_h49), str(sec_h7)]
        proc = subprocess.run(run_cmd, capture_output=True, text=True, check=True)
        engine_data = json.loads(proc.stdout)

    # Exact classification of all 14 full-support |H|=7 classes
    h7_classes = classify_all_h7_full_support_d8()

    # Independent exact Python all-pairs verification of exported witnesses
    witness_names = sorted(
        p.name
        for p in HERE.glob("*.txt")
        if p.name.startswith("witness_") or p.name.startswith("best_")
    )
    verified_witnesses = [load_and_verify_witness_file(HERE / w) for w in witness_names]

    # Independent exact verification of archived M=10,633
    archived = verify_archived_m10633()

    best_h49 = max((w for w in verified_witnesses if w["H_size"] == 49), key=lambda x: x["M"])
    best_h49_irred = max(
        (w for w in verified_witnesses if w["H_size"] == 49 and (w["nproj"] or 0) >= 3),
        key=lambda x: x["M"],
        default=None,
    )
    best_h7 = max((w for w in verified_witnesses if w["H_size"] == 7), key=lambda x: x["M"])

    summary = {
        "agent": "p4_w13",
        "pod": "pod4_witness",
        "runtime_seconds": round(time.monotonic() - t_start, 3),
        "threads": n_threads,
        "sec_h49_per_target": sec_h49,
        "sec_h7_per_target": sec_h7,
        "benchmarks": {
            "archived_M10633_non_full_support": {
                "M": archived["M"],
                "cosets": archived["cosets"],
                "H_size": 49,
                "deg": 3320,
                "full_support": archived["full_support"],
                "support": archived["support"],
                "M_root8": archived["M_root8"],
            },
            "Pow8Lower_lean_M": POW8_LEAN_M,
            "Pow8Lower_lean_root8": float(POW8_LEAN_M ** (1.0 / 8.0)),
            "Stage21Records_lean_M": STAGE21_M,
            "Stage21Records_lean_root8": float(STAGE21_M ** (1.0 / 8.0)),
            "asymptotic_M8_threshold": round(ASYMP_M8_THRESH, 4),
            "lovasz_vartheta_C7_pow8": float(
                (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))) ** 8
            ),
        },
        "h7_full_support_all_14_classes": h7_classes,
        "engine_results": engine_data,
        "independent_z78_verifications": {
            "archived_M10633": archived,
            "new_witnesses": verified_witnesses,
        },
        "comparison": {
            "best_h49_full_support_M": best_h49["M"],
            "best_h49_full_support_label": best_h49["label"],
            "best_h49_full_support_cosets": best_h49["cosets"],
            "best_h49_full_support_root8": best_h49["M_root8"],
            "best_h49_delta_vs_M10633": best_h49["M"] - archived["M"],
            "best_h49_delta_vs_Pow8Lower_12119": best_h49["M"] - POW8_LEAN_M,
            "best_h49_irred_M": best_h49_irred["M"] if best_h49_irred else None,
            "best_h49_irred_label": best_h49_irred["label"] if best_h49_irred else None,
            "best_h49_irred_cosets": best_h49_irred["cosets"] if best_h49_irred else None,
            "best_h49_irred_delta_vs_M10633": (
                best_h49_irred["M"] - archived["M"] if best_h49_irred else None
            ),
            "best_h7_full_support_M": best_h7["M"],
            "best_h7_full_support_label": best_h7["label"],
            "best_h7_full_support_cosets": best_h7["cosets"],
            "best_h7_full_support_root8": best_h7["M_root8"],
            "best_h7_delta_vs_M10633": best_h7["M"] - archived["M"],
            "best_h7_delta_vs_Pow8Lower_12119": best_h7["M"] - POW8_LEAN_M,
        },
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary["comparison"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

r"""
Move 148 Track 1 — Q5a Exact Fractional Chromatic Number chi_f(C_7^2[S_k])
& Stepwise Warm-Start Continuation S_k0_42 -> S_k7_49 on Cbar_7^{*2}[K_3] (r=14)
and Cbar_7^{*2}[K_4] (r=19) over F_2 and F_3.

Strictly single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
Binary compiled transiently into repo/scratch/ and deleted before commit.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from itertools import product
from pathlib import Path

import highspy
import numpy as np
from scipy.sparse import coo_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track1_results.json"
C_SRC = Path(__file__).resolve().parent / "ff_noncirc_warmstart.c"
C_BIN = REPO_ROOT / "scratch" / "ff_noncirc_warmstart"

M146_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move146-q5a-dfz-meet-lp-f2-f3-noncirc-and-q2-d6-coprime-2d-fast-bls"
    / "checks"
)
if str(M146_DIR) not in sys.path:
    sys.path.insert(0, str(M146_DIR))
import check_track1_q5a_dfz_meet_lp_and_ff_noncirc as m146  # noqa: E402


def compile_warmstart_c() -> None:
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    res = subprocess.run(
        ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(C_SRC), "-lm", "-o", str(C_BIN)],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def enumerate_maximal_is_c7sq() -> list[int]:
    r"""Enumerate ALL maximal independent sets of C_7^{\boxtimes 2} (49v) via Bron-Kerbosch."""
    verts = list(product(range(7), repeat=2))
    n = 49
    # Non-adjacency bitmask (for IS in C_7^2 = clique in complement)
    non_adj = [0] * n
    for i, (xi, yi) in enumerate(verts):
        m = 0
        for j, (xj, yj) in enumerate(verts):
            if i == j:
                continue
            dx = (xi - xj) % 7
            dy = (yi - yj) % 7
            if not (dx in (0, 1, 6) and dy in (0, 1, 6)):
                m |= 1 << j
        non_adj[i] = m

    max_is: list[int] = []

    def bk(r_mask: int, p_mask: int, x_mask: int) -> None:
        if p_mask == 0 and x_mask == 0:
            max_is.append(r_mask)
            return
        # Pivot from P U X maximizing |P ∩ N(u)|
        u_union = p_mask | x_mask
        best_u = -1
        best_deg = -1
        tmp = u_union
        while tmp:
            lb = tmp & -tmp
            u = lb.bit_length() - 1
            tmp ^= lb
            deg = (p_mask & non_adj[u]).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_u = u
        cands = p_mask & ~non_adj[best_u]
        while cands:
            lb = cands & -cands
            v = lb.bit_length() - 1
            cands ^= lb
            bk(r_mask | lb, p_mask & non_adj[v], x_mask & non_adj[v])
            p_mask &= ~lb
            x_mask |= lb

    bk(0, (1 << n) - 1, 0)
    return max_is


def exact_chi_f_sub(s_verts: list[tuple[int, int]], max_is: list[int]) -> tuple[float, int, str]:
    r"""Exact chi_f(C_7^2[S]) via HiGHS LP over all maximal independent sets of C_7^2."""
    n_s = len(s_verts)
    s_indices = [x * 7 + y for x, y in s_verts]
    s_mask = sum(1 << v for v in s_indices)
    # Deduplicate restricted IS masks and keep only maximal ones on S
    restr_set = {m & s_mask for m in max_is}
    restr_set.discard(0)
    # Sort descending by popcount and filter non-maximal subsets? All max IS of C_7^2 work cleanly!
    cols = sorted(restr_set)
    n_c = len(cols)
    rr, cc, dd = [], [], []
    for ri, v in enumerate(s_indices):
        vbit = 1 << v
        for ci, cm in enumerate(cols):
            if cm & vbit:
                rr.append(ri)
                cc.append(ci)
                dd.append(1.0)
    A = coo_matrix((dd, (rr, cc)), shape=(n_s, n_c)).tocsr()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.addVars(n_c, np.zeros(n_c), np.full(n_c, highspy.kHighsInf))
    h.changeColsCost(n_c, np.arange(n_c, dtype=np.int32), np.ones(n_c))
    h.addRows(n_s, np.ones(n_s), np.full(n_s, highspy.kHighsInf), A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data)
    h.run()
    st = str(h.getModelStatus()).replace("HighsModelStatus.", "")
    assert st == "kOptimal"
    val = float(h.getInfo().objective_function_value)
    return val, n_c, st


def build_induced_blowup_zero_adj(base_verts: list[tuple[int, int]], b: int) -> tuple[np.ndarray, list[int]]:
    n = len(base_verts) * b
    z = np.zeros((n, n), dtype=np.int8)
    v2i = {pt: i for i, pt in enumerate(base_verts)}
    for i, (xi, yi) in enumerate(base_verts):
        for j, (xj, yj) in enumerate(base_verts):
            dx = (xi - xj) % 7
            dy = (yi - yj) % 7
            if dx in (0, 1, 6) and dy in (0, 1, 6):
                for c1 in range(b):
                    for c2 in range(b):
                        u = i * b + c1
                        v = j * b + c2
                        if u != v:
                            z[u, v] = 1
    piv_k = [v2i[pt] * b + c for pt in ((0, 0), (0, 1), (1, 0), (1, 1)) for c in range(b)]
    return z, piv_k


def save_verified_witness(dump_path: Path, out_json: Path, label: str, b: int, p: int, r: int) -> None:
    lines = dump_path.read_text().strip().splitlines()
    p0, n0, r0 = map(int, lines[0].split())
    U = [[int(x) for x in lines[1 + i].split()] for i in range(n0)]
    W = [[int(x) for x in lines[1 + n0 + i].split()] for i in range(n0)]
    out_json.write_text(json.dumps({"label": label, "b": b, "p": p0, "N": n0, "r": r0, "U": U, "W": W}) + "\n")


def main() -> None:
    t0 = time.time()
    compile_warmstart_c()
    scratch = REPO_ROOT / "scratch"
    base42 = [(x, y) for x in range(6) for y in range(7)]

    print("=== Part 1A: Exact Fractional Chromatic Number chi_f(C_7^2[S_k]) (k = 0..7) ===")
    t_bk = time.time()
    max_is = enumerate_maximal_is_c7sq()
    print(f"  Enumerated {len(max_is)} maximal ISs of C_7^2 in {time.time()-t_bk:.2f}s")
    chif_table = []
    for k in range(8):
        sv = base42 + [(6, y) for y in range(k)]
        cf, nc, st = exact_chi_f_sub(sv, max_is)
        rec = {
            "k": k, "size": len(sv), "n_cols": nc, "chi_f": round(cf, 8), "status": st,
            "b3_chif": round(3.0 * cf, 6), "b4_chif": round(4.0 * cf, 6),
            "b3_gt_14": (3.0 * cf) > 14.0 + 1e-6,
            "b4_gt_19": (4.0 * cf) > 19.0 + 1e-6,
        }
        chif_table.append(rec)
        print(f"  k={k} (|S|={len(sv):2d}): chi_f={cf:.6f} | 3*chi_f={3*cf:.4f} (>14? {rec['b3_gt_14']}) | 4*chi_f={4*cf:.4f} (>19? {rec['b4_gt_19']})")
    assert abs(chif_table[0]["chi_f"] - 14.0 / 3.0) < 1e-6, f"Expected chi_f(S_0)=14/3, got {chif_table[0]['chi_f']}"
    assert abs(chif_table[7]["chi_f"] - 4.9) < 1e-6, f"Expected chi_f(S_7)=4.9, got {chif_table[7]['chi_f']}"

    print("\n=== Part 1B: Stepwise Warm-Start Continuation (k = 0 -> 1 -> ... -> 7) ===")
    ws_runs = []
    beyond_chif_sat = []
    for b, r in ((3, 14), (4, 19)):
        for p in (2, 3):
            print(f"  --- Chain b={b}, r={r}, F_{p} ---")
            prev_dump: Path | None = None
            prev_k = -1
            for k in range(8):
                sv = base42 + [(6, y) for y in range(k)]
                zmat, piv_k = build_induced_blowup_zero_adj(sv, b)
                gpath = scratch / f"m148_ws_b{b}_p{p}_k{k}.txt"
                dpath = scratch / f"m148_ws_b{b}_p{p}_k{k}_dump.txt"
                m146.write_zero_graph(gpath, p, r, zmat, piv_k)

                any_sat = False
                ver_rk = None
                best_E = 10**9
                n_seeds = 4
                tl = 3.0
                for s in range(n_seeds):
                    args = [str(C_BIN), str(gpath), f"{tl:.2f}", str(148000 + 1000 * b + 100 * p + 17 * k + s), str(dpath)]
                    if prev_dump is not None:
                        args.append(str(prev_dump))
                    res = subprocess.run(args, capture_output=True, text=True, timeout=25.0, check=True)
                    rec = json.loads(res.stdout.strip())
                    if rec["best_E"] < best_E:
                        best_E = rec["best_E"]
                    if rec["sat"]:
                        any_sat = True
                        ver_rk, _ = m146.verify_dumped_matrix(dpath, zmat)
                        break

                beyond = (b == 3 and chif_table[k]["b3_gt_14"]) or (b == 4 and chif_table[k]["b4_gt_19"])
                saved = None
                if any_sat:
                    if beyond:
                        wpath = CAMP_DIR / "data" / f"beyond_chif_sat_S_k{k}_b{b}_F{p}_r{r}.json"
                        save_verified_witness(dpath, wpath, f"S_k{k}_{len(sv)}", b, p, r)
                        saved = str(wpath.relative_to(REPO_ROOT))
                        beyond_chif_sat.append({"k": k, "b": b, "p": p, "r": r, "ver_rk": ver_rk, "saved": saved})
                    # Advance warm-start dump!
                    if prev_dump is not None and prev_dump.exists():
                        prev_dump.unlink()
                    prev_dump = dpath
                    prev_k = k
                else:
                    if dpath.exists():
                        dpath.unlink()
                if gpath.exists():
                    gpath.unlink()

                ws_runs.append({
                    "b": b, "r": r, "p": p, "k": k, "n_base": len(sv), "N": int(zmat.shape[0]),
                    "warm_from_k": prev_k if (not any_sat) else None,
                    "beyond_chif_01": beyond, "any_sat": any_sat, "best_E": best_E,
                    "verified_rank": ver_rk, "saved_witness": saved,
                })
                tag = " [BEYOND chi_f!]" if beyond else ""
                print(f"    k={k} ({zmat.shape[0]:3d}v, warm_k={prev_k if not any_sat else 'SELF'}): sat={str(any_sat):5s} best_E={best_E:3d} ver_rk={ver_rk}{tag}")

            if prev_dump is not None and prev_dump.exists():
                prev_dump.unlink()

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "n_maximal_is_c7sq": len(max_is),
        "chi_f_table": chif_table,
        "warmstart_runs": ws_runs,
        "beyond_chif_sat_hits": beyond_chif_sat,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 1 in {dt:.2f}s -> {OUT_PATH} (beyond-chi_f SAT hits: {len(beyond_chif_sat)})")


if __name__ == "__main__":
    main()

r"""
Move 147 Track 1 Part 1C — Torus-Closure Seam Probe (|S| = 42, 44, 46, 47, 48, 49).

Computes exact alpha(C_7^2[S_k]) and b * |S_k| / alpha(S_k) for
  S_k = ({0..5} x Z_7) U {(6, 0), ..., (6, k-1)},   k in {0, 2, 4, 5, 6, 7},
pinning the exact 0/1-coloring impossibility seam at:
  - b = 3, r = 14: k = 5 (|S| = 47, 3*47/10 = 14.1 > 14)
  - b = 4, r = 19: k = 6 (|S| = 48, 4*48/10 = 19.2 > 19)
and runs ff_noncirc_minrk (4 seeds x 2.5s) over BOTH F_2 and F_3 across that seam!

Strictly single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
Saves U, W JSON ONLY if a verified non-0/1 SAT matrix is found beyond the 0/1 seam!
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
OUT_PATH = CAMP_DIR / "data" / "track1c_seam_results.json"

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

C_BIN = REPO_ROOT / "scratch" / "ff_noncirc_minrk"
C_SRC = M146_DIR / "ff_noncirc_minrk.c"


def ensure_ff_binary() -> None:
    if C_BIN.exists():
        return
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    res = subprocess.run(
        ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(C_SRC), "-lm", "-o", str(C_BIN)],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"clang failed:\n{res.stderr}")


def exact_alpha_sub(s_verts: list[tuple[int, int]]) -> tuple[int, str]:
    n = len(s_verts)
    s2i = {v: i for i, v in enumerate(s_verts)}
    all_v = list(product(range(7), repeat=2))
    rr, cc, dd = [], [], []
    rn = 0
    for x, y in all_v:
        clq = [s2i[((x + dx) % 7, (y + dy) % 7)] for dx in (0, 1) for dy in (0, 1) if ((x + dx) % 7, (y + dy) % 7) in s2i]
        if len(clq) >= 2:
            for v in clq:
                rr.append(rn)
                cc.append(v)
                dd.append(1.0)
            rn += 1
    A = coo_matrix((dd, (rr, cc)), shape=(rn, n)).tocsr()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.ones(n, dtype=np.int32))
    h.changeColsCost(n, np.arange(n, dtype=np.int32), -np.ones(n))
    h.addRows(rn, np.full(rn, -highspy.kHighsInf), np.ones(rn), A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data)
    h.run()
    st = str(h.getModelStatus()).replace("HighsModelStatus.", "")
    assert st == "kOptimal"
    return int(round(-h.getInfo().objective_function_value)), st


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
    ensure_ff_binary()
    base42 = [(x, y) for x in range(6) for y in range(7)]
    ks = [0, 2, 4, 5, 6, 7]

    print("=== Part 1C: Torus-Closure Seam (|S| = 42, 44, 46, 47, 48, 49) ===")
    alpha_table = []
    runs = []
    beyond_seam_sat = []

    for k in ks:
        s_verts = base42 + [(6, y) for y in range(k)]
        sz = len(s_verts)
        alp, st = exact_alpha_sub(s_verts)
        lbl = f"S_k{k}_{sz}"
        a_rec = {
            "k": k, "size": sz, "alpha": alp, "status": st,
            "chi_f_lb_ratio": round(sz / alp, 6),
            "b3_01_lb": round(3.0 * sz / alp, 4),
            "b4_01_lb": round(4.0 * sz / alp, 4),
            "b3_r14_01_impossible": (3 * sz) > (14 * alp),
            "b4_r19_01_impossible": (4 * sz) > (19 * alp),
        }
        alpha_table.append(a_rec)
        print(f"  [{lbl}] |S|={sz}, alpha={alp}, 3|S|/a={a_rec['b3_01_lb']:.3f} (01_imp={a_rec['b3_r14_01_impossible']}), 4|S|/a={a_rec['b4_01_lb']:.3f} (01_imp={a_rec['b4_r19_01_impossible']})")

        for b, r in ((3, 14), (4, 19)):
            zmat, piv_k = build_induced_blowup_zero_adj(s_verts, b)
            for p in (2, 3):
                gpath = REPO_ROOT / "scratch" / f"m147c_{lbl}_b{b}_p{p}_r{r}.txt"
                dpath = REPO_ROOT / "scratch" / f"m147c_{lbl}_b{b}_p{p}_r{r}_dump.txt"
                m146.write_zero_graph(gpath, p, r, zmat, piv_k)
                any_sat = False
                ver_rk = None
                best_E = 10**9
                for s in range(4):
                    args = [str(C_BIN), str(gpath), "2.50", str(147900 + 1000 * b + 100 * k + 17 * p + s), str(dpath)]
                    res = subprocess.run(args, capture_output=True, text=True, timeout=20.0, check=True)
                    rec = json.loads(res.stdout.strip())
                    if rec["best_E"] < best_E:
                        best_E = rec["best_E"]
                    if rec["sat"]:
                        any_sat = True
                        ver_rk, _ = m146.verify_dumped_matrix(dpath, zmat)
                        break
                beyond = (b == 3 and r == 14 and k >= 5) or (b == 4 and r == 19 and k >= 6)
                saved = None
                if any_sat and beyond and dpath.exists():
                    wpath = CAMP_DIR / "data" / f"non01_sat_{lbl}_b{b}_F{p}_r{r}.json"
                    save_verified_witness(dpath, wpath, lbl, b, p, r)
                    saved = str(wpath.relative_to(REPO_ROOT))
                    beyond_seam_sat.append({"core": lbl, "b": b, "p": p, "r": r, "ver_rk": ver_rk, "saved": saved})
                for fp in (gpath, dpath):
                    if fp.exists():
                        fp.unlink()
                runs.append({
                    "core": lbl, "k": k, "n_base": sz, "b": b, "N": int(zmat.shape[0]),
                    "p": p, "r": r, "beyond_01_seam": beyond, "any_sat": any_sat,
                    "best_E": best_E, "verified_rank": ver_rk, "saved_witness": saved,
                })
                tag = " [BEYOND 0/1!]" if beyond else ""
                print(f"    b={b} F_{p} r={r} ({zmat.shape[0]:3d}v): sat={str(any_sat):5s} best_E={best_E:3d} ver_rk={ver_rk}{tag}")

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "alpha_table": alpha_table,
        "runs": runs,
        "beyond_01_seam_sat_hits": beyond_seam_sat,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Part 1C in {dt:.2f}s -> {OUT_PATH} (beyond-0/1 SAT hits: {len(beyond_seam_sat)})")


if __name__ == "__main__":
    main()

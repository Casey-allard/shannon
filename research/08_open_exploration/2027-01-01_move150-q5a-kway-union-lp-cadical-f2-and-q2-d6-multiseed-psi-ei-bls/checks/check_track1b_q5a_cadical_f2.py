r"""
Move 150 Track 1B — Exact CaDiCaL CDCL SAT over F_2 for Haemers Fitting Matrices
(run single-threaded via /usr/bin/cadical on wick; zero leftover temp files).

Exact lossless encoding:
  - Primary vars: u_{i,c}, w_{i,c} for non-pivot i and c in free_cols[i].
  - Hard K-clamping: U[K[c]] = W[K[c]] = e_c (GL_r(F_2) gauge invariance).
  - For each diagonal (i == j, rhs=1) and non-pivot zero-edge (i != j, rhs=0):
    Tseitin AND vars a_c = u_{i,c} & w_{j,c}, balanced binary XOR chain == rhs.

Mandatory calibrations FIRST (abort live runs if ANY fails):
  1. G_27 F_2 r=7 -> SAT (ver_rk==7)
  2. G_27 F_2 r=6 -> UNSAT
  3. G_min F_2 r=6 -> SAT (ver_rk==6)
  4. Cbar_7^2 F_2 r=5 -> SAT (ver_rk==5)
  5. Cbar_7^2 F_2 r=4 -> UNSAT
Warm sanity check:
  - S_k4 (46v)[K_3] F_2 r=14 (138v) -> known SAT (chi_3 == 14)
Live targets:
  - H_min^(14/3)[K_3] (47v, 141v, r=14, F_2, 180s)
  - H_min^(19/4)[K_4] (48v, 192v, r=19, F_2, 180s)
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track1b_cadical_results.json"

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


class CNFEncoder:
    def __init__(self) -> None:
        self.n_vars = 0
        self.clauses: list[list[int]] = []

    def new_var(self) -> int:
        self.n_vars += 1
        return self.n_vars

    def add_clause(self, lits: list[int]) -> None:
        self.clauses.append(lits)

    def add_and(self, a: int, b: int) -> int:
        z = self.new_var()
        self.clauses.append([-z, a])
        self.clauses.append([-z, b])
        self.clauses.append([-a, -b, z])
        return z

    def add_xor2(self, a: int, b: int) -> int:
        z = self.new_var()
        self.clauses.append([-a, -b, -z])
        self.clauses.append([-a, b, z])
        self.clauses.append([a, -b, z])
        self.clauses.append([a, b, -z])
        return z

    def add_xor_eq(self, xs: list[int], rhs: int) -> None:
        """Enforce XOR(xs) == rhs (0 or 1) via balanced binary XOR tree."""
        if not xs:
            if rhs == 1:
                self.clauses.append([])
            return
        cur = list(xs)
        while len(cur) > 2:
            nxt = []
            for i in range(0, len(cur), 2):
                if i + 1 < len(cur):
                    nxt.append(self.add_xor2(cur[i], cur[i + 1]))
                else:
                    nxt.append(cur[i])
            cur = nxt
        if len(cur) == 1:
            self.clauses.append([cur[0]] if rhs == 1 else [-cur[0]])
        else:
            a, b = cur
            if rhs == 1:
                self.clauses.append([a, b])
                self.clauses.append([-a, -b])
            else:
                self.clauses.append([-a, b])
                self.clauses.append([a, -b])

    def to_dimacs(self) -> str:
        lines = [f"p cnf {self.n_vars} {len(self.clauses)}"]
        for cl in self.clauses:
            lines.append(" ".join(str(x) for x in cl) + " 0")
        return "\n".join(lines) + "\n"


def encode_haemers_f2(zero_adj: np.ndarray, piv_clique: list[int], r: int):
    n = zero_adj.shape[0]
    k_piv = len(piv_clique)
    assert k_piv <= r
    for i in range(k_piv):
        for j in range(i + 1, k_piv):
            assert zero_adj[piv_clique[i], piv_clique[j]] == 1

    is_piv = [False] * n
    piv_col = [-1] * n
    for c, v in enumerate(piv_clique):
        is_piv[v] = True
        piv_col[v] = c

    free_cols: list[list[int]] = [[] for _ in range(n)]
    for i in range(n):
        if is_piv[i]:
            continue
        for c in range(r):
            if c < k_piv and zero_adj[i, piv_clique[c]] == 1:
                continue
            free_cols[i].append(c)

    enc = CNFEncoder()
    u_var: dict[tuple[int, int], int] = {}
    w_var: dict[tuple[int, int], int] = {}
    for i in range(n):
        if is_piv[i]:
            continue
        for c in free_cols[i]:
            u_var[(i, c)] = enc.new_var()
            w_var[(i, c)] = enc.new_var()

    # Diagonal constraints dot(U[i], W[i]) == 1 (non-pivots only; pivots are e_c . e_c == 1)
    for i in range(n):
        if is_piv[i]:
            continue
        prods = [enc.add_and(u_var[(i, c)], w_var[(i, c)]) for c in free_cols[i]]
        enc.add_xor_eq(prods, 1)

    # Zero-edge constraints dot(U[i], W[j]) == 0 (both non-pivots; pivot pairs auto-0 via free_cols!)
    fc_sets = [set(fc) for fc in free_cols]
    for i in range(n):
        if is_piv[i]:
            continue
        for j in range(n):
            if i == j or is_piv[j] or zero_adj[i, j] != 1:
                continue
            common = sorted(fc_sets[i] & fc_sets[j])
            if not common:
                continue
            prods = [enc.add_and(u_var[(i, c)], w_var[(j, c)]) for c in common]
            enc.add_xor_eq(prods, 0)

    return enc, is_piv, piv_col, u_var, w_var


def verify_f2_solution(
    zero_adj: np.ndarray, r: int, is_piv: list[bool], piv_col: list[int],
    u_var: dict[tuple[int, int], int], w_var: dict[tuple[int, int], int], model: dict[int, int],
) -> tuple[np.ndarray, np.ndarray, int]:
    n = zero_adj.shape[0]
    U = np.zeros((n, r), dtype=np.int64)
    W = np.zeros((n, r), dtype=np.int64)
    for i in range(n):
        if is_piv[i]:
            U[i, piv_col[i]] = 1
            W[i, piv_col[i]] = 1
        else:
            for (vi, c), var in u_var.items():
                if vi == i:
                    U[i, c] = model.get(var, 0)
            for (vi, c), var in w_var.items():
                if vi == i:
                    W[i, c] = model.get(var, 0)
    M = (U @ W.T) % 2
    assert int(np.sum(np.diag(M) == 0)) == 0, "Diagonal 0 error!"
    assert int(np.sum(M[zero_adj == 1] != 0)) == 0, "Zero-edge violation!"
    # Exact GF(2) rank
    A = M.copy()
    rk = 0
    for col in range(n):
        piv = next((row for row in range(rk, n) if A[row, col] == 1), None)
        if piv is None:
            continue
        if piv != rk:
            A[[rk, piv]] = A[[piv, rk]]
        for row in range(n):
            if row != rk and A[row, col] == 1:
                A[row] ^= A[rk]
        rk += 1
    assert rk <= r, f"Rank {rk} > {r}"
    return U, W, rk


def run_cadical_wick(label: str, zero_adj: np.ndarray, piv_clique: list[int], r: int, time_limit: int, save_sat_json: bool = False) -> dict:
    t0 = time.time()
    enc, is_piv, piv_col, u_var, w_var = encode_haemers_f2(zero_adj, piv_clique, r)
    dimacs = enc.to_dimacs()
    remote_cnf = f"/home/callard/shannon/scratch/m150_{label}_r{r}.cnf"

    # Stream CNF over stdin, run single-threaded cadical with timeout, delete unconditionally
    remote_cmd = (
        f"mkdir -p /home/callard/shannon/scratch && "
        f"cat > {remote_cnf} && "
        f"timeout {time_limit} /usr/bin/cadical {remote_cnf}; "
        f"RC=$?; rm -f {remote_cnf}; exit $RC"
    )
    proc = subprocess.run(
        ["ssh", "wick", remote_cmd],
        input=dimacs, text=True, capture_output=True, timeout=time_limit + 45, check=False,
    )
    out = proc.stdout
    dt = time.time() - t0
    status = "UNKNOWN"
    model: dict[int, int] = {}
    for line in out.splitlines():
        if line.startswith("s "):
            if "UNSATISFIABLE" in line:
                status = "UNSAT"
            elif "SATISFIABLE" in line:
                status = "SAT"
            else:
                status = "UNKNOWN"
        elif line.startswith("v "):
            for tok in line[2:].split():
                lit = int(tok)
                if lit == 0:
                    continue
                model[abs(lit)] = 1 if lit > 0 else 0

    ver_rk = None
    saved = None
    if status == "SAT":
        U, W, ver_rk = verify_f2_solution(zero_adj, r, is_piv, piv_col, u_var, w_var, model)
        if save_sat_json:
            wp = CAMP_DIR / "data" / f"cadical_sat_{label}_F2_r{r}.json"
            wp.parent.mkdir(parents=True, exist_ok=True)
            wp.write_text(json.dumps({
                "label": label, "p": 2, "N": int(zero_adj.shape[0]), "r": r, "ver_rk": ver_rk,
                "U": U.tolist(), "W": W.tolist(),
            }) + "\n")
            saved = str(wp.relative_to(REPO_ROOT))

    return {
        "label": label,
        "N": int(zero_adj.shape[0]),
        "k_piv": len(piv_clique),
        "r": r,
        "cnf_vars": enc.n_vars,
        "cnf_clauses": len(enc.clauses),
        "time_limit_s": time_limit,
        "elapsed_s": round(dt, 2),
        "status": status,
        "exit_code": proc.returncode,
        "verified_rank": ver_rk,
        "saved_witness": saved,
    }


def build_induced_blowup(base_verts: list[tuple[int, int]], b: int) -> tuple[np.ndarray, list[int]]:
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


def main() -> None:
    t0 = time.time()
    print("=== Track 1B: Exact CaDiCaL F_2 SAT on wick (single-threaded) ===", flush=True)

    g27_z = m146.build_g27_zero_adj()
    gmin_z = m146.build_gmin_zero_adj()
    cb7_1_z = m146.build_cbar7sq_blowup_zero_adj(1)
    piv6 = [0, 1, 2, 3, 4, 5]
    piv4 = [0, 1, 7, 8]

    calibs = [
        ("calib_G27", g27_z, piv6, 7, 30, "SAT", 7),
        ("calib_G27", g27_z, piv6, 6, 30, "UNSAT", None),
        ("calib_Gmin", gmin_z, piv6, 6, 30, "SAT", 6),
        ("calib_Cbar7sq", cb7_1_z, piv4, 5, 30, "SAT", 5),
        ("calib_Cbar7sq", cb7_1_z, piv4, 4, 30, "UNSAT", None),
    ]
    calib_results = []
    for lbl, zm, pk, r, tl, exp_st, exp_rk in calibs:
        rec = run_cadical_wick(lbl, zm, pk, r, tl, save_sat_json=False)
        calib_results.append(rec)
        print(
            f"  [CALIB] {lbl:13s} ({rec['N']:3d}v, r={r}, {rec['cnf_vars']}v/{rec['cnf_clauses']}c): "
            f"{rec['status']} (ver_rk={rec['verified_rank']}, {rec['elapsed_s']}s)",
            flush=True,
        )
        assert rec["status"] == exp_st, f"CALIB FAILED {lbl} r={r}: got {rec['status']}, expected {exp_st}"
        if exp_rk is not None:
            assert rec["verified_rank"] == exp_rk

    # Warm sanity check: S_k4 (46v)[K_3] F_2 r=14 (known SAT from Move 149 chi_3==14!)
    base42 = [(x, y) for x in range(6) for y in range(7)]
    sk4 = base42 + [(6, y) for y in range(4)]
    z_sk4, p_sk4 = build_induced_blowup(sk4, 3)
    warm_rec = run_cadical_wick("warm_Sk4_K3", z_sk4, p_sk4, 14, 60, save_sat_json=False)
    print(
        f"  [WARM ] {warm_rec['label']:13s} ({warm_rec['N']:3d}v, r=14, {warm_rec['cnf_vars']}v/{warm_rec['cnf_clauses']}c): "
        f"{warm_rec['status']} (ver_rk={warm_rec['verified_rank']}, {warm_rec['elapsed_s']}s)",
        flush=True,
    )

    # Live targets (using Move 149 exact vertex-critical cores with K_4 intact!)
    all49 = [(x, y) for x in range(7) for y in range(7)]
    h143 = [pt for pt in all49 if pt not in ((0, 5), (4, 3))]  # 47v, K_4 intact
    h194 = [pt for pt in all49 if pt != (6, 6)]                 # 48v, isomorphic to del (1,1), K_4 intact
    assert len(h143) == 47 and len(h194) == 48

    z_h143, p_h143 = build_induced_blowup(h143, 3)
    z_h194, p_h194 = build_induced_blowup(h194, 4)

    live_results = []
    for lbl, zm, pk, r, tl in [
        ("Hmin143_K3", z_h143, p_h143, 14, 180),
        ("Hmin194_K4", z_h194, p_h194, 19, 180),
    ]:
        rec = run_cadical_wick(lbl, zm, pk, r, tl, save_sat_json=True)
        live_results.append(rec)
        print(
            f"  [LIVE ] {lbl:13s} ({rec['N']:3d}v, r={r}, {rec['cnf_vars']}v/{rec['cnf_clauses']}c): "
            f"{rec['status']} (ver_rk={rec['verified_rank']}, {rec['elapsed_s']}s, saved={rec['saved_witness']})",
            flush=True,
        )

    out = {
        "runtime_sec": round(time.time() - t0, 2),
        "calibrations": calib_results,
        "warm_sanity": warm_rec,
        "live": live_results,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 1B in {out['runtime_sec']}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Deterministic exact/structure checks + parse of the captured SDL search log.

No third-party solver is used.  Writes outputs/strip_identities.json and
outputs/search_sdl_summary.json next to this agent directory.
"""
import json
import os
import re
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")

# ---- exact incidence / identity checks on C7 x C7 -------------------------
n = 7
Z = range(n)
verts = [(r, c) for r in Z for c in Z]


def Q(a, b):
    return {(a % n, b % n), (a % n, (b + 1) % n),
            ((a + 1) % n, b % n), ((a + 1) % n, (b + 1) % n)}


squares = {(a, b): Q(a, b) for a in Z for b in Z}
assert len(squares) == 49
assert all(len(q) == 4 for q in squares.values())
assert len(set(frozenset(q) for q in squares.values())) == 49

# each vertex lies in exactly 4 squares
v_inc = {v: 0 for v in verts}
for q in squares.values():
    for v in q:
        v_inc[v] += 1
assert set(v_inc.values()) == {4}

# each square belongs to exactly one row-pair P_a = rows {a,a+1}
rowpair_of = {}
for (a, b), q in squares.items():
    rows = set(r for r, c in q)
    assert rows == {a, (a + 1) % n}
    rowpair_of[(a, b)] = a

# each strip P_a has 7 squares and each strip vertex lies in exactly 2 of them
strip_square_incidence = {}
for a in Z:
    P = {(a, c) for c in Z} | {((a + 1) % n, c) for c in Z}
    assert len(P) == 14
    cnt = {v: 0 for v in P}
    for b in Z:
        q = squares[(a, b)]
        assert q <= P
        for v in q:
            cnt[v] += 1
    assert set(cnt.values()) == {2}
    strip_square_incidence[a] = 2
assert sum(strip_square_incidence.values()) == 14

# coefficient identities (symbolic in trace terms):
# sum_b Tr V_{Q_{a,b}} = 2 Tr V_{P_a}, because each P_a vertex lies in 2
# strip squares; hence S_a = 7 - 2 Tr V_{P_a}.
# Sum_a S_a = 49 - 4m because each square is assigned to exactly one row-pair
# and each vertex belongs to 4 squares (sum_Q Tr V_Q = 4 m Tr H = 4m).
mod4 = {m: (49 - 4 * m) % 4 for m in range(13)}
assert set(mod4.values()) == {1}
# S_a >= 1 for all a => D = sum S_a >= 7; D == 1 mod 4 => D >= 9 => m <= 10.
table = {m: {"D": 49 - 4 * m, "D_mod_4": (49 - 4 * m) % 4,
             "strip_bound_implies_m_le_10": (49 - 4 * m >= 7) == (m <= 10)}
         for m in range(13)}

# ---- inertia of the C7 adjacency matrix -----------------------------------
A = np.zeros((7, 7), dtype=float)
for i in range(7):
    A[i, (i + 1) % 7] = 1.0
    A[i, (i - 1) % 7] = 1.0
ev = np.linalg.eigvalsh(A)
pos = int(np.sum(ev > 1e-12))
neg = int(np.sum(ev < -1e-12))
zer = int(np.sum(np.abs(ev) <= 1e-12))
assert (pos, neg, zer) == (3, 4, 0)
inertia_bound = zer + min(pos, neg)
assert inertia_bound == 3
# exact sign argument: eigenvalues 2 cos(2 pi k / 7), k=0..6;
# k=0: 2; k=1,6: 2 cos(2pi/7)>0; k=2,5: 2 cos(4pi/7)<0;
# k=3,4: 2 cos(6pi/7)<0.  So (n_+,n_0,n_-)=(3,0,4).
exact_sign_statement = ("eigenvalues 2cos(2*pi*k/7), k=0..6: "
                        "positive for k in {0,1,6}, negative for {2,3,4,5}; "
                        "inertia (n_+,n_0,n_-)=(3,0,4), n(A)=min(3,4)=3")

# ---- exact attainment of 3d by subspaces (projection subfamily) ------------
d = 4
# V_0=C^4, V_1=V_6=0, V_2=V_4=span(e1,e2), V_3=V_5=span(e3,e4)
dims = [4, 0, 2, 2, 2, 2, 0]
assert sum(dims) == 3 * d
# check consecutive orthogonality in coordinate representatives
V0 = {(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)}
V2 = {(1, 0, 0, 0), (0, 1, 0, 0)}
V3 = {(0, 0, 1, 0), (0, 0, 0, 1)}
Vs = {0: V0, 1: set(), 2: V2, 3: V3, 4: V2, 5: V3, 6: set()}
for b in range(7):
    for x in Vs[b]:
        for y in Vs[(b + 1) % 7]:
            assert sum(a * c for a, c in zip(x, y)) == 0

# ---- parse captured SDL targeted-search log ------------------------------
log_path = os.path.join(OUT, "search_sdl_d3m4.log")
if os.path.exists(log_path):
    with open(log_path) as fh:
        log = fh.read()
else:
    log = ""
feas = []
for line in log.splitlines():
    m = re.search(r"FEASIBLE t=(\d+) pen=([0-9.eE+-]+) dims=\[([^\]]*)\] target=(\d+)", line)
    if m:
        dims_here = [int(x.strip()) for x in m.group(3).split(",") if x.strip()]
        feas.append({"t": int(m.group(1)), "pen": float(m.group(2)),
                     "dims": dims_here, "total": sum(dims_here),
                     "target": int(m.group(4))})
    m2 = re.search(r"\[(\d+)/(\d+)\].*max_feas_total=(\d+)", line)
progress = [tuple(int(x) for x in m.groups()) for m in re.finditer(
    r"\[(\d+)/(\d+)\].*max_feas_total=(\d+)", log)]
summary = {
    "log_file": "outputs/search_sdl_d3m4.log",
    "status": "interrupted_by_harness_restart (last progress line at t=90/120; "
              "no completion JSON was written by the search process)",
    "d": 3, "m": 4, "style": "rank1_three",
    "command": ("CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 "
                "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "
                "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error "
                "scripts/search_sdl_targeted.py --seed 11 --steps 250 --n 120 "
                "--d 3 --m 4 --style rank1_three"),
    "target_total_rank_per_profile": 12,
    "three_d": 9,
    "feasible_events_recorded": len(feas),
    "feasible_events": feas,
    "max_feasible_total_dim": max([r["total"] for r in feas], default=None),
    "feasible_event_with_total_gt_3d": [r for r in feas if r["total"] > 9],
    "progress_max_feasible_total_last": progress[-1][2] if progress else None,
    "interpretation": (
        "The penalty minimized cross-message overlap; 'FEASIBLE' means "
        "penalty < 1e-9 (in practice ~1e-11).  Every recorded feasible "
        "profile had actual sum_i dim(span_b R_{i,b}) <= 9 = 3d, even though "
        "the sum of the prescribed rank parameters was 12.  The optimiser "
        "collapsed same-message pieces to lower-dimensional spans (not a "
        "counterexample to SDL).  No profile with actual total > 3d was "
        "found in the recorded part of the run."),
}
assert summary["feasible_event_with_total_gt_3d"] == []

identities = {
    "claim": "C7^2 incidence identities and literature inertia computation",
    "n": 7,
    "vertices": 49,
    "squares": 49,
    "squares_per_vertex": 4,
    "squares_per_row_pair": 7,
    "strip_squares_containing_each_strip_vertex": 2,
    "identity_1": "sum_b Tr V_{Q_{a,b}} = 2 Tr V_{P_a}",
    "identity_2": "S_a := sum_b d(Q_{a,b}) = 7 - 2 Tr V_{P_a}",
    "identity_3": "D := sum_a S_a = sum_Q d(Q) = 49 - 4m",
    "identity_4": "D == 1 (mod 4)",
    "mod4_table": mod4,
    "m_table": table,
    "strip_equivalence": "Tr V_{P_a} <= 3  <=>  S_a >= 1",
    "S_a_ge_1_all_a_implies": "D >= 7, and D==1 mod4 => D>=9 => m<=10",
    "adjacency_eigenvalues": [float(x) for x in ev],
    "adjacency_inertia_pos_neg_zero": [pos, neg, zer],
    "exact_inertia_statement": exact_sign_statement,
    "inertia_bound_n_A": inertia_bound,
    "citation_inertia_tracial": "arXiv:2107.02567 Proposition in Sec. inertia: alpha_tr(G) <= n(A) for a weighted adjacency matrix A of G",
    "attainment_example_d4": {
        "d": d, "ranks": dims, "sum_ranks": sum(dims),
        "sum_equals_3d": sum(dims) == 3 * d,
        "construction": "V0=C^4, V1=V6=0, V2=V4=span(e1,e2), V3=V5=span(e3,e4)",
        "consecutive_orthogonal_verified": True
    },
    "alpha_p_C7_literature_chain": [
        "alpha_p(G) = xi_stab*(G) <= xi_stab^infty(G) (Gribling-de Laat-Laurent, arXiv:1708.09696)",
        "vertex-transitive: xi_stab^infty(G) xi_col^infty(G) = |V(G)| (Lemma transitive)",
        "xi_col^infty(C7) = xi_tr(C7) = 7/3 (PSSTW16 Thm 7.4 as cited in arXiv:1708.09696)",
        "therefore alpha_p(C7) <= 7/(7/3) = 3; alpha(C7)=3 gives equality",
        "independent confirmation: alpha_p(C7) <= alpha_tr(C7) <= n(A(C7)) = 3 via inertia bound (arXiv:2107.02567)"
    ]
}

os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "strip_identities.json"), "w") as f:
    json.dump(identities, f, indent=2)
with open(os.path.join(OUT, "search_sdl_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)
print("wrote strip_identities.json and search_sdl_summary.json")
print("feasible events:", len(feas), "max total:", summary["max_feasible_total_dim"])
print("inertia:", pos, neg, zer, "n(A)=", inertia_bound)

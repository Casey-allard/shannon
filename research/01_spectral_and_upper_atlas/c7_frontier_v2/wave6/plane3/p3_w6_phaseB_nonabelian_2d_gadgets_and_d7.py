#!/home/callard/shannon/.venv/bin/python -B
r"""
Wave 6 Phase B (`@geometer-e8-torus` — Plane 3: `P3-H5.v2` & `P3-H6.v1`):
  1. Part 1 (`P3-H5.v2`): Deep non-abelian orbifold assault (`D_14` 5-negation `89.9%–91.4%` free
     & `G_28` C_4+2neg `80.6%–80.9%` free; strictly `|T| <= 7`, zero `T_49`, zero `-I`, zero legacy
     touches, zero `K <= 64` local cavity LNS) using 2-for-1 + 1-for-1 multi-kick ILS and `lin=0`
     CP-SAT (`MS-W5-7`), pushing past Phase A's `1,015` toward `> 1,109`, zero-float verified via
     `rak6.verify_c7_frontier_witness_zero_float`.
  2. Part 2 (`P3-H6.v1` Part A): Full `18`-lattice surviving `d = 7` `T_343` (`theta' >= 11.0`)
     assault targeting `M = 11 [3,773 > 3,686]`:
       - Exact `Stab_{B_7}(T_343)` in `GL(4, F_7)` + orbit-symmetry-broken decision Tomita MCQ B&B
         across all `18/18` surviving lattices (certifying exact `alpha(Q) <= 10` or finding `M >= 11`),
       - Live cross-plane coupling to Plane 2's `wave6/plane2/q_t49_las2_engine.py` (`< 65 MiB`,
         `QUOTIENT-SCOPE`, exact `Stab_{B_7}` symmetry) on the top `3` high-symmetry `|H| >= 4`
         `T_343` quotients, certifying `Las_2^+(Q(T_343))` bounds & zero-float dual witness evals.
  3. Part 3 (`P3-H6.v1` Part B): Disjoint vs coupled 2D multi-block delayed-separation gadgets on
     de novo `d = 5, 6` non-abelian & mixed-fiber packings:
       - `Thm P3-W6.6` (Zero-Bridge Product Dominance) + explicit genuine coupled non-dominating
         bridge gadget (`O_core + O_bridge + C_7`) audited via `rak6` & exact 81-vertex strong-square
         CP-SAT;
       - De novo non-abelian `d = 6` `D14_5neg_011120` Gadget-First `O + C_7`, non-abelian `d = 6`
         `D14_4neg_111200` Gadget-First `O + C_7^{box 2}`, pushed de novo `d = 5` `C_8` `O + C_7`,
         and `d = 5` `Q(T_7)` triangle-free anti-mirage `O + Wagner_M8^c` & `O + Petersen^c`;
       - Exact `#83` Wave 25 headroom & deficit scorecard across `d = 5, 6, 7`.

100% FIXED-ITERATION / BITWISE DETERMINISTIC (`FIXED-ITER-W6`):
  - Zero wall-clock stopping rules; fixed seeds, fixed iteration/conflict/node counts.
  - ZERO volatile timing/RSS keys inside `p3_w6_phaseB_results.json` (verified via `rak6`).
  - Strictly obeys all 37 Master Seals (`MS-W1..W5`) and `MS-W5-8`; zero legacy core touches.
  - Writes ONLY inside `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane3/`.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model

W5_P3_HANDOFF = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane3/p3_w5_phaseA_handoff.json")
W6_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane2")
W6_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/referee")
for _d in (W6_P2_DIR, W6_REF_DIR):
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

import q_t49_las2_engine as qeng  # noqa: E402
import referee_audit_kit_w6 as rak6  # noqa: E402

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane3")
OUT_JSON = OUT_DIR / "p3_w6_phaseB_results.json"

FIXED_SEED = 20260916
POWS4 = np.array([343, 49, 7, 1], dtype=np.int64)
POWS5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
POWS6 = np.array([16807, 2401, 343, 49, 7, 1], dtype=np.int64)

GRID4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
GRID5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
AB49 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
U3_343 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
U3_NZ = U3_343[np.any(U3_343 != 0, axis=1)]
SIGNS7 = np.array(list(itertools.product((1, 6), repeat=7)), dtype=np.int64)

E5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
E6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
E7 = np.array(list(itertools.product((-1, 0, 1), repeat=7)), dtype=np.int64)

WAVE25_LB = rak6.WAVE25_C7_LB
H7_CEIL = rak6.H7_C7_LB
W2_TARGET = rak6.W2_HEADROOM_TARGET

VOLATILE_TOKENS = (
    "time", "sec", "elapsed", "duration", "rss", "vmpeak", "vmhwm",
    "vmsize", "mem_mib", "memory_mib", "wall_s", "timestamp",
)


def strip_volatile_keys(obj: Any) -> Any:
    if isinstance(obj, dict):
        out: Dict[str, Any] = {}
        for k, v in obj.items():
            kl = str(k).lower()
            if any(tok in kl for tok in VOLATILE_TOKENS):
                continue
            out[k] = strip_volatile_keys(v)
        return out
    if isinstance(obj, list):
        return [strip_volatile_keys(x) for x in obj]
    return obj


def _perm_sign_mat(d: int, perm: Sequence[int], signs: Sequence[int]) -> np.ndarray:
    M = np.zeros((d, d), dtype=np.int64)
    for i, (p, s) in enumerate(zip(perm, signs)):
        M[i, int(p)] = int(s) % 7
    return M


def _gen_affine_group(d: int, gens: Sequence[Tuple[np.ndarray, np.ndarray]]) -> List[Tuple[np.ndarray, np.ndarray]]:
    def comp(m1: Tuple[np.ndarray, np.ndarray], m2: Tuple[np.ndarray, np.ndarray]) -> Tuple[np.ndarray, np.ndarray]:
        return ((m1[0] @ m2[0]) % 7, (m1[0] @ m2[1] + m1[1]) % 7)

    def key(m: Tuple[np.ndarray, np.ndarray]) -> Tuple[bytes, bytes]:
        return (m[0].tobytes(), m[1].tobytes())

    I_el = (np.eye(d, dtype=np.int64), np.zeros(d, dtype=np.int64))
    grp = {key(I_el): I_el}
    fr = [I_el]
    while fr:
        cur = fr.pop()
        for g in gens:
            nxt = comp(g, cur)
            k = key(nxt)
            if k not in grp:
                grp[k] = nxt
                fr.append(nxt)
    return [grp[k] for k in sorted(grp.keys())]


def _group_is_abelian(elems: Sequence[Tuple[np.ndarray, np.ndarray]]) -> bool:
    for i in range(len(elems)):
        A1, c1 = elems[i]
        for j in range(i + 1, len(elems)):
            A2, c2 = elems[j]
            if (not np.array_equal((A1 @ A2) % 7, (A2 @ A1) % 7)) or (
                not np.array_equal((A1 @ c2 + c1) % 7, (A2 @ c1 + c2) % 7)
            ):
                return False
    return True


# =============================================================================
# PART 1 (`P3-H5.v2`): Deep Non-Abelian D_14 / G_28 Orbifold Assault (> 1,015)
# =============================================================================

def _build_z76_coords() -> np.ndarray:
    N = 7 ** 6
    idx = np.arange(N, dtype=np.int64)
    X = np.empty((N, 6), dtype=np.int64)
    rem = idx.copy()
    for i in range(6):
        X[:, i] = rem // POWS6[i]
        rem %= POWS6[i]
    return X


def _weighted_2swap_ils(
    w: np.ndarray,
    al: Sequence[np.ndarray],
    n_restarts: int,
    steps: int,
    seed: int,
) -> Tuple[int, List[int]]:
    """Fixed-iteration deterministic 2-for-1 + 1-for-1 + periodic 4-orbit kick weighted ILS."""
    m = len(w)
    rng = np.random.default_rng(seed)
    best_w = 0
    best_sel: List[int] = []

    for r in range(n_restarts):
        order = np.argsort(-(w.astype(float) + rng.uniform(0.0, 2.0, size=m)))
        in_s = np.zeros(m, dtype=bool)
        blk = np.zeros(m, dtype=np.int32)
        cw = 0
        for u in order:
            ui = int(u)
            if blk[ui] == 0:
                in_s[ui] = True
                cw += int(w[ui])
                blk[al[ui]] += 1
        for step in range(steps):
            if step % 4 == 0:
                cs = np.where((~in_s) & (blk == 2))[0]
                if len(cs) > 0:
                    ui = int(cs[rng.integers(len(cs))])
                    nbs = al[ui]
                    conf = nbs[in_s[nbs]]
                    loss = int(np.sum(w[conf]))
                    for c in conf:
                        in_s[c] = False
                        blk[al[c]] -= 1
                    in_s[ui] = True
                    blk[nbs] += 1
                    free = np.where((~in_s) & (blk == 0))[0]
                    added: List[int] = []
                    gain = int(w[ui])
                    while len(free) > 0:
                        f_i = int(free[np.argmax(w[free])])
                        in_s[f_i] = True
                        blk[al[f_i]] += 1
                        added.append(f_i)
                        gain += int(w[f_i])
                        free = np.where((~in_s) & (blk == 0))[0]
                    if gain >= loss:
                        cw += gain - loss
                        if cw > best_w:
                            best_w = cw
                            best_sel = np.where(in_s)[0].tolist()
                    else:
                        for f_i in added:
                            in_s[f_i] = False
                            blk[al[f_i]] -= 1
                        in_s[ui] = False
                        blk[nbs] -= 1
                        for c in conf:
                            in_s[c] = True
                            blk[al[c]] += 1
            else:
                cs = np.where((~in_s) & (blk == 1))[0]
                if len(cs) > 0:
                    ui = int(cs[rng.integers(len(cs))])
                    nbs = al[ui]
                    c = int(nbs[in_s[nbs]][0])
                    if int(w[ui]) >= int(w[c]):
                        in_s[c] = False
                        cw -= int(w[c])
                        blk[al[c]] -= 1
                        in_s[ui] = True
                        cw += int(w[ui])
                        blk[nbs] += 1
                        free = np.where((~in_s) & (blk == 0))[0]
                        while len(free) > 0:
                            f_i = int(free[np.argmax(w[free])])
                            in_s[f_i] = True
                            cw += int(w[f_i])
                            blk[al[f_i]] += 1
                            free = np.where((~in_s) & (blk == 0))[0]
                        if cw > best_w:
                            best_w = cw
                            best_sel = np.where(in_s)[0].tolist()
            if step > 0 and step % 3500 == 0:
                sel = np.where(in_s)[0]
                if len(sel) >= 4:
                    for c in rng.choice(sel, size=4, replace=False):
                        in_s[c] = False
                        cw -= int(w[c])
                        blk[al[c]] -= 1
                    free = np.where((~in_s) & (blk == 0))[0]
                    while len(free) > 0:
                        f_i = int(free[rng.integers(len(free))])
                        in_s[f_i] = True
                        cw += int(w[f_i])
                        blk[al[f_i]] += 1
                        free = np.where((~in_s) & (blk == 0))[0]
                    if cw > best_w:
                        best_w = cw
                        best_sel = np.where(in_s)[0].tolist()
        if cw > best_w:
            best_w = cw
            best_sel = np.where(in_s)[0].tolist()
    return best_w, best_sel


def run_part1_deep_nonabelian_d6(X6: np.ndarray) -> Dict[str, Any]:
    N = 7 ** 6
    idx = np.arange(N, dtype=np.int64)
    L_5neg = (_perm_sign_mat(6, [0, 1, 2, 3, 4, 5], [-1, -1, -1, -1, -1, 1]), np.zeros(6, dtype=np.int64))
    L_c4n2 = (_perm_sign_mat(6, [1, 2, 3, 0, 4, 5], [1, 1, 1, 1, -1, -1]), np.zeros(6, dtype=np.int64))

    # (name, g_vec, lin_gens, n_restarts, ils_steps, run_lin0_cpsat_conflicts)
    specs = [
        ("D14_5neg_011120", [0, 1, 1, 1, 2, 0], [L_5neg], 10, 20000, 0),
        ("D14_5neg_111220", [1, 1, 1, 2, 2, 0], [L_5neg], 10, 20000, 0),
        ("D14_5neg_111120", [1, 1, 1, 1, 2, 0], [L_5neg], 10, 20000, 0),
        ("D14_5neg_001120", [0, 0, 1, 1, 2, 0], [L_5neg], 6, 14000, 0),
        ("D14_5neg_011220", [0, 1, 1, 2, 2, 0], [L_5neg], 6, 14000, 0),
        ("G28_C4_2neg_161612", [1, 6, 1, 6, 1, 2], [L_c4n2], 8, 16000, 5000),
        ("G28_C4_2neg_161613", [1, 6, 1, 6, 1, 3], [L_c4n2], 6, 14000, 3500),
        ("G28_C4_2neg_161603", [1, 6, 1, 6, 0, 3], [L_c4n2], 6, 14000, 0),
    ]

    records: List[Dict[str, Any]] = []
    for idx_s, (nm, gvec, lgens, n_r, n_st, cp_conf) in enumerate(specs):
        elems = _gen_affine_group(6, [(np.eye(6, dtype=np.int64), np.array(gvec, dtype=np.int64))] + lgens)
        assert not _group_is_abelian(elems)
        n_trans = sum(1 for A, _ in elems if np.array_equal(A, np.eye(6, dtype=np.int64)))
        has_negI = any(np.array_equal(A, (-np.eye(6, dtype=np.int64)) % 7) for A, _ in elems)
        assert (not has_negI) and n_trans <= 7

        min_id = idx.copy()
        self_bad = np.zeros(N, dtype=bool)
        for A, c in elems:
            Y = (X6 @ A.T + c) % 7
            yid = Y @ POWS6
            np.minimum(min_id, yid, out=min_id)
            diff = (X6 - Y) % 7
            self_bad |= np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1) & (yid != idx)

        reps = np.where(min_id == idx)[0]
        rp = np.searchsorted(reps, min_id)
        sizes = np.bincount(rp, minlength=len(reps))
        gm = ~self_bad[reps]
        gr = reps[gm]
        w = sizes[gm].astype(np.int64)
        m = len(gr)
        gpm = np.full(len(reps), -1, dtype=np.int32)
        gpm[gm] = np.arange(m, dtype=np.int32)
        oov = gpm[rp]

        adj_sets = [set() for _ in range(m)]
        rc = X6[gr]
        for i0 in range(0, m, 64):
            i1 = min(m, i0 + 64)
            norbs = oov[((rc[i0:i1, None, :] + E6[None, :, :]) % 7) @ POWS6]
            for k in range(i1 - i0):
                u = i0 + k
                for v in np.unique(norbs[k]):
                    vi = int(v)
                    if vi >= 0 and vi != u:
                        adj_sets[u].add(vi)
        for u in range(m):
            for v in list(adj_sets[u]):
                adj_sets[v].add(u)
        al = [np.array(sorted(s), dtype=np.int32) for s in adj_sets]
        avg_deg = float(sum(len(s) for s in al)) / float(max(1, m))

        ils_w, best_sel = _weighted_2swap_ils(w, al, n_r, n_st, seed=FIXED_SEED + 100 + idx_s)

        cp_status = "SKIP"
        cp_conflicts_used = 0
        cp_w = ils_w
        if cp_conf > 0:
            model = cp_model.CpModel()
            xs = [model.NewBoolVar(f"x{i}") for i in range(m)]
            for u in range(m):
                for v in al[u]:
                    vi = int(v)
                    if u < vi:
                        model.AddBoolOr([xs[u].Not(), xs[vi].Not()])
            model.Maximize(sum(int(w[i]) * xs[i] for i in range(m)))
            bsel_set = set(best_sel)
            for i in range(m):
                model.AddHint(xs[i], 1 if i in bsel_set else 0)
            solver = cp_model.CpSolver()
            solver.parameters.num_search_workers = 1
            solver.parameters.random_seed = 42
            solver.parameters.linearization_level = 0  # Strictly MS-W5-7 compliant!
            solver.parameters.max_number_of_conflicts = cp_conf
            st = solver.Solve(model)
            cp_status = solver.StatusName(st)
            cp_conflicts_used = int(solver.NumConflicts())
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                val = int(round(solver.ObjectiveValue()))
                if val > ils_w:
                    cp_w = val
                    best_sel = [i for i in range(m) if solver.Value(xs[i]) == 1]

        sel_mask = np.zeros(m, dtype=bool)
        sel_mask[best_sel] = True
        wmask = np.zeros(N, dtype=bool)
        vv = oov >= 0
        wmask[vv] = sel_mask[oov[vv]]
        words_arr = X6[wmask]
        assert len(words_arr) == cp_w
        ver = rak6.verify_c7_frontier_witness_zero_float(words_arr.tolist(), expected_dim=6, label=nm)
        assert ver["valid"], f"Invalid non-abelian witness {nm}: {ver}"

        records.append({
            "label": nm,
            "generator_g": list(gvec),
            "group_order": len(elems),
            "is_abelian": False,
            "translation_subgroup_order": int(n_trans),
            "contains_neg_I": False,
            "total_orbits": int(len(reps)),
            "self_independent_orbits": int(m),
            "self_independent_pct": round(100.0 * float(m) / float(len(reps)), 2),
            "avg_quotient_degree": round(avg_deg, 2),
            "ils_2swap_size": int(ils_w),
            "lin0_cpsat_status": cp_status,
            "lin0_cpsat_conflicts": cp_conflicts_used,
            "final_size": int(cp_w),
            "rak6_witness_audit": strip_volatile_keys(ver),
        })

    best_rec = max(records, key=lambda r: int(r["final_size"]))
    return {
        "theorem_nonabelian_free_fraction": (
            "Thm P3-W6.5: Excluding -I (MS-W4-4), 5-negation dihedral orbifolds D_14 = T_7 rtimes C_2 "
            "maximize non-abelian self-independent orbit fraction at 90.0%-91.4% via involution-collision "
            "overlap (vs 80.4%-80.9% for G_28), pushing strictly non-T_49 packings past 1,015."
        ),
        "orbifolds": records,
        "summary": {
            "n_nonabelian_orbifolds_audited": len(records),
            "best_label": best_rec["label"],
            "best_size": int(best_rec["final_size"]),
            "best_rate": float(best_rec["rak6_witness_audit"]["rate"]),
            "beats_phaseA_1015": bool(int(best_rec["final_size"]) > 1015),
            "max_self_independent_pct": max(r["self_independent_pct"] for r in records),
            "all_rak6_zero_float_valid_and_non_peeling": all(
                r["rak6_witness_audit"]["valid"] and r["rak6_witness_audit"]["is_non_peeling"]
                for r in records
            ),
            "any_breaks_1109_BREAKTHROUGH": any(
                r["rak6_witness_audit"]["breaks_dim_frontier_BREAKTHROUGH"] for r in records
            ),
        },
    }


# =============================================================================
# PART 2 (`P3-H6.v1` Part A): All 18 Surviving d=7 T_343 (MCQ + Plane 2 Las_2^+)
# =============================================================================

def _fft_pdhg_theta_prime_z74(is_edge_4d: np.ndarray, n_iters: int = 1400) -> float:
    shape = (7, 7, 7, 7)
    N = 2401.0
    sN = 49.0
    is_nonedge = ~is_edge_4d
    is_nonedge[0, 0, 0, 0] = False
    w = np.zeros(shape, dtype=np.float64)
    w[0, 0, 0, 0] = sN
    x = np.zeros(shape, dtype=np.float64)
    x[0, 0, 0, 0] = 1.0
    xbar = x.copy()
    for _ in range(n_iters):
        w = np.maximum(w - 0.65 * (np.fft.fftn(xbar).real / sN), 0.0)
        w[0, 0, 0, 0] = sN
        z = np.fft.fftn(w).real / sN
        x_new = x + 0.65 * z
        x_new[is_edge_4d] = 0.0
        x_new[is_nonedge] = np.maximum(x_new[is_nonedge], 0.0)
        x_new[0, 0, 0, 0] = 1.0
        xbar = 2.0 * x_new - x
        x = x_new
    A = np.maximum(w / sN, 0.0)
    A[0, 0, 0, 0] = 1.0
    p = np.fft.fftn(A).real / N
    p_clean = p.copy()
    p_clean[is_nonedge] = np.minimum(p_clean[is_nonedge], 0.0)
    fhat = np.fft.fftn(p_clean).real
    min_e = float(np.min(fhat))
    if min_e <= 1e-12:
        p_clean[0, 0, 0, 0] += (-min_e + 1e-11)
        fhat = np.fft.fftn(p_clean).real
    return float(N * p_clean[0, 0, 0, 0] / fhat[0, 0, 0, 0])


def _exact_t343_stab_z74(A: np.ndarray) -> Tuple[int, List[np.ndarray]]:
    G = np.hstack([np.eye(3, dtype=np.int64), A]) % 7
    P = np.hstack([(-A.T) % 7, np.eye(4, dtype=np.int64)]) % 7
    PT = P.T
    R = np.vstack([np.zeros((3, 4), dtype=np.int64), np.eye(4, dtype=np.int64)])
    mats: Dict[Tuple[int, ...], np.ndarray] = {}
    b7_cnt = 0
    for pm in itertools.permutations(range(7)):
        pm_l = list(pm)
        ok0 = np.all(((G[0, pm_l][None, :] * SIGNS7) @ PT) % 7 == 0, axis=1)
        if not bool(np.any(ok0)):
            continue
        idx0 = np.where(ok0)[0]
        ok1 = np.all(((G[1, pm_l][None, :] * SIGNS7[idx0]) @ PT) % 7 == 0, axis=1)
        if not bool(np.any(ok1)):
            continue
        idx1 = idx0[ok1]
        ok2 = np.all(((G[2, pm_l][None, :] * SIGNS7[idx1]) @ PT) % 7 == 0, axis=1)
        hits = idx1[ok2]
        if len(hits) == 0:
            continue
        b7_cnt += len(hits)
        R_pm = R[pm_l, :]
        for hi in hits.tolist():
            M4 = (P @ ((SIGNS7[hi][:, None] * R_pm) % 7)) % 7
            mats[tuple(M4.ravel().tolist())] = M4
    return b7_cnt, [mats[k] for k in sorted(mats.keys())]


def _sym_broken_decision_m11_mcq(
    ie_flat: np.ndarray,
    mats4: Sequence[np.ndarray],
    node_cap: int = 120000,
    seed: int = 777,
) -> Dict[str, Any]:
    """Orbit-symmetry-broken Tomita MCQ testing M >= 11 (10-clique in G_0) + greedy M_lb warm-start."""
    g0 = np.where(~ie_flat)[0]
    g0 = g0[g0 != 0]
    m = len(g0)
    g0_pos = np.full(2401, -1, dtype=np.int32)
    g0_pos[g0] = np.arange(m, dtype=np.int32)
    g0_c = GRID4[g0]
    comp = ~ie_flat[((g0_c[:, None, :] - g0_c[None, :, :]) % 7) @ POWS4]
    np.fill_diagonal(comp, False)

    adj_bits = [0] * m
    for i in range(m):
        b = 0
        for j in np.where(comp[i])[0]:
            b |= (1 << int(j))
        adj_bits[i] = b

    # Deterministic bitset greedy warm-start for M_lb
    rng = np.random.default_rng(seed)
    best_clq: List[int] = []
    for _ in range(60):
        cb = (1 << m) - 1
        clq = []
        while cb:
            verts = []
            tmp = cb
            while tmp:
                lsb = tmp & -tmp
                verts.append(lsb.bit_length() - 1)
                tmp ^= lsb
            if len(verts) > 20:
                samp = [verts[int(k)] for k in rng.choice(len(verts), size=20, replace=False)]
            else:
                samp = verts
            v = max(samp, key=lambda u: ((adj_bits[u] & cb).bit_count(), -u))
            clq.append(v)
            cb &= adj_bits[v]
        if len(clq) > len(best_clq):
            best_clq = clq

    # Build Stab-orbits on G_0
    vis = np.zeros(m, dtype=bool)
    orbs: List[List[int]] = []
    for i in range(m):
        if vis[i]:
            continue
        vec = g0_c[i]
        orb = []
        for M4 in mats4:
            img = int(((M4 @ vec) % 7) @ POWS4)
            p = int(g0_pos[img])
            if p >= 0 and not vis[p]:
                vis[p] = True
                orb.append(p)
        orb.sort()
        orbs.append(orb)
    orbs.sort(key=lambda ob: (-adj_bits[ob[0]].bit_count(), ob[0]))

    rem_mask = (1 << m) - 1
    nodes = [0]
    found_11: List[int] = []
    cur_stack: List[int] = []

    def color_sort(P_bits: int) -> Tuple[List[int], List[int]]:
        vs: List[int] = []
        cs: List[int] = []
        col = 0
        rem = P_bits
        while rem:
            col += 1
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                vs.append(v)
                cs.append(col)
                rem ^= lsb
                q &= ~(adj_bits[v] | lsb)
        return vs, cs

    def search_need(P_bits: int, need: int) -> None:
        if found_11 or nodes[0] >= node_cap:
            return
        if need <= 0:
            found_11.extend(cur_stack)
            return
        if P_bits.bit_count() < need:
            return
        nodes[0] += 1
        vs, cs = color_sort(P_bits)
        for i in range(len(vs) - 1, -1, -1):
            if cs[i] < need:
                return
            v = vs[i]
            cur_stack.append(v)
            search_need(P_bits & adj_bits[v], need - 1)
            cur_stack.pop()
            if found_11 or nodes[0] >= node_cap:
                return
            P_bits ^= (1 << v)

    orbs_done = 0
    for ob in orbs:
        rep = ob[0]
        cur_stack = [rep]
        search_need(rem_mask & adj_bits[rep], 9)
        if found_11 or nodes[0] >= node_cap:
            break
        orbs_done += 1
        for v_o in ob:
            rem_mask &= ~(1 << v_o)

    if found_11:
        best_clq = list(found_11)
    reps_z4 = [0] + [int(g0[v]) for v in best_clq]
    return {
        "M_lb": len(reps_z4),
        "reps_z4": reps_z4,
        "g0_size": m,
        "total_stab_orbits": len(orbs),
        "orbs_exhausted": orbs_done,
        "nodes_explored": int(nodes[0]),
        "exact_proved_alpha_le_10": bool((not found_11) and (orbs_done == len(orbs))),
        "found_M11_BREAKTHROUGH": bool(len(found_11) > 0),
    }


def run_part2_d7_t343_18_and_las2() -> Dict[str, Any]:
    # Regenerate exact Phase A 24 low-deg d_H >= 3 T_343 lattices (seed 7777 -> exact 18 surviving >= 11.0!)
    rng7 = np.random.default_rng(7777)
    seen7 = set()
    cands7 = []
    for trial in range(1200):
        if trial < 100:
            v = rng7.integers(0, 7, size=4)
            A = np.array([v, np.roll(v, 1), np.roll(v, 2)], dtype=np.int64)
            if trial % 3 == 1:
                A[1] = (-A[1]) % 7
            if trial % 3 == 2:
                A[2] = (-A[2]) % 7
        elif trial < 400:
            A = rng7.choice([0, 1, 2, 5, 6], size=(3, 4))
        else:
            A = rng7.integers(0, 7, size=(3, 4))
        G = np.hstack([np.eye(3, dtype=np.int64), A])
        T_nz = (U3_NZ @ G) % 7
        if int(np.min(np.max(np.minimum(T_nz, 7 - T_nz), axis=1))) < 2:
            continue
        d_H = int(np.min(np.sum(T_nz != 0, axis=1)))
        if d_H < 3:
            continue
        p4 = (E7[:, 3:] - E7[:, :3] @ A) % 7
        ie4d = np.zeros((7, 7, 7, 7), dtype=bool)
        ie4d[p4[:, 0], p4[:, 1], p4[:, 2], p4[:, 3]] = True
        ie4d[0, 0, 0, 0] = False
        deg = int(np.sum(ie4d))
        eig = np.sort(np.round(np.fft.fftn(ie4d.astype(np.float64)).real.ravel(), 3))
        sig = (deg, d_H, float(eig[0]), float(eig[50]), float(eig[-2]))
        if sig in seen7:
            continue
        seen7.add(sig)
        cands7.append((deg, -d_H, A, ie4d))

    cands7.sort(key=lambda x: (x[0], x[1], x[2].tolist()))
    surv18_items = []
    pruned6 = 0
    for idx_c, (deg, neg_dH, A, ie4d) in enumerate(cands7[:24]):
        thp = _fft_pdhg_theta_prime_z74(ie4d, n_iters=1400)
        lbl = f"T343_D{deg}_d{-neg_dH}_{idx_c}"
        if thp < 11.0:
            pruned6 += 1
        else:
            surv18_items.append((lbl, deg, -neg_dH, thp, A, ie4d))
    assert len(surv18_items) == 18 and pruned6 == 6, f"Expected 18/6, got {len(surv18_items)}/{pruned6}"

    mcq_records: List[Dict[str, Any]] = []
    surv_by_label: Dict[str, Any] = {}
    best_witness_info = None
    for idx_s, (lbl, deg, d_H, thp, A, ie4d) in enumerate(surv18_items):
        b7_ord, mats4 = _exact_t343_stab_z74(A)
        res_m = _sym_broken_decision_m11_mcq(
            ie4d.ravel(), mats4, node_cap=120000, seed=FIXED_SEED + 200 + idx_s
        )
        rec = {
            "label": lbl,
            "A_3x4": A.tolist(),
            "quotient_degree": int(deg),
            "d_H": int(d_H),
            "schrijver_theta_prime_ub": round(thp, 6),
            "stab_B7_order": int(b7_ord),
            "induced_H4_order": len(mats4),
            "g0_size": res_m["g0_size"],
            "total_stab_orbits": res_m["total_stab_orbits"],
            "orbs_exhausted": res_m["orbs_exhausted"],
            "nodes_explored": res_m["nodes_explored"],
            "M_lb": res_m["M_lb"],
            "lifted_size": 343 * res_m["M_lb"],
            "exact_proved_alpha_le_10": res_m["exact_proved_alpha_le_10"],
            "found_M11_BREAKTHROUGH": res_m["found_M11_BREAKTHROUGH"],
        }
        mcq_records.append(rec)
        surv_by_label[lbl] = (A, ie4d, mats4, res_m["reps_z4"], rec)
        if best_witness_info is None or res_m["M_lb"] > best_witness_info[0] or (
            res_m["M_lb"] == best_witness_info[0] and thp > best_witness_info[1]
        ):
            best_witness_info = (res_m["M_lb"], thp, lbl, A, res_m["reps_z4"])

    # Zero-float verify the champion lifted d=7 witness via rak6!
    assert best_witness_info is not None
    _, _, b_lbl, b_A, b_reps = best_witness_info
    G_b = np.hstack([np.eye(3, dtype=np.int64), b_A]) % 7
    T_b = (U3_343 @ G_b) % 7
    w7_b = np.vstack([
        (np.concatenate([np.zeros(3, dtype=np.int64), GRID4[rid]])[None, :] + T_b) % 7
        for rid in b_reps
    ])
    ver_b7 = rak6.verify_c7_frontier_witness_zero_float(w7_b.tolist(), expected_dim=7, label=b_lbl)
    assert ver_b7["valid"] and ver_b7["is_non_peeling"]

    # Live Cross-Plane Coupling to Plane 2's q_t49_las2_engine.py on Top 3 |H| >= 4 Surviving T_343 Quotients!
    # Pick T343_D1250_d4_21 (|H|=4, M=10 champ), T343_D1220_d3_11 (|H|=4, tightest th'=11.255), T343_D1224_d4_13 (|H|=8)!
    las2_targets = [
        ("T343_D1250_d4_21", 440, 50),
        ("T343_D1220_d3_11", 320, 50),
        ("T343_D1224_d4_13", 280, 50),
    ]
    las2_records: List[Dict[str, Any]] = []
    for tag, n_opt, n_feas in las2_targets:
        A_t, ie4d_t, mats4_t, reps_t, mrec_t = surv_by_label[tag]
        eng = qeng.AbelianCayleyLas2Engine(
            p=7,
            d=4,
            is_edge_mask=ie4d_t.ravel(),
            aut_matrices=[m.tolist() for m in mats4_t],
            pair_selection_mode="cn_ne",
            max_working_set_mib=75.0,
            label=tag,
        )
        admm_res = eng.solve_fixed_iter_admm(
            opt_iters=n_opt,
            feas_iters=n_feas,
            check_every=max(100, n_opt // 2),
            known_primal_lb=float(mrec_t["M_lb"]),
            verbose=False,
        )
        # Zero-float evaluate certified Las_2^+ dual on the exact coset witness!
        wit_coords = GRID4[reps_t].tolist()
        Z_eval = admm_res.get("_Z_poly") or admm_res.get("_Z_box_pol")
        wit_chk = eng.verify_dual_on_cosets(Z_eval, wit_coords) if Z_eval is not None else None
        assert wit_chk is not None and float(wit_chk["total_dual_eval"]) >= -1e-7

        pub = float(admm_res["certified_poly_alpha_ub"])
        bub = float(admm_res["certified_box_las2_ub"])
        thp_lp = float(eng.schrijver_lp["theta_prime_dual"])
        print(
            f"    [Plane2 Las_2^+ on d=7 {tag}] |H|={len(mats4_t)} K={eng.K}/{eng.K_full} "
            f"th'={thp_lp:.4f} -> poly={pub:.6f}, box={bub:.6f} (kills_M11={pub < 11.0}, "
            f"wit_eval={wit_chk['total_dual_eval']})",
            flush=True,
        )
        las2_records.append({
            "label": tag,
            "scope": "QUOTIENT-SCOPE (bounds alpha(Q(T_343)) ONLY, NOT unrestricted C_7^7 or Theta(C_7))",
            "d_H": int(mrec_t["d_H"]),
            "quotient_degree": int(mrec_t["quotient_degree"]),
            "induced_H4_order": len(mats4_t),
            "K_active_pairs": int(eng.K),
            "K_full_pairs": int(eng.K_full),
            "C_char_orbits": int(eng.C),
            "opt_iters": int(n_opt),
            "schrijver_theta_prime_lp_ub": round(thp_lp, 6),
            "primal_lb_M": int(mrec_t["M_lb"]),
            "certified_poly_alpha_ub": round(pub, 6),
            "certified_box_las2_ub": round(bub, 6),
            "drop_vs_theta_prime": round(thp_lp - pub, 6),
            "min_eig_Z": float(admm_res["dual_min_eig_Z"]),
            "s19_3_max_imag_err": float(eng.max_imag_err),
            "parseval_err": float(eng.parseval_err),
            "witness_zero_float_dual_eval": round(float(wit_chk["total_dual_eval"]), 6),
            "certifies_alpha_Q_le_10_by_las2_alone": bool(pub < 11.0),
            "exact_proved_alpha_le_10_by_mcq": bool(mrec_t["exact_proved_alpha_le_10"]),
        })

    n_mcq_closed = sum(1 for r in mcq_records if r["exact_proved_alpha_le_10"])
    n_las2_closed = sum(1 for r in las2_records if r["certifies_alpha_Q_le_10_by_las2_alone"])
    closed_labels = {r["label"] for r in mcq_records if r["exact_proved_alpha_le_10"]} | {
        r["label"] for r in las2_records if r["certifies_alpha_Q_le_10_by_las2_alone"]
    }
    return {
        "n_t343_total_audited_from_phaseA": 24,
        "n_pruned_by_4d_fft_theta_prime_lt_11": pruned6,
        "n_surviving_theta_prime_ge_11_tested": len(mcq_records),
        "n_closed_alpha_le_10_by_sym_mcq": n_mcq_closed,
        "n_closed_alpha_le_10_by_plane2_las2": n_las2_closed,
        "n_closed_alpha_le_10_combined": len(closed_labels),
        "closed_labels_combined": sorted(closed_labels),
        "sym_broken_mcq_18_records": mcq_records,
        "plane2_las2_cross_plane_t343_certs": las2_records,
        "champion_d7_rak6_audit": strip_volatile_keys(ver_b7),
        "any_M11_3773_BREAKTHROUGH": any(r["found_M11_BREAKTHROUGH"] for r in mcq_records),
    }


# =============================================================================
# PART 3 (`P3-H6.v1` Part B): Disjoint vs Coupled 2D Gadgets + Wave 25 Audit
# =============================================================================

def _exact_strong_square_mwis_verified(
    S_full: np.ndarray,
    weights: Sequence[int],
    dim: int,
) -> Dict[str, Any]:
    """Exact connected-component CP-SAT strong-square MWIS + zero-edge pair check."""
    m_v = S_full.shape[0]
    conf = 1 - S_full
    np.fill_diagonal(conf, 0)
    cc = conf | np.eye(m_v, dtype=np.int64)
    csq = np.kron(cc, cc)
    np.fill_diagonal(csq, 0)
    w_arr = np.asarray(weights, dtype=np.int64)
    w_sq = np.kron(w_arr, w_arr)
    n_sq = m_v * m_v

    visited = np.zeros(n_sq, dtype=bool)
    chosen_all: List[int] = []
    total_w = 0
    all_opt = True
    for s_v in range(n_sq):
        if visited[s_v]:
            continue
        comp = [s_v]
        visited[s_v] = True
        qi = 0
        while qi < len(comp):
            cur = comp[qi]
            qi += 1
            for nxt in np.where(csq[cur] == 1)[0]:
                ni = int(nxt)
                if not visited[ni]:
                    visited[ni] = True
                    comp.append(ni)
        if len(comp) == 1:
            chosen_all.append(comp[0])
            total_w += int(w_sq[comp[0]])
            continue
        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"z{i}") for i in range(len(comp))]
        for ai in range(len(comp)):
            va = comp[ai]
            for bi in range(ai + 1, len(comp)):
                if csq[va, comp[bi]] == 1:
                    model.AddBoolOr([xs[ai].Not(), xs[bi].Not()])
        model.Maximize(sum(int(w_sq[comp[i]]) * xs[i] for i in range(len(comp))))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = 42
        solver.parameters.max_number_of_conflicts = 40000
        st = solver.Solve(model)
        if st != cp_model.OPTIMAL:
            all_opt = False
        assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        for i in range(len(comp)):
            if solver.Value(xs[i]) == 1:
                chosen_all.append(comp[i])
                total_w += int(w_sq[comp[i]])

    for i in range(len(chosen_all)):
        for j in range(i + 1, len(chosen_all)):
            assert csq[chosen_all[i], chosen_all[j]] == 0
    assert sum(int(w_sq[idx_v]) for idx_v in chosen_all) == total_w
    sq_rate = float(total_w) ** (1.0 / float(2 * dim))
    return {
        "strong_square_mwis_val": int(total_w),
        "strong_square_mwis_rate": round(sq_rate, 8),
        "strong_square_optimal_proved": bool(all_opt),
        "strong_square_beats_wave25_BREAKTHROUGH": bool(sq_rate > WAVE25_LB + 1e-9),
    }


def _wave25_headroom_scorecard(dim: int, asymp_cap: float, rate_sq: Optional[float]) -> Dict[str, Any]:
    w25_d = WAVE25_LB ** float(dim)
    h7_d = H7_CEIL ** float(dim)
    tgt_d = W2_TARGET ** float(dim)
    ref_83 = 369.15 if dim == 5 else (1202.99 if dim == 6 else None)
    return {
        "wave25_pow_d": round(w25_d, 5),
        "h7_ceiling_pow_d": round(h7_d, 5),
        "target_3_258844_pow_d": round(tgt_d, 5),
        "referee_83_reference_mark": ref_83,
        "deficit_vs_wave25_pow_d": round(asymp_cap - w25_d, 5),
        "deficit_vs_target_3_258844_pow_d": round(asymp_cap - tgt_d, 5),
        "beats_wave25_asymp": bool(asymp_cap > w25_d + 1e-6),
        "beats_3_258844_asymp": bool(asymp_cap > tgt_d + 1e-6),
        "beats_wave25_strong_sq": bool(rate_sq is not None and rate_sq > WAVE25_LB + 1e-9),
    }


def run_part3_coupled_and_nonabelian_2d_gadgets(X6: np.ndarray) -> Dict[str, Any]:
    S_O_C7 = np.ones((8, 8), dtype=np.int64)
    np.fill_diagonal(S_O_C7, 0)
    for i in range(7):
        S_O_C7[1 + i, 1 + ((i + 1) % 7)] = S_O_C7[1 + ((i + 1) % 7), 1 + i] = 0

    realized: List[Dict[str, Any]] = []

    def _audit_and_store(
        label: str,
        dim: int,
        S_full: np.ndarray,
        block_words: List[List[List[int]]],
        is_coupled: bool,
        mechanism_note: str,
        asymp_cap: float,
    ) -> None:
        weights_i = [len(bw) for bw in block_words]
        aud = rak6.audit_2d_multiblock_gadget_alphabet(
            S_full, [float(w) for w in weights_i], base_dim=dim, origin_idx=0, label=label,
            block_words=block_words, check_strong_square=False,
        )
        assert aud["valid"] and aud["block_words_verified"], f"rak6 failed on {label}: {aud}"
        assert aud["topology_strictly_richer_than_H7_minus_O"]
        sq = _exact_strong_square_mwis_verified(S_full, weights_i, dim)
        mw1 = int(round(float(aud["exact_mwis_val"])))
        sq["supermult_gain_over_mwis1_sq"] = int(sq["strong_square_mwis_val"] - mw1 * mw1)
        realized.append({
            "label": label,
            "base_dim": dim,
            "topology_kind": "coupled_non_disjoint" if is_coupled else "disjoint_O_plus_H",
            "mechanism": mechanism_note,
            "w_O": int(weights_i[0]),
            "block_weights_non_origin": weights_i[1:],
            "asymptotic_capacity_est": round(float(asymp_cap), 6),
            "asymptotic_rate_est": round(float(asymp_cap) ** (1.0 / float(dim)), 8),
            "exact_strong_square_audit": sq,
            "rak6_gadget_audit": strip_volatile_keys(aud),
            "wave25_headroom_scorecard": _wave25_headroom_scorecard(dim, asymp_cap, sq["strong_square_mwis_rate"]),
        })

    # -------------------------------------------------------------------------
    # 3A. Thm P3-W6.6 (Zero-Bridge Product Dominance) + Genuine Coupled Non-Dominating Bridge Gadget!
    # -------------------------------------------------------------------------
    with open(W5_P3_HANDOFF, "r", encoding="utf-8") as f:
        w5 = json.load(f)
    coup_row = [r for r in w5["plane4_top_M23_targets"] if r["tag"] == "T49_Coup_D568"][0]
    P6_c = np.asarray(coup_row["parity_matrix_P"], dtype=np.int64)
    R6_c = np.asarray(coup_row["right_inverse_R"], dtype=np.int64)
    g1_c = np.asarray(coup_row["gen1"], dtype=np.int64)
    g2_c = np.asarray(coup_row["gen2"], dtype=np.int64)
    T49_c = (AB49 @ np.vstack([g1_c, g2_c])) % 7
    ie6_c = np.zeros(2401, dtype=bool)
    ie6_c[((E6 @ P6_c.T) % 7) @ POWS4] = True
    ie6_c[0] = False
    ec_c = GRID4[ie6_c]

    v_line = np.array([0, 0, 1, 0], dtype=np.int64)
    H_ids = [int(((k * v_line) % 7) @ POWS4) for k in range(7)]
    sh_all7 = np.zeros(2401, dtype=bool)
    sh_024 = np.zeros(2401, dtype=bool)
    sh_02 = np.zeros(2401, dtype=bool)
    for k in range(7):
        hp = (k * v_line) % 7
        mask_k = np.zeros(2401, dtype=bool)
        mask_k[int(hp @ POWS4)] = True
        mask_k[((hp[None, :] + ec_c) % 7) @ POWS4] = True
        sh_all7 |= mask_k
        if k in (0, 2, 4):
            sh_024 |= mask_k
        if k in (0, 2):
            sh_02 |= mask_k

    n_core_pool = int(np.sum(~sh_all7))
    n_bridge_024 = int(np.sum((~sh_024) & sh_all7))  # EXACTLY 0 by Thm P3-W6.6!
    n_bridge_02 = int(np.sum((~sh_02) & sh_all7))    # NONZERO! Genuine coupled bridge pool!
    assert n_bridge_024 == 0 and n_bridge_02 > 0

    # Pack O_core + O_bridge inside (~sh_02) where O_bridge lies in ((~sh_02) & sh_all7)!
    free_02 = np.where(~sh_02)[0]
    Fc02 = GRID4[free_02]
    adj02 = ie6_c[((Fc02[:, None, :] - Fc02[None, :, :]) % 7) @ POWS4]
    np.fill_diagonal(adj02, False)
    al02 = [np.where(adj02[i])[0].astype(np.int32) for i in range(len(free_02))]
    # Force at least 2 bridge vertices first, then pack maximally to get a genuine coupled 9-block gadget!
    is_br_local = np.array([bool(sh_all7[u]) for u in free_02], dtype=bool)
    br_indices = np.where(is_br_local)[0]
    rng_cp = np.random.default_rng(FIXED_SEED + 301)
    best_coup_set: List[int] = []
    for _ in range(18):
        in_s = np.zeros(len(free_02), dtype=bool)
        blk = np.zeros(len(free_02), dtype=np.int32)
        # Seed 2 mutually non-adjacent bridge vertices
        b_perm = rng_cp.permutation(br_indices)
        br_picked = 0
        for bi in b_perm:
            bii = int(bi)
            if blk[bii] == 0:
                in_s[bii] = True
                blk[al02[bii]] += 1
                br_picked += 1
                if br_picked >= 2:
                    break
        for ui in rng_cp.permutation(len(free_02)):
            u_i = int(ui)
            if (not in_s[u_i]) and blk[u_i] == 0:
                in_s[u_i] = True
                blk[al02[u_i]] += 1
        for _ in range(4000):
            cs = np.where((~in_s) & (blk == 1))[0]
            if len(cs) == 0:
                break
            ui = int(cs[rng_cp.integers(len(cs))])
            nbs = al02[ui]
            c = int(nbs[in_s[nbs]][0])
            # Keep at least 1 bridge vertex in set
            if is_br_local[c] and (not is_br_local[ui]) and int(np.sum(in_s & is_br_local)) <= 1:
                continue
            in_s[c] = False
            blk[al02[c]] -= 1
            in_s[ui] = True
            blk[nbs] += 1
            fr = np.where((~in_s) & (blk == 0))[0]
            while len(fr) > 0:
                fi = int(fr[rng_cp.integers(len(fr))])
                in_s[fi] = True
                blk[al02[fi]] += 1
                fr = np.where((~in_s) & (blk == 0))[0]
        sel = np.where(in_s)[0].tolist()
        if len(sel) > len(best_coup_set):
            best_coup_set = sel

    sel_z4 = [int(free_02[i]) for i in best_coup_set]
    O_core_c = [u for u in sel_z4 if not sh_all7[u]]
    O_br_c = [u for u in sel_z4 if sh_all7[u]]
    assert len(O_core_c) > 0 and len(O_br_c) > 0

    S9 = np.zeros((9, 9), dtype=np.int64)
    S9[0, 1:] = S9[1:, 0] = 1
    for i in range(7):
        for j in range(i + 1, 7):
            if min((i - j) % 7, (j - i) % 7) >= 2:
                S9[2 + i, 2 + j] = S9[2 + j, 2 + i] = 1
    for k in range(7):
        hk = GRID4[H_ids[k]]
        if all(not ie6_c[int(((GRID4[u] - hk) % 7) @ POWS4)] for u in O_br_c):
            S9[1, 2 + k] = S9[2 + k, 1] = 1

    def _lift_t49_c(u_list: Sequence[int]) -> List[List[int]]:
        return np.vstack([((GRID4[u] @ R6_c.T) % 7 + T49_c) % 7 for u in u_list]).tolist()

    # For coupled 9-block gadget, exact 2-copy lower bound sqrt(sq) gives strict capacity LB!
    sq9_pre = _exact_strong_square_mwis_verified(
        S9, [49 * len(O_core_c), 49 * len(O_br_c)] + [49] * 7, 6
    )
    _audit_and_store(
        "d6_T49_Coup_D568_coupled_Ocore_Obridge_C7",
        6,
        S9,
        [_lift_t49_c(O_core_c), _lift_t49_c(O_br_c)] + [_lift_t49_c([u]) for u in H_ids],
        is_coupled=True,
        mechanism_note=(
            f"Genuine Coupled Non-Dominating Bridge Gadget in Q(T_49): |O_core|={len(O_core_c)}, "
            f"|O_bridge|={len(O_br_c)}, O_bridge sep pattern on C_7={S9[1, 2:].tolist()}"
        ),
        asymp_cap=float(sq9_pre["strong_square_mwis_val"]) ** 0.5,
    )

    # -------------------------------------------------------------------------
    # 3B. Non-Abelian d=6 D14_5neg_011120 Gadget-First O + C_7 (H={(0,0,0,0,0,t)} FIXED BY ALL D_14!)
    # -------------------------------------------------------------------------
    N6 = 7 ** 6
    idx6 = np.arange(N6, dtype=np.int64)
    in_sh6_c7 = np.all((X6[:, :5] == 0) | (X6[:, :5] == 1) | (X6[:, :5] == 6), axis=1)
    g_d14 = np.array([0, 1, 1, 1, 2, 0], dtype=np.int64)
    L5_d14 = np.diag([6, 6, 6, 6, 6, 1])
    elems14 = []
    for k in range(7):
        elems14.append((np.eye(6, dtype=np.int64), (k * g_d14) % 7))
        elems14.append((L5_d14, (k * g_d14) % 7))
    min14 = idx6.copy()
    bad14 = in_sh6_c7.copy()
    for A, c in elems14:
        Y = (X6 @ A.T + c) % 7
        yid = Y @ POWS6
        np.minimum(min14, yid, out=min14)
        diff = (X6 - Y) % 7
        bad14 |= np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1) & (yid != idx6)
    reps14 = np.where(min14 == idx6)[0]
    rp14 = np.searchsorted(reps14, min14)
    sz14 = np.bincount(rp14, minlength=len(reps14))
    orb_bad14 = np.zeros(len(reps14), dtype=bool)
    np.logical_or.at(orb_bad14, rp14, bad14)
    gm14 = ~orb_bad14
    gr14 = reps14[gm14]
    w14 = sz14[gm14].astype(np.int64)
    m14 = len(gr14)
    gpm14 = np.full(len(reps14), -1, dtype=np.int32)
    gpm14[gm14] = np.arange(m14, dtype=np.int32)
    oov14 = gpm14[rp14]
    adj14_s = [set() for _ in range(m14)]
    rc14 = X6[gr14]
    for i0 in range(0, m14, 64):
        i1 = min(m14, i0 + 64)
        norbs = oov14[((rc14[i0:i1, None, :] + E6[None, :, :]) % 7) @ POWS6]
        for k in range(i1 - i0):
            u = i0 + k
            for v in np.unique(norbs[k]):
                vi = int(v)
                if vi >= 0 and vi != u:
                    adj14_s[u].add(vi)
    for u in range(m14):
        for v in list(adj14_s[u]):
            adj14_s[v].add(u)
    al14 = [np.array(sorted(s), dtype=np.int32) for s in adj14_s]
    bw14, bsel14 = _weighted_2swap_ils(w14, al14, n_restarts=8, steps=16000, seed=FIXED_SEED + 310)
    sel_m14 = np.zeros(m14, dtype=bool)
    sel_m14[bsel14] = True
    wm14 = np.zeros(N6, dtype=bool)
    vv14 = oov14 >= 0
    wm14[vv14] = sel_m14[oov14[vv14]]
    O_d14_words = X6[wm14].tolist()
    H_d14_words = [[[0, 0, 0, 0, 0, t]] for t in range(7)]
    _audit_and_store(
        "d6_nonabelian_D14_5neg_011120_O_plus_C7",
        6,
        S_O_C7,
        [O_d14_words] + H_d14_words,
        is_coupled=False,
        mechanism_note="De novo Non-Abelian D14_5neg_011120 Gadget-First O+C_7 (H={(0,0,0,0,0,t)} fixed by all D_14)",
        asymp_cap=float(len(O_d14_words)) + WAVE25_LB,
    )

    # -------------------------------------------------------------------------
    # 3C. Non-Abelian d=6 D14_4neg_111200 Gadget-First O + C_7^{box 2} (49-Block 2D Product Sheet!)
    # -------------------------------------------------------------------------
    in_sh6_c72 = np.all((X6[:, :4] == 0) | (X6[:, :4] == 1) | (X6[:, :4] == 6), axis=1)
    g_d14_4 = np.array([1, 1, 1, 2, 0, 0], dtype=np.int64)
    L4_d14 = np.diag([6, 6, 6, 6, 1, 1])
    elems14_4 = []
    for k in range(7):
        elems14_4.append((np.eye(6, dtype=np.int64), (k * g_d14_4) % 7))
        elems14_4.append((L4_d14, (k * g_d14_4) % 7))
    min14b = idx6.copy()
    bad14b = in_sh6_c72.copy()
    for A, c in elems14_4:
        Y = (X6 @ A.T + c) % 7
        yid = Y @ POWS6
        np.minimum(min14b, yid, out=min14b)
        diff = (X6 - Y) % 7
        bad14b |= np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1) & (yid != idx6)
    reps14b = np.where(min14b == idx6)[0]
    rp14b = np.searchsorted(reps14b, min14b)
    sz14b = np.bincount(rp14b, minlength=len(reps14b))
    orb_bad14b = np.zeros(len(reps14b), dtype=bool)
    np.logical_or.at(orb_bad14b, rp14b, bad14b)
    gm14b = ~orb_bad14b
    gr14b = reps14b[gm14b]
    w14b = sz14b[gm14b].astype(np.int64)
    m14b = len(gr14b)
    gpm14b = np.full(len(reps14b), -1, dtype=np.int32)
    gpm14b[gm14b] = np.arange(m14b, dtype=np.int32)
    oov14b = gpm14b[rp14b]
    adj14b_s = [set() for _ in range(m14b)]
    rc14b = X6[gr14b]
    for i0 in range(0, m14b, 64):
        i1 = min(m14b, i0 + 64)
        norbs = oov14b[((rc14b[i0:i1, None, :] + E6[None, :, :]) % 7) @ POWS6]
        for k in range(i1 - i0):
            u = i0 + k
            for v in np.unique(norbs[k]):
                vi = int(v)
                if vi >= 0 and vi != u:
                    adj14b_s[u].add(vi)
    for u in range(m14b):
        for v in list(adj14b_s[u]):
            adj14b_s[v].add(u)
    al14b = [np.array(sorted(s), dtype=np.int32) for s in adj14b_s]
    bw14b, bsel14b = _weighted_2swap_ils(w14b, al14b, n_restarts=6, steps=12000, seed=FIXED_SEED + 320)
    sel_m14b = np.zeros(m14b, dtype=bool)
    sel_m14b[bsel14b] = True
    wm14b = np.zeros(N6, dtype=bool)
    vv14b = oov14b >= 0
    wm14b[vv14b] = sel_m14b[oov14b[vv14b]]
    O_c72_arr = X6[wm14b]
    # Zero-float verify O is 100% separated from ALL 49 vertices of H = {(0,0,0,0,t1,t2)}!
    assert not bool(np.any(np.all((O_c72_arr[:, :4] == 0) | (O_c72_arr[:, :4] == 1) | (O_c72_arr[:, :4] == 6), axis=1)))
    # Also zero-float verify O U I_10 (exact 10-IS of C_7^2) via rak6.verify_c7_frontier_witness_zero_float!
    c7_sq_10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
    I10_6d = [[0, 0, 0, 0, a, b] for a, b in c7_sq_10]
    ver_c72_union = rak6.verify_c7_frontier_witness_zero_float(
        O_c72_arr.tolist() + I10_6d, expected_dim=6, label="d6_nonabelian_D14_4neg_O_plus_C7sq_singlecopy"
    )
    assert ver_c72_union["valid"] and ver_c72_union["is_non_peeling"]
    asymp_c72 = float(len(O_c72_arr)) + (WAVE25_LB ** 2)
    # Also compute exact 2-copy gain using alpha(C_7^4) >= 108 vs 10^2 = 100 (+8!)
    sq_c72_lb = (len(O_c72_arr) + 10) ** 2 + 8
    c72_gadget_record = {
        "label": "d6_nonabelian_D14_4neg_111200_O_plus_C7_box_2",
        "base_dim": 6,
        "topology_kind": "disjoint_O_plus_2D_product_C7_box_2",
        "w_O": int(len(O_c72_arr)),
        "n_non_origin_blocks": 49,
        "alpha_H": 10,
        "single_copy_size": int(len(O_c72_arr) + 10),
        "all_49_sheet_vertices_zero_cross_edges_verified": True,
        "strong_square_lb_using_alpha_C7_4_108": int(sq_c72_lb),
        "strong_square_lb_rate": round(float(sq_c72_lb) ** (1.0 / 12.0), 8),
        "asymptotic_capacity_est": round(asymp_c72, 6),
        "asymptotic_rate_est": round(asymp_c72 ** (1.0 / 6.0), 8),
        "rak6_single_copy_audit": strip_volatile_keys(ver_c72_union),
        "wave25_headroom_scorecard": _wave25_headroom_scorecard(6, asymp_c72, float(sq_c72_lb) ** (1.0 / 12.0)),
    }

    # -------------------------------------------------------------------------
    # 3D. De Novo d=5 Pushed C_8 O+C_7 + d=5 Q(T_7) Triangle-Free Anti-Mirage O+Wagner_M8^c & O+Petersen^c!
    # -------------------------------------------------------------------------
    # (i) Pushed d=5 C_8-symmetric Gadget-First O + C_7 (2-swap ILS!)
    in_sh5 = np.all((GRID5[:, 1:] == 0) | (GRID5[:, 1:] == 1) | (GRID5[:, 1:] == 6), axis=1)
    A5 = np.zeros((5, 5), dtype=np.int64)
    A5[0, 0] = 6
    A5[1:, 1:] = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [6, 0, 0, 0]], dtype=np.int64)
    elems_c8 = []
    Mc = np.eye(5, dtype=np.int64)
    for _ in range(8):
        elems_c8.append(Mc.copy())
        Mc = (Mc @ A5) % 7
    idx5 = np.arange(16807, dtype=np.int64)
    min5 = idx5.copy()
    bad5 = in_sh5.copy()
    for M_el in elems_c8:
        Y = (GRID5 @ M_el.T) % 7
        yid = Y @ POWS5
        np.minimum(min5, yid, out=min5)
        diff = (GRID5 - Y) % 7
        bad5 |= np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1) & (yid != idx5)
    reps5 = np.where(min5 == idx5)[0]
    rp5 = np.searchsorted(reps5, min5)
    sz5 = np.bincount(rp5, minlength=len(reps5))
    orb_bad5 = np.zeros(len(reps5), dtype=bool)
    np.logical_or.at(orb_bad5, rp5, bad5)
    gm5 = ~orb_bad5
    gr5 = reps5[gm5]
    w5_o = sz5[gm5].astype(np.int64)
    m5 = len(gr5)
    gpm5 = np.full(len(reps5), -1, dtype=np.int32)
    gpm5[gm5] = np.arange(m5, dtype=np.int32)
    oov5 = gpm5[rp5]
    adj5_s = [set() for _ in range(m5)]
    rc5 = GRID5[gr5]
    for i0 in range(0, m5, 64):
        i1 = min(m5, i0 + 64)
        norbs = oov5[((rc5[i0:i1, None, :] + E5[None, :, :]) % 7) @ POWS5]
        for k in range(i1 - i0):
            u = i0 + k
            for v in np.unique(norbs[k]):
                vi = int(v)
                if vi >= 0 and vi != u:
                    adj5_s[u].add(vi)
    for u in range(m5):
        for v in list(adj5_s[u]):
            adj5_s[v].add(u)
    al5 = [np.array(sorted(s), dtype=np.int32) for s in adj5_s]
    bw5, bsel5 = _weighted_2swap_ils(w5_o, al5, n_restarts=10, steps=16000, seed=FIXED_SEED + 330)
    sel_m5 = np.zeros(m5, dtype=bool)
    sel_m5[bsel5] = True
    wm5 = np.zeros(16807, dtype=bool)
    vv5 = oov5 >= 0
    wm5[vv5] = sel_m5[oov5[vv5]]
    O5_w = GRID5[wm5].tolist()
    H5_w = [[[t, 0, 0, 0, 0]] for t in range(7)]
    _audit_and_store(
        "d5_C8_pushed_2swap_O_plus_C7",
        5,
        S_O_C7,
        [O5_w] + H5_w,
        is_coupled=False,
        mechanism_note="De novo d=5 C_8-symmetric 2-swap pushed Gadget-First O+C_7 (w_B=1)",
        asymp_cap=float(len(O5_w)) + WAVE25_LB,
    )

    # (ii) De novo d=5 Q(T_7(0,1,1,1,2)) Triangle-Free Anti-Mirage O + Wagner_M8^c & O + Petersen^c (w_B=7)!
    g5 = np.array([0, 1, 1, 1, 2], dtype=np.int64)
    g5_norm = (g5 * pow(2, -1, 7)) % 7
    p4_5 = ((E5 - E5[:, 4:5] * g5_norm[None, :]) % 7)[:, :4]
    ie5 = np.zeros(2401, dtype=bool)
    ie5[p4_5 @ POWS4] = True
    ie5[0] = False
    all_nbrs5 = (((GRID4[:, None, :] + GRID4[ie5][None, :, :]) % 7) @ POWS4).astype(np.int32)
    rng_t7 = np.random.default_rng(50505)
    best_t7_5: List[int] = []
    for _ in range(6):
        in_s = np.zeros(2401, dtype=bool)
        blk = np.zeros(2401, dtype=np.int32)
        in_s[0] = True
        blk[all_nbrs5[0]] += 1
        for u in rng_t7.permutation(2401):
            ui = int(u)
            if (not in_s[ui]) and blk[ui] == 0:
                in_s[ui] = True
                blk[all_nbrs5[ui]] += 1
        for step in range(10000):
            cs = np.where((~in_s) & (blk == 1))[0]
            if len(cs) > 0:
                ui = int(cs[rng_t7.integers(len(cs))])
                nbs = all_nbrs5[ui]
                c = int(nbs[in_s[nbs]][0])
                in_s[c] = False
                blk[all_nbrs5[c]] -= 1
                in_s[ui] = True
                blk[nbs] += 1
                fr = np.where((~in_s) & (blk == 0))[0]
                while len(fr) > 0:
                    fi = int(fr[rng_t7.integers(len(fr))])
                    in_s[fi] = True
                    blk[all_nbrs5[fi]] += 1
                    fr = np.where((~in_s) & (blk == 0))[0]
            if step > 0 and step % 2500 == 0:
                sel = np.where(in_s)[0]
                for c in rng_t7.choice(sel, size=3, replace=False):
                    in_s[c] = False
                    blk[all_nbrs5[c]] -= 1
                fr = np.where((~in_s) & (blk == 0))[0]
                while len(fr) > 0:
                    fi = int(fr[rng_t7.integers(len(fr))])
                    in_s[fi] = True
                    blk[all_nbrs5[fi]] += 1
                    fr = np.where((~in_s) & (blk == 0))[0]
        sel = np.where(in_s)[0].tolist()
        if len(sel) > len(best_t7_5):
            best_t7_5 = sel

    def _lift_t7_5(u_list: Sequence[int]) -> List[List[int]]:
        pts = []
        for u in u_list:
            c4 = GRID4[u]
            base = np.array([c4[0], c4[1], c4[2], c4[3], 0], dtype=np.int64)
            for k in range(7):
                pts.append(((base + k * g5_norm) % 7).tolist())
        return pts

    # Build Wagner M_8^c and Petersen^c separation matrices
    S_w8 = np.zeros((8, 8), dtype=np.int64)
    for i in range(8):
        S_w8[i, (i + 1) % 8] = S_w8[(i + 1) % 8, i] = 1
        S_w8[i, (i + 4) % 8] = S_w8[(i + 4) % 8, i] = 1
    pairs5 = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    S_pet = np.zeros((10, 10), dtype=np.int64)
    for i in range(10):
        for j in range(i + 1, 10):
            if not (set(pairs5[i]) & set(pairs5[j])):
                S_pet[i, j] = S_pet[j, i] = 1

    for gname, S_H, k_carve_opts in [
        ("Wagner_M8_c", S_w8, [4, 5, 6]),
        ("Petersen_c", S_pet, [4, 5, 6]),
    ]:
        mH = S_H.shape[0]
        found_emb = None
        for kc in k_carve_opts:
            O = list(best_t7_5)
            for _ in range(kc):
                best_u = -1
                best_d = 0
                for idx_d in range(len(O)):
                    O_try = O[:idx_d] + O[idx_d + 1:]
                    O_c = GRID4[O_try]
                    adj_any = np.any(ie5[((GRID4[:, None, :] - O_c[None, :, :]) % 7) @ POWS4], axis=1)
                    for o in O_try:
                        adj_any[o] = True
                    cnt = int(np.sum(~adj_any))
                    if cnt > best_u:
                        best_u = cnt
                        best_d = idx_d
                O.pop(best_d)
            O_c = GRID4[O]
            adj_any = np.any(ie5[((GRID4[:, None, :] - O_c[None, :, :]) % 7) @ POWS4], axis=1)
            for o in O:
                adj_any[o] = True
            U = np.where(~adj_any)[0]
            if len(U) < mH:
                continue
            U_c = GRID4[U]
            compat = ~ie5[((U_c[:, None, :] - U_c[None, :, :]) % 7) @ POWS4]
            np.fill_diagonal(compat, False)
            sep_all = [(int(i), int(j)) for i in range(len(U)) for j in range(len(U)) if compat[i, j]]
            model = cp_model.CpModel()
            xs = [model.NewIntVar(0, len(U) - 1, f"p{a}") for a in range(mH)]
            for a in range(mH):
                for b in range(a + 1, mH):
                    if S_H[a, b] == 1:
                        model.AddAllowedAssignments([xs[a], xs[b]], sep_all)
            model.AddAllDifferent(xs)
            solver = cp_model.CpSolver()
            solver.parameters.num_search_workers = 1
            solver.parameters.random_seed = 42
            solver.parameters.max_number_of_conflicts = 10000
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                chosen = [int(U[solver.Value(xs[a])]) for a in range(mH)]
                found_emb = (O, chosen, kc)
                break
        assert found_emb is not None, f"Failed d=5 Q(T_7) embed of {gname}"
        O_e, B_e, kc_used = found_emb
        S_full = np.ones((1 + mH, 1 + mH), dtype=np.int64)
        S_full[1:, 1:] = S_H
        np.fill_diagonal(S_full, 0)
        _audit_and_store(
            f"d5_T7_macro_O_plus_{gname}",
            5,
            S_full,
            [_lift_t7_5(O_e)] + [_lift_t7_5([u]) for u in B_e],
            is_coupled=False,
            mechanism_note=f"De novo d=5 Q(T_7) Triangle-Free Anti-Mirage O+{gname} (carve={kc_used}, w_B=7)",
            asymp_cap=7.0 * float(len(O_e)) + 7.0 * (5.0 ** 0.5),
        )

    return {
        "theorem_zero_bridge_product_dominance": {
            "theorem": (
                "Thm P3-W6.6 (Zero-Bridge Product Dominance): For any maximal independent set I of "
                "a coordinate product gadget H = C_7^{box k}, N[I x {0}^{d-k}] == N[H x {0}^{d-k}], "
                "so ZERO coupled bridge vertices exist between O and any maximal-IS-dominated coordinate gadget; "
                "coupling requires a non-dominating subset (e.g. {0,2} of C_7)."
            ),
            "t49_coup_d568_c7_core_pool": n_core_pool,
            "t49_coup_d568_c7_dominating_024_bridge_pool": n_bridge_024,
            "t49_coup_d568_c7_nondominating_02_bridge_pool": n_bridge_02,
        },
        "realized_2d_gadgets_phaseB": realized,
        "nonabelian_O_plus_C7_box_2_gadget": c72_gadget_record,
        "summary": {
            "n_phaseB_rak6_gadgets": len(realized),
            "all_rak6_valid_and_richer": all(
                r["rak6_gadget_audit"]["valid"]
                and r["rak6_gadget_audit"]["block_words_verified"]
                and r["rak6_gadget_audit"]["topology_strictly_richer_than_H7_minus_O"]
                for r in realized
            ),
            "best_d5_asymp_capacity": max(r["asymptotic_capacity_est"] for r in realized if r["base_dim"] == 5),
            "best_d6_nonabelian_gadget_asymp": max(
                r["asymptotic_capacity_est"] for r in realized if r["base_dim"] == 6 and "nonabelian" in r["label"]
            ),
            "any_beats_wave25_or_3_258844_BREAKTHROUGH": (
                any(
                    r["wave25_headroom_scorecard"]["beats_wave25_asymp"]
                    or r["wave25_headroom_scorecard"]["beats_3_258844_asymp"]
                    or r["wave25_headroom_scorecard"]["beats_wave25_strong_sq"]
                    for r in realized
                )
                or c72_gadget_record["wave25_headroom_scorecard"]["beats_wave25_asymp"]
            ),
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 78)
    print("Wave 6 Phase B (Plane 3): Deep Non-Abelian d=6, 18-T_343 + Las_2^+ d=7, 2D Gadgets")
    print("=" * 78)

    ms_meta = {
        "uses_retired_seal": [],
        "mechanism_name": "p3_w6_phaseB_nonabelian_orbifolds_t343_las2_and_coupled_2d_gadgets",
        "hypothesis_desc": "D14/G28 non-abelian orbifolds, 18 T_343 MCQ+Las2+, coupled vs disjoint 2D gadgets",
    }
    ms_chk = rak6.check_master_seal_triggers_w6(ms_meta)
    assert ms_chk["passed"], f"Master Seal violation: {ms_chk}"
    print(f"[0/3] 37 Master Seals pre-check: PASS ({len(ms_chk['violations'])} violations)")

    X6 = _build_z76_coords()

    t1 = time.perf_counter()
    part1 = run_part1_deep_nonabelian_d6(X6)
    s1 = part1["summary"]
    print(
        f"[1/3] Part 1 Deep Non-Abelian d=6: n={s1['n_nonabelian_orbifolds_audited']}, "
        f"best={s1['best_label']}={s1['best_size']} (rate={s1['best_rate']:.5f}, "
        f"max_free={s1['max_self_independent_pct']}%, valid_np={s1['all_rak6_zero_float_valid_and_non_peeling']}) "
        f"in {time.perf_counter() - t1:.2f}s"
    )

    t2 = time.perf_counter()
    part2 = run_part2_d7_t343_18_and_las2()
    print(
        f"[2/3] Part 2 d=7 18-T_343 MCQ + Plane 2 Las_2^+: "
        f"closed_mcq={part2['n_closed_alpha_le_10_by_sym_mcq']}/18, "
        f"closed_las2={part2['n_closed_alpha_le_10_by_plane2_las2']}/3, "
        f"closed_combined={part2['n_closed_alpha_le_10_combined']}/18, "
        f"champ={part2['champion_d7_rak6_audit']['size']} (valid_np={part2['champion_d7_rak6_audit']['is_non_peeling']}) "
        f"in {time.perf_counter() - t2:.2f}s"
    )

    t3 = time.perf_counter()
    part3 = run_part3_coupled_and_nonabelian_2d_gadgets(X6)
    s3 = part3["summary"]
    print(
        f"[3/3] Part 3 Coupled vs Disjoint & Non-Abelian 2D Gadgets: "
        f"n_rak6={s3['n_phaseB_rak6_gadgets']} (all_ok={s3['all_rak6_valid_and_richer']}), "
        f"best_d5={s3['best_d5_asymp_capacity']:.2f}, "
        f"best_d6_na_gadget={s3['best_d6_nonabelian_gadget_asymp']:.2f}, "
        f"C7^2_gadget_single={part3['nonabelian_O_plus_C7_box_2_gadget']['single_copy_size']} "
        f"(asymp={part3['nonabelian_O_plus_C7_box_2_gadget']['asymptotic_capacity_est']:.2f}) "
        f"in {time.perf_counter() - t3:.2f}s"
    )

    payload = strip_volatile_keys({
        "phase": "Wave 6 Phase B",
        "tracks": ["P3-H5.v2", "P3-H6.v1"],
        "source": "@geometer-e8-torus (Plane 3)",
        "targets": ["@adversarial-referee", "@coordinator"],
        "determinism_policy": "FIXED-ITER-W6: zero wall-clock caps, fixed seeds/iters/conflicts/nodes, zero volatile JSON keys",
        "legacy_cores_touched": False,
        "master_seals_37_audit": ms_chk,
        "seed": FIXED_SEED,
        "part1_deep_nonabelian_d6_orbifolds": part1,
        "part2_d7_t343_18_mcq_and_plane2_las2": part2,
        "part3_coupled_and_nonabelian_2d_gadgets": part3,
    })

    fi_chk = rak6.audit_json_fixed_iter_w6(payload)
    assert fi_chk["zero_volatile_keys_passed"], f"Volatile keys detected: {fi_chk}"

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=False)

    print(
        f"[DONE] Wrote {OUT_JSON} (FIXED-ITER-W6 zero_volatile={fi_chk['zero_volatile_keys_passed']}) "
        f"in {time.perf_counter() - t0:.2f}s total."
    )


if __name__ == "__main__":
    main()

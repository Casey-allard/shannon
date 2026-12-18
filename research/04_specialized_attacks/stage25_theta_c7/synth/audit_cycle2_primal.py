#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Zero-Shared-Code Independent Audit of Track 2 (`primal-architect`)
=====================================================================================
ZERO imports from `primal/`. Uses ONLY `synth/audit_suite.py` + NumPy/SciPy.

Independently verifies ALL 13 Cycle-2 primal flagship witnesses:
  1. d=6 ALL-TIME RECORD BREAK: `d6_chiral_1118_champion.json` (1,118 > 1,109) & `d6_cycle2_champion.json` (1,118)
  2. d=7 NEW CHIRAL RECORD:     `d7_chiral_3674_champion.json` (3,674)
  3. d=8 NEW CHIRAL NON-baseR5: `d8_h6_3x5_nonbase_12117.json` (12,117) & `d8_venn_champion.json` (11,668)
  4. d=5 NON-baseR5 M=367:      `d5_lowinv_367_champion.json`, `d5_chiral_367_champion.json`,
                                and all M=367 distinct orbits in `d5_unfrozen_pool.json`
  5. 5 PORT-GRAPH CHAMPIONS:    `h6_d5_nonbase_champion.json`, `venn_d5_v4_champion.json`,
                                `venn_d5_v3_zerohit_champion.json`, `venn_d3_deep.json`, `venn_d4_deep.json`
  6. Cross-track Fourier active-shell (`wt >= 3`), intrinsic sine helicity, doubling constant K,
     d=6 maximality (free vertex count in 7^6), and `primal/` workspace hygiene!
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

sys.dont_write_bytecode = True
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

SYNTH_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
PRIMAL_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, str(SYNTH_DIR))

import numpy as np
from scipy.fft import fftn
import audit_suite as A


def extra_fourier_and_maximality(vertices: List[List[int]], d: int) -> Dict[str, Any]:
    """Zero-shared-code cross-track Fourier shells, intrinsic chiral sine, doubling K, and maximality."""
    S = np.asarray(vertices, dtype=np.int8)
    M = len(S)
    res: Dict[str, Any] = {}
    if d <= 7:
        grid = np.zeros((7,) * d, dtype=np.float64)
        grid[tuple(S[:, j] for j in range(d))] = 1.0
        F_hat = fftn(grid)
        conv_ss = np.rint(np.fft.ifftn(F_hat * F_hat).real).astype(np.int64)
        sumset_size = int(np.count_nonzero(conv_ss > 0))
        res["sumset_size"] = sumset_size
        res["doubling_K"] = round(sumset_size / max(1, M), 4)
        res["torus_coverage"] = round(sumset_size / (7 ** d), 6)
        res["min_inv_overlap"] = int(conv_ss.min())
        res["max_inv_overlap"] = int(conv_ss.max())

        # Exact maximality check via closed-neighborhood convolution B * 1_S == 0!
        b1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64)
        b_hat_1 = np.fft.fft(b1).real
        b_hat_nd = b_hat_1.copy()
        for _ in range(d - 1):
            b_hat_nd = np.multiply.outer(b_hat_nd, b_hat_1)
        Bf = np.rint(np.fft.ifftn(F_hat * b_hat_nd).real).astype(np.int64)
        res["free_unblocked_vertices"] = int(np.count_nonzero(Bf == 0))
        res["is_maximal"] = (res["free_unblocked_vertices"] == 0)

        # Intrinsic chiral sine fraction after optimal centering
        best_c = np.unravel_index(int(np.argmax(conv_ss)), (7,) * d)
        shift = np.array([(4 * int(x)) % 7 for x in best_c], dtype=np.int8)
        S_cent = (S - shift[None, :]) % 7
        grid_c = np.zeros((7,) * d, dtype=np.float64)
        grid_c[tuple(S_cent[:, j] for j in range(d))] = 1.0
        Fc_hat = fftn(grid_c)

        f7_nd = A.F7_POLY.copy()
        for _ in range(d - 1):
            f7_nd = np.multiply.outer(f7_nd, A.F7_POLY)
        coords = np.indices((7,) * d, dtype=np.int8)
        wt = np.sum(coords != 0, axis=0)
        is_active = np.all((coords != 3) & (coords != 4), axis=0)
        act_mask = (wt > 0) & is_active
        tot_act = float(np.sum((np.abs(Fc_hat[act_mask]) ** 2) * f7_nd[act_mask]))
        im_act = float(np.sum((Fc_hat[act_mask].imag ** 2) * f7_nd[act_mask]))
        res["active_intrinsic_sine_frac"] = round(im_act / max(1e-30, tot_act), 6)

        shells = {}
        for k in range(1, d + 1):
            mk = (wt == k) & is_active
            ek = float(np.sum((np.abs(Fc_hat[mk]) ** 2) * f7_nd[mk]))
            shells[f"wt{k}"] = round(ek / max(1e-30, tot_act), 6)
        res["active_shells"] = shells
        res["active_wt_ge_3_frac"] = round(1.0 - shells.get("wt1", 0.0) - shells.get("wt2", 0.0), 6)
    return res


def _unpack_verts(verts: Any, d: int) -> List[List[int]]:
    """Convert either list of d-tuples OR packed base-7 ints into exact list of d-tuples."""
    if len(verts) == 0:
        return []
    if isinstance(verts[0], (int, np.integer)):
        out = []
        for idx in verts:
            x = int(idx)
            coords = [0] * d
            for j in range(d - 1, -1, -1):
                coords[j] = x % 7
                x //= 7
            out.append(coords)
        return out
    return verts


def check_hygiene(directory: Path) -> Dict[str, Any]:
    pycache = list(directory.rglob("__pycache__"))
    pyc = list(directory.rglob("*.pyc")) + list(directory.rglob("*.pyo"))
    bins = [
        str(p.relative_to(directory))
        for p in directory.rglob("*")
        if p.is_file() and (p.suffix in {".bin", ".o", ".so", ".a", ".out"} or (os.access(p, os.X_OK) and p.suffix not in {".py", ".sh"}))
    ]
    return {"pycache": len(pycache), "pyc": len(pyc), "stray_bins": bins, "clean": (len(pycache) == 0 and len(pyc) == 0 and len(bins) == 0)}


def main() -> None:
    t0 = time.perf_counter()
    report: Dict[str, Any] = {"independent_sets": {}, "d5_pool": {}, "port_graphs": {}, "all_passed": True}

    print("=== 1. Auditing Flagship Independent Sets (d=5, 6, 7, 8) ===", flush=True)
    specs = [
        ("d6_chiral_1118_champion.json", 6, 1118, 0, 294, 95, True),
        ("d6_cycle2_champion.json", 6, 1118, 0, 304, 82, True),
        ("d7_chiral_3674_champion.json", 7, 3674, 0, 624, 435, True),
        ("d8_h6_3x5_nonbase_12117.json", 8, 12117, 0, None, 1104, False),
        ("d8_venn_champion.json", 8, 11668, 0, None, 1522, False),
        ("d5_lowinv_367_champion.json", 5, 367, 12, 238, 49, True),
        ("d5_chiral_367_champion.json", 5, 367, 0, 292, 49, True),
    ]
    for fn, exp_d, exp_n, exp_raw, exp_maxc, exp_min1d, do_fft in specs:
        raw = json.loads((PRIMAL_DIR / fn).read_text())
        verts = raw["vertices"]
        res = A.verify_c7_indep_set(verts, d=exp_d, compute_fft_diagnostics=do_fft)
        extra = extra_fourier_and_maximality(verts, exp_d) if do_fft else {}

        ok = (
            res["valid_independent_set"]
            and res["size"] == exp_n
            and res["chirality"]["raw_S_cap_negS"] == exp_raw
            and res["torus_and_symmetry"]["min_coord_marginal"] == exp_min1d
            and res["torus_and_symmetry"]["full_torus"]
        )
        if exp_maxc is not None:
            ok = ok and (res["chirality"]["max_shift_reversal_overlap"] == exp_maxc)
        if do_fft:
            ok = ok and (res["fft_diagnostics"]["lovasz_identity_rel_err"] < 1e-11) and (res["fft_diagnostics"]["hardcore_3wave_inf_residual"] < 1e-11)
        if not ok:
            report["all_passed"] = False

        report["independent_sets"][fn] = {"pass": ok, "verified": res, "cross_track": extra}
        print(
            f"[{'PASS' if ok else 'FAIL'}] {fn}: d={exp_d} |S|={res['size']} r={res['rate']:.6f} "
            f"raw={res['chirality']['raw_S_cap_negS']} max_c={res['chirality']['max_shift_reversal_overlap']} "
            f"min1d={res['torus_and_symmetry']['min_coord_marginal']} stab={res['torus_and_symmetry']['translation_stabilizer_size']} "
            f"free={extra.get('free_unblocked_vertices')} K={extra.get('doubling_K')} "
            f"sine={extra.get('active_intrinsic_sine_frac')} wt>=3={extra.get('active_wt_ge_3_frac')}",
            flush=True,
        )

    # Check d5_unfrozen_pool.json: verify ALL M=367 witnesses and count distinct B_5-invariant max_inv / spectral orbits!
    print("\n=== 2. Auditing d5_unfrozen_pool.json (Non-baseR5 M=367 Crystals) ===", flush=True)
    pool = json.loads((PRIMAL_DIR / "d5_unfrozen_pool.json").read_text())
    m367_entries = [w for w in pool["witnesses"] if len(w["vertices"]) == 367]
    pool_results = []
    distinct_sigs = set()
    all_pool_ok = True
    for idx_w, w in enumerate(m367_entries):
        verts = _unpack_verts(w["vertices"], 5)
        res = A.verify_c7_indep_set(verts, d=5, compute_fft_diagnostics=True)
        ex = extra_fourier_and_maximality(verts, 5)
        max_c = res["chirality"]["max_shift_reversal_overlap"]
        # Exact B_5-orbit-invariant signature: (max_inv, min_inv, sorted 1D marginal profile, doubling_K)
        # Note: baseR5 has max_inv in {342, 346}; any max_inv < 340 is an AIRTIGHT non-baseR5 proof!
        non_base_certified = (max_c < 340)
        sig = (max_c, ex["min_inv_overlap"], ex["sumset_size"], ex["active_shells"]["wt4"], ex["active_shells"]["wt5"])
        distinct_sigs.add(sig)
        ok_w = res["valid_independent_set"] and non_base_certified and res["torus_and_symmetry"]["full_torus"]
        if not ok_w:
            all_pool_ok = False
        pool_results.append({
            "idx": idx_w, "size": res["size"], "valid": res["valid_independent_set"],
            "raw_inv": res["chirality"]["raw_S_cap_negS"], "max_inv": max_c,
            "min1d": res["torus_and_symmetry"]["min_coord_marginal"],
            "stab": res["torus_and_symmetry"]["translation_stabilizer_size"],
            "non_baseR5_certified": non_base_certified, "doubling_K": ex["doubling_K"],
            "active_wt4_5": round(ex["active_shells"]["wt4"] + ex["active_shells"]["wt5"], 5),
        })
    report["d5_pool"] = {
        "n_M367_witnesses": len(m367_entries),
        "n_distinct_B5_invariant_sigs": len(distinct_sigs),
        "all_valid_and_non_baseR5": all_pool_ok,
        "entries": pool_results,
    }
    if not all_pool_ok:
        report["all_passed"] = False
    print(
        f"[{'PASS' if all_pool_ok else 'FAIL'}] d5_unfrozen_pool: {len(m367_entries)} M=367 crystals, "
        f"{len(distinct_sigs)} provably distinct B_5-orbits (ALL max_inv in [{min(x['max_inv'] for x in pool_results)}, {max(x['max_inv'] for x in pool_results)}] << baseR5 342..346!)",
        flush=True,
    )

    # 3. Audit ALL 5 Port-Graph Champions (zero-trust internal/cross-port checks + primal/dual SDP + projections!)
    print("\n=== 3. Auditing 5 Port-Graph Champions (H_6 & Multi-Pocket Split-Port Venn V_r) ===", flush=True)
    def audit_port_obj(name: str, obj: Dict[str, Any], d: int, exp_th: float, is_h6: bool = False) -> None:
        if is_h6:
            labels = A.H6_LABELS
            atoms = {k: _unpack_verts(v, d) for k, v in obj["atoms"].items()}
            H_adj = A.build_port_conflict_graph(labels)
            pres = A.verify_split_port_venn_and_project(atoms, d=d, labels=labels, conflict_adj=H_adj, project_pow2=True)
        else:
            labels = tuple(obj["atom_names"])
            atoms = {k: _unpack_verts(v, d) for k, v in obj["atoms"].items()}
            nv = len(labels)
            H_adj = np.zeros((nv, nv), dtype=np.int8)
            for u, v in obj["edges"]:
                H_adj[u, v] = H_adj[v, u] = 1
            pres = A.verify_split_port_venn_and_project(
                atoms, d=d, labels=labels, conflict_adj=H_adj,
                project_pow2=(nv <= 12),
            )
        th_lb = pres["weighted_lovasz"]["theta_w_lb_cert"]
        th_ub = pres["weighted_lovasz"]["theta_w_ub_cert"]
        ok_p = (
            pres["valid_realization"]
            and abs(th_lb - exp_th) < 1e-4
            and abs(th_ub - exp_th) < 1e-4
            and (th_ub - th_lb) < 1e-5
        )
        if not ok_p:
            report["all_passed"] = False
        report["port_graphs"][name] = {"pass": ok_p, "verified": pres}
        s2a_str = ""
        if "s2a_H6" in pres["concrete_projections"]:
            s2a_str = f" s2a={pres['concrete_projections']['s2a_H6']['best_rate']:.8f}"
        sq_str = ""
        if "alpha_pow2" in pres["concrete_projections"]:
            sq_str = f" pow2={pres['concrete_projections']['alpha_pow2']}"
        print(
            f"[{'PASS' if ok_p else 'FAIL'}] {name}: d={d} nv={len(labels)} valid={pres['valid_realization']} "
            f"theta_w=[{th_lb:.6f}, {th_ub:.6f}] (rep {exp_th:.6f}) rate={pres['weighted_lovasz']['rate_lb_cert']:.6f}{sq_str}{s2a_str}",
            flush=True,
        )

    audit_port_obj("h6_d5_nonbase_champion.json", json.loads((PRIMAL_DIR / "h6_d5_nonbase_champion.json").read_text()), 5, 367.355990, is_h6=True)
    audit_port_obj("venn_d5_v4_champion.json", json.loads((PRIMAL_DIR / "venn_d5_v4_champion.json").read_text()), 5, 367.467318, is_h6=False)
    audit_port_obj("venn_d5_v3_zerohit_champion.json", json.loads((PRIMAL_DIR / "venn_d5_v3_zerohit_champion.json").read_text()), 5, 367.458260, is_h6=False)
    audit_port_obj("venn_d3_deep.json[champion_theta]", json.loads((PRIMAL_DIR / "venn_d3_deep.json").read_text())["champion_theta"], 3, 33.431902, is_h6=False)
    audit_port_obj("venn_d4_deep.json[champion_theta]", json.loads((PRIMAL_DIR / "venn_d4_deep.json").read_text())["champion_theta"], 4, 108.287051, is_h6=False)

    # 4. Hygiene check on primal/
    hyg = check_hygiene(PRIMAL_DIR)
    report["hygiene_primal"] = hyg
    if not hyg["clean"]:
        report["all_passed"] = False
    print(f"\n[HYGIENE primal/] clean={hyg['clean']} ({hyg})", flush=True)

    report["elapsed_sec"] = round(time.perf_counter() - t0, 3)
    out_path = SYNTH_DIR / "audit_cycle2_primal_out.json"
    out_path.write_text(json.dumps(report, indent=2))
    print(f"\nPRIMAL CYCLE-2 AUDIT COMPLETE: all_passed={report['all_passed']} in {report['elapsed_sec']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()

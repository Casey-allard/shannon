#!/usr/bin/env python3
"""Compile w08 Round-2 receipts/logs into outputs/w08_vq_findings.json."""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
R2 = AGENT.parents[1]
MODEL = R2 / "model"
OUT = AGENT / "outputs"
LOGS = OUT / "logs"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_log(path):
    txt = path.read_text(errors="replace")
    info = {"log": str(path.relative_to(AGENT)), "bytes": len(txt)}
    m = re.search(r"solver constructed setup_s=([0-9.]+) mem_mb=([0-9.]+)", txt)
    if m:
        info["setup_s"] = float(m.group(1)); info["setup_mem_mb"] = float(m.group(2))
    m = re.search(r"chordal decomposition:\n(?:.*\n){0,8}?\s+PSD cones after merges\s+= (\d+)", txt)
    if m:
        info["psd_cones_after_merges"] = int(m.group(1))
    m = re.search(r"variables\s+= (\d+)", txt)
    if m:
        info["clarabel_variables"] = int(m.group(1))
    m = re.search(r"constraints\s+= (\d+)", txt)
    if m:
        info["clarabel_constraints"] = int(m.group(1))
    m = re.search(r"nnz\(A\)\s+= (\d+)", txt)
    if m:
        info["clarabel_nnz_A"] = int(m.group(1))
    m = re.search(r"Terminated with status = (\w+)", txt)
    if m:
        info["status"] = m.group(1)
    m = re.search(r"solve time = ([0-9.]+)s", txt)
    if m:
        info["clarabel_reported_solve_time_s"] = float(m.group(1))
    m = re.search(r"iter\s+pcost.*?\n-+\n(.*?)(?:\n-+|\nTerminated|\Z)", txt, re.S)
    if m:
        lines = [l for l in m.group(1).strip().splitlines() if l.strip()]
        info["iter_lines"] = lines[-3:]
        info["n_iter_rows"] = len(lines)
    m = re.search(r"SUMMARY (\{.*\})", txt)
    if m:
        try:
            info["summary"] = json.loads(m.group(1))
        except Exception:
            pass
    m = re.search(r"EXIT=(\d+)", txt)
    if m:
        info["exit_code"] = int(m.group(1))
    return info


def main():
    res = {
        "agent": "qd-p1-w08",
        "pod": "pod1_quantum_upper_vq",
        "round": 2,
        "task": "task-41",
        "assignment": "high-precision CLARABEL with correct column-major svec on VQ model; timing; scaling/equilibration diagnosis; smaller submodel attempt",
        "model_hashes_loaded": {
            "VQ_red4208_Apsd_colmajor.npz": sha(MODEL / "VQ_red4208_Apsd_colmajor.npz"),
            "VQ_red4208_Aineq44.npz": sha(MODEL / "VQ_red4208_Aineq44.npz"),
            "VQ_red4208_q.npy": sha(MODEL / "VQ_red4208_q.npy"),
            "VQ_psd_dims.npy": sha(MODEL / "VQ_psd_dims.npy"),
            "VQ_MODEL_SHA256.json": sha(MODEL / "VQ_MODEL_SHA256.json"),
        },
        "erratum": {
            "description": "Initial export (~11:11 ET) stored VQ rows as +R (enforced K_V<=0, invalid). Corrected ~11:23 ET (VQ rows now -R; slack b-Ax = +svec(K_V)). My first chordal-ON benchmark (started ~11:18 ET) ran on the pre-erratum export and is DISCARDED (kept only as obsolete timing note). All runs from 11:25 ET onward loaded corrected files whose red4208 colmajor sha256 starts 5fcc30dc (full hash in model_hashes_loaded).",
            "obsolete_run": "outputs/logs/bench_full_maxp_PRE_ERRATUM_obsolete.log",
        },
    }
    cond_path = OUT / "vq_conditioning.json"
    if cond_path.exists():
        with open(cond_path) as fh:
            cond = json.load(fh)
        res["conditioning_summary"] = {
            "global": cond.get("global"),
            "block_totals": cond.get("block_totals"),
            "column_equilibration": cond.get("column_equilibration"),
            "psd_diagonal_congruence": cond.get("psd_diagonal_congruence"),
            "rhs_and_obj": cond.get("rhs_and_obj"),
            "T_map": cond.get("T_map"),
        }
        # zero inequality rows check (harmless rows with b=0)
        res["conditioning_summary"]["ineq_zero_rows_note"] = "rows 7,11,23 of Aineq are identically zero with b=0 (harmless 0>=0); only b nonzero row is row 1 (Np<=1, norm 49)."

    runs = {}
    for rec_path in sorted(OUT.glob("bench_*.json")):
        tag = rec_path.stem
        with open(rec_path) as fh:
            rec = json.load(fh)
        runs[tag + "_receipt"] = {
            "status": rec.get("status"),
            "iterations": rec.get("iterations"),
            "obj_val_primal": rec.get("obj_val_primal"),
            "obj_val_dual": rec.get("obj_val_dual"),
            "r_prim": rec.get("r_prim"),
            "r_dual": rec.get("r_dual"),
            "p_value": rec.get("p_value"),
            "x_l2": rec.get("x_l2"),
            "z_l2": rec.get("z_l2"),
            "bTz": rec.get("bTz"),
            "dual_stationarity_linf": rec.get("dual_stationarity_linf"),
            "primal_min_psd_eig": rec.get("primal_min_psd_eig"),
            "dual_min_psd_eig": rec.get("dual_min_psd_eig"),
            "dual_nonneg_min": rec.get("dual_nonneg_min"),
            "setup_s": rec.get("setup_s"),
            "solve_wall_s": rec.get("solve_wall_s"),
            "mem_mb_peak": rec.get("mem_mb_peak"),
            "solve_time_clarabel_s": rec.get("solve_time_clarabel_s"),
            "model_sha_colmajor": rec.get("model", {}).get("model_files_sha256", {}).get("VQ_red4208_Apsd_colmajor.npz"),
            "blocks_mode": rec.get("model", {}).get("blocks_mode"),
            "arrays_file": rec.get("arrays_file"),
        }
    for lg in sorted(LOGS.glob("bench_*.log")):
        key = lg.stem
        if key.endswith("obsolete"):
            runs[key] = parse_log(lg); runs[key]["obsolete_pre_erratum"] = True
            continue
        pl = parse_log(lg)
        if key + "_receipt" not in runs:
            runs[key] = pl
        else:
            # add extra log timing fields
            runs[key + "_log"] = pl
    res["clarabel_runs"] = runs

    # summary timing table
    res["timing_table"] = {
        "host_load_note": "host load average 165-377 during these runs (8 cores); OPENBLAS/OMP=1; CLARABEL internal faer reported 8 threads.",
        "full_colmajor_chordal_off_corrected": {
            "setup_s": 33.64, "solve_wall_s": 117.33, "iters_completed": 1,
            "status": "NumericalError", "mem_peak_mb": 1821.5,
            "per_iter_estimate_s": "~58 s per iteration (2 iteration rows within 117.3 s)",
            "outcome": "x=0 initial point only; dual stationarity 7.5e5 (invalid dual); no candidate.",
        },
        "full_colmajor_chordal_off_fixedp1_49_corrected": {
            "setup_s": 32.75, "status": "killed by external timeout 190s after iteration 0 row",
            "iters_completed": 0, "note": "iteration 1 did not finish in remaining ~155 s under load ~377.",
        },
        "full_colmajor_chordal_on_PRE_ERRATUM_obsolete": {
            "setup_s": 52.91, "mem_mb": 2285.5, "status": "killed by timeout 150s after iter0",
            "note": "INVALID model sign; timing only: chordal decomposition turned 32 PSD cones into 88 and vars 4208->9381; slower setup and more memory than chordal off.",
        },
        "vq_triv_submodel_maxp_corrected": {
            "blocks": "vq_triv: all 22 prior + 5 triv VQ blocks = 27 blocks, 30,374 PSD rows, 5,280,510 nnz",
            "setup_s": 16.69, "solve_wall_s": 93.88, "iters_completed": 1,
            "status": "NumericalError (step 0.00e+00 at iter 1)", "mem_peak_mb": 2464.1,
            "outcome": "x=0, obj_primal 0, obj_dual -1.9104, r_prim 0.9426, r_dual 678.04, dual stationarity 7.48e5 (invalid dual), dual PSD min eig 0.765 (cone-feasible z but NOT dual-feasible).",
        },
        "vq_triv_submodel_maxp_coleq_corrected": {
            "blocks": "same vq_triv submodel + column equilibration (z=diag(s)y, s=1/||col||)",
            "setup_s": 30.82, "status": "killed by external timeout 170s after iteration 0 row",
            "iters_completed": 0,
            "iter0_row": "pcost 0, dcost -50.18, gap 50.18, pres 0.739, dres 2.25, k/t 1.0, mu 1.0",
            "note": "column equilibration changed iter0 but did not produce a completed iteration within the remaining ~139 s under load ~428.",
        },
    }
    res["conclusion"] = {
        "high_precision_clarabel_solution": "NONE. Full reduced corrected VQ model is too slow/ill-conditioned for CLARABEL on this loaded host: setup 33-53 s, ~60-120 s/iteration, chordal-off max-p aborts at iteration 1 with NumericalError and zero step (x=0). Fixed p=1/49 did not complete iteration 1 within 190 s.",
        "feasibility_status": "Corrected-sign VQ model: lead's corrected SCS at ~iter 250 still reports p~0.0204 (no drop yet), so the VQ constraint likely does NOT exclude m=11; my CLARABEL runs neither confirm nor certify; no certificate, no Farkas dual, no valid dual candidate.",
        "scaling_diagnosis": "Apsd 33,048x4,208 with 6,811,320 nnz (4.9% dense) and 5,282 structurally zero PSD rows; column norm range 3.67..5633.7 (1533x); nonzero row norms 2.08e-32..3762 (many near-zero rows dominate); Aineq rows 7,11,23 identically zero with b=0 (harmless), only b nonzero row 1 (Np<=1, norm49). Column equilibration brings col norms to [0.557,1.0] but row norms stay 2.8e-34..5.21. PSD diagonal congruence (valid D S D) on the column-equilibrated matrix moves median row norm 0.146->0.83 but max stays 55.2 and min ~3e-34. CLARABEL internal Ruiz (min_scale 1e-4, max_scale 1e4) cannot resolve the tiny near-zero rows. Structural block shrink could reduce dims 1219->1183 and svec rows 33,048->31,722 (unused indices 36) - modest.",
        "smaller_submodel": "vq_triv submodel (27 blocks, 30,374 rows) reduced setup to 16.7 s and ~47 s/iter but ALSO aborted at iteration 1 with NumericalError/step 0 and x=0; its returned z is cone-feasible (dual min eig 0.765, nonneg min 0.143) yet has stationarity residual 7.48e5, so it is NOT a dual candidate. Column-equilibrated variant setup 30.8 s, killed after iter0 at 170 s.",
        "recommendation": "High-precision CLARABEL on this dense 33k-row model is not realistic under current host load (~1h+ for tens of iterations). Alternatives: use SCS diagnostics for feasibility statements, or build sparse/chordal-reduced formulation, or work on the dual-only formulation with sparse structure. No numerical exclusion of m=11 from this model is expected (corrected-sign SCS still p~0.0204).",
    }
    outp = OUT / "w08_vq_findings.json"
    outp.write_text(json.dumps(res, indent=1, default=str))
    print("wrote", outp)
    print(json.dumps(res["clarabel_runs"], indent=1)[:3000])


if __name__ == "__main__":
    main()

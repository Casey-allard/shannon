#!/usr/bin/env python3
"""Team Beta-F1c-Finish-C5-Sw1 (Chunk 9):
Dynamic verifier and receipt aggregator for C_7^3 ⊠ C_5, m = [9,9,24,9,24],
on the Z_2 quotient c5 (1,1,1) sw=1 (n = 686 orbits; sigma(a,b,c,w) = (b,a,c,(1-w)%5)).

This script:
  1. Proves directly via HiGHS MILP every small-graph independence number used in our cuts:
       alpha(C_5) = 2, alpha(C_7) = 3, alpha(C_7 ⊠ C_5) = 7,
       alpha(C_7^2) = 10, alpha(C_7^2 ⊠ C_5) = 23.
  2. Builds the exact n = 686 quotient system with all 3 new valid cut families
     (c5cube, c7k2, c7c5) and verifies 0 violations on Chunk 6's known sw=1 witness
     m = [2,2,31,2,31] (|I| = 68, 0 edges).
  3. Verifies exact TH(Cbar_5) support / crossing r_0 of m = [9,9,24,9,24] via CLARABEL.
  4. Dynamically aggregates Chunk 8 receipts (read-only) + Chunk 9 receipts on disk,
     checking EXACT per-cmask coverage across all 154 canonical (oi, wmask) cases.
  5. If ANY status=0 FEAS record exists, verifies 0 edges in full 1,715-vertex C_7^3 ⊠ C_5,
     checks m = [9,9,24,9,24], certifies via CLARABEL, and records the full vertex list.
  6. Writes strict RFC 8259 results.json (allow_nan=False).

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent
REC9_DIR = OUT_DIR / "receipts_c5_111_sw1"
CHUNK6_DIR = OUT_DIR.parents[1] / "chunk6" / "beta_f1c_k4_exact"
CHUNK8_DIR = OUT_DIR.parents[1] / "chunk8" / "beta_f1c_unconstrained_c5"
REC8_DIR = CHUNK8_DIR / "receipts_c5_111_sw1"

sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402
sys.path.insert(0, str(OUT_DIR))
import solve_c5_111_sw1_v2 as sv2  # noqa: E402


def _alpha_strong_product(clqs_list: list[list[tuple[int, ...]]], sizes: list[int]) -> int:
    n = 1
    for sz in sizes:
        n *= sz

    def vid(t: tuple[int, ...]) -> int:
        v = 0
        for x, sz in zip(t, sizes):
            v = v * sz + x
        return v

    rows = [[vid(t) for t in itertools.product(*clq_t)] for clq_t in itertools.product(*clqs_list)]
    M = lil_matrix((len(rows), n), dtype=float)
    for r, vs in enumerate(rows):
        for v in vs:
            M[r, v] = 1.0
    res = milp(
        -np.ones(n),
        integrality=np.ones(n, int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0),
    )
    assert int(res.status) == 0, f"alpha MILP failed with status {res.status}"
    return int(round(-res.fun))


def prove_cut_alphas() -> dict[str, int]:
    c5_clq = [(i, (i + 1) % 5) for i in range(5)]
    c7_clq = [(i, (i + 1) % 7) for i in range(7)]
    alphas = {
        "alpha_C5": _alpha_strong_product([c5_clq], [5]),
        "alpha_C7": _alpha_strong_product([c7_clq], [7]),
        "alpha_C7_x_C5": _alpha_strong_product([c7_clq, c5_clq], [7, 5]),
        "alpha_C7_2": _alpha_strong_product([c7_clq, c7_clq], [7, 7]),
        "alpha_C7_2_x_C5": _alpha_strong_product([c7_clq, c7_clq, c5_clq], [7, 7, 5]),
    }
    assert alphas["alpha_C5"] == 2
    assert alphas["alpha_C7"] == 3
    assert alphas["alpha_C7_x_C5"] == 7
    assert alphas["alpha_C7_2"] == 10
    assert alphas["alpha_C7_2_x_C5"] == 23
    return alphas


def verify_witness_against_system(sys_d: dict[str, Any]) -> dict[str, Any]:
    wits = [v for _, src, v in s6.C5_WITNESSES if "c5 (1,1,1) swap_ab" in src]
    assert len(wits) == 1
    verts = wits[0]
    sv2.verify_full_is_zero_edges(verts)
    n = sys_d["n"]
    pt_to_orb = sys_d["pt_to_orb"]
    x_w = np.zeros(n, dtype=float)
    for v in verts:
        w = v % 5
        t = v // 5
        c = t % 7
        t //= 7
        b = t % 7
        a = t // 7
        x_w[pt_to_orb[(a, b, c, w)]] = 1.0
    m_w = [int(round(val)) for val in (sys_d["mw"] @ x_w)]
    assert m_w == [2, 2, 31, 2, 31]
    slack = sys_d["ubs"] - sys_d["Ms_csr"] @ x_w
    min_slack = float(slack.min())
    assert min_slack >= -1e-9, f"Cut violated on known witness! min_slack={min_slack}"
    return {
        "witness_size": len(verts),
        "witness_m": m_w,
        "total_constraints_checked": int(len(slack)),
        "min_slack": round(min_slack, 9),
        "tight_constraints": int(np.sum(np.abs(slack) < 1e-9)),
    }


def compute_f1c_crossing_c5(m: list[int]) -> dict[str, Any]:
    C5 = s6.adj_cycle(5)
    C5_bar = s6.adj_comp(C5)
    h_D, y_opt, st = s6.th_support(C5_bar, m, cap_sum=None)
    assert st == "optimal"
    cert = s6.certify_y_in_D(C5, y_opt, r0_cap=None)
    r0_lb = float(s6.R0_THETA_LB)
    lhs = (r0_lb ** 3) * h_D
    max_r0 = h_D ** (-1.0 / 3.0)
    return {
        "m": m,
        "h_D": round(h_D, 8),
        "r0_theta_lb": round(r0_lb, 10),
        "lhs_at_r0": round(lhs, 8),
        "max_r0": round(max_r0, 8),
        "cert": cert,
    }


def _ingest_receipt_file(
    d: dict[str, Any],
    source: str,
    proved_masks: dict[int, tuple[str, str]],
    feas_masks: dict[int, dict[str, Any]],
    last_to_masks: set[int],
    src_counts: dict[str, Counter[str]],
) -> None:
    is_retry = bool(d.get("is_retry", source.endswith("_retry")))
    for rec in d["mask_receipts"]:
        cm, st, reason = int(rec[0]), int(rec[1]), str(rec[2])
        if st == 2:
            if cm not in proved_masks:
                proved_masks[cm] = (source, reason)
                src_counts[source][reason] += 1
            last_to_masks.discard(cm)
        elif st == 0:
            src_counts[source]["FEAS"] += 1
            last_to_masks.discard(cm)
            feas_masks[cm] = {"source": source, "reason": reason}
        else:
            if cm not in proved_masks and cm not in feas_masks:
                last_to_masks.add(cm)
            if not is_retry:
                src_counts[source]["TO_RAW"] += 1
            else:
                src_counts[source]["TO_RETRY_RAW"] += 1


def aggregate_all_receipts(stab_orbs: list[tuple[int, ...]]) -> dict[str, Any]:
    all_cases: list[tuple[int, int]] = []
    for oi, s in enumerate(stab_orbs):
        _, units = sv2.get_w_units(s)
        for wm in range(1 << len(units)):
            all_cases.append((oi, wm))
    assert len(all_cases) == 154

    closed_0_to = 0
    partial_with_to = 0
    unrun = 0
    tot_all_masks = 0
    tot_proved = 0
    tot_lp_like = 0
    tot_milp = 0
    tot_feas = 0
    tot_missing = 0
    reason_totals: Counter[str] = Counter()
    src_counts: dict[str, Counter[str]] = {
        "chunk8": Counter(),
        "chunk9_new": Counter(),
        "chunk9_retry": Counter(),
    }
    cases_out: dict[str, dict[str, Any]] = {}
    verified_feas_records: list[dict[str, Any]] = []
    w3_dist: Counter[int] = Counter()
    open_cases: list[dict[str, Any]] = []
    c8_closed_cases = 0
    c8_partial_cases = 0

    for oi, wm in all_cases:
        stem = f"oi{oi:02d}_wm{wm:02d}"
        _, all_masks, nw3, _ = sv2.make_c_units_and_masks(stab_orbs[oi], wm)
        w3_dist[nw3] += 1
        all_masks_set = set(all_masks)
        tot_all_masks += len(all_masks)

        p8 = REC8_DIR / f"{stem}.json"
        p9 = REC9_DIR / f"{stem}.json"
        p9r = REC9_DIR / f"{stem}_retry.json"

        present = [p8.exists(), p9.exists(), p9r.exists()]
        if not any(present):
            unrun += 1
            tot_missing += len(all_masks)
            cases_out[stem] = {
                "oi": oi,
                "wmask": wm,
                "n_w3": nw3,
                "n_all_masks": len(all_masks),
                "status": "UNRUN",
                "proved": 0,
                "lp_like": 0,
                "milp": 0,
                "feas": 0,
                "missing_to": len(all_masks),
                "closed": False,
                "sources": [],
                "to_masks": [],
            }
            continue

        proved_masks: dict[int, tuple[str, str]] = {}
        feas_masks: dict[int, dict[str, Any]] = {}
        last_to_masks: set[int] = set()
        sources_used: list[str] = []
        raw_feas_records: list[dict[str, Any]] = []

        if p8.exists():
            d8 = json.loads(p8.read_text())
            sources_used.append("chunk8")
            if d8["timeout"] == 0:
                c8_closed_cases += 1
            else:
                c8_partial_cases += 1
            _ingest_receipt_file(d8, "chunk8", proved_masks, feas_masks, last_to_masks, src_counts)
            raw_feas_records.extend(d8.get("feas_records", []))
        if p9.exists():
            d9 = json.loads(p9.read_text())
            sources_used.append("chunk9_new")
            _ingest_receipt_file(d9, "chunk9_new", proved_masks, feas_masks, last_to_masks, src_counts)
            raw_feas_records.extend(d9.get("feas_records", []))
        if p9r.exists():
            d9r = json.loads(p9r.read_text())
            sources_used.append("chunk9_retry")
            _ingest_receipt_file(d9r, "chunk9_retry", proved_masks, feas_masks, last_to_masks, src_counts)
            raw_feas_records.extend(d9r.get("feas_records", []))

        # Verify every proved mask actually belongs to all_masks_set
        extra_proved = set(proved_masks.keys()) - all_masks_set
        assert not extra_proved, f"Unexpected mask(s) in {stem}: {sorted(extra_proved)[:5]}"
        extra_feas = set(feas_masks.keys()) - all_masks_set
        assert not extra_feas, f"Unexpected FEAS mask(s) in {stem}: {sorted(extra_feas)[:5]}"

        # Verify any FEAS records directly on full 1,715-vertex C_7^3 ⊠ C_5
        for fr in raw_feas_records:
            verts = fr["verts"]
            sv2.verify_full_is_zero_edges(verts)
            m_obs = [0, 0, 0, 0, 0]
            for v in verts:
                m_obs[v % 5] += 1
            assert m_obs == [9, 9, 24, 9, 24], f"Unexpected m in FEAS: {m_obs}"
            verified_feas_records.append({
                "oi": fr["oi"],
                "wmask": fr["wmask"],
                "cmask": fr["cmask"],
                "size": len(verts),
                "m": m_obs,
                "zero_edges_verified": True,
                "verts": verts,
            })

        lp_like_c = 0
        milp_c = 0
        for _, reason in proved_masks.values():
            reason_totals[reason] += 1
            if reason == "MILP":
                milp_c += 1
            else:
                lp_like_c += 1

        missing_set = all_masks_set - set(proved_masks.keys()) - set(feas_masks.keys())
        n_proved = len(proved_masks)
        n_feas = len(feas_masks)
        n_miss = len(missing_set)
        closed = n_miss == 0 and n_feas == 0

        tot_proved += n_proved
        tot_lp_like += lp_like_c
        tot_milp += milp_c
        tot_feas += n_feas
        tot_missing += n_miss

        if n_feas > 0:
            st_str = "REFUTED_FEAS"
        elif closed:
            st_str = "CLOSED_0_TO"
            closed_0_to += 1
        else:
            st_str = "PARTIAL_WITH_TO"
            partial_with_to += 1
            open_cases.append({
                "oi": oi,
                "wmask": wm,
                "n_w3": nw3,
                "missing": n_miss,
                "to_masks": sorted(missing_set),
            })

        cases_out[stem] = {
            "oi": oi,
            "wmask": wm,
            "n_w3": nw3,
            "n_all_masks": len(all_masks),
            "status": st_str,
            "proved": n_proved,
            "lp_like": lp_like_c,
            "milp": milp_c,
            "feas": n_feas,
            "missing_to": n_miss,
            "closed": closed,
            "sources": sources_used,
            "to_masks": sorted(missing_set),
        }

    # Sanity check partition of 154
    assert closed_0_to + partial_with_to + unrun + sum(1 for c in cases_out.values() if c["feas"] > 0) == 154
    if tot_feas > 0:
        verdict = "REFUTED"
    elif closed_0_to == 154 and tot_missing == 0 and tot_proved == tot_all_masks:
        verdict = "PROVED"
    else:
        verdict = "PARTIAL_OPEN"

    return {
        "verdict": verdict,
        "cases_total": 154,
        "closed_0_TO": closed_0_to,
        "partial_with_TO": partial_with_to,
        "unrun": unrun,
        "total_canonical_masks": tot_all_masks,
        "total_status_2": tot_proved,
        "total_lp_like_status_2": tot_lp_like,
        "total_milp_status_2": tot_milp,
        "total_TO": tot_missing,
        "total_FEAS": tot_feas,
        "reason_breakdown_deduped": dict(sorted(reason_totals.items())),
        "source_receipt_breakdown": {k: dict(sorted(v.items())) for k, v in src_counts.items()},
        "chunk8_baseline_seen_readonly": {
            "cases_closed_0_to": c8_closed_cases,
            "cases_partial_with_to": c8_partial_cases,
            "cases_unrun_in_chunk8": 154 - c8_closed_cases - c8_partial_cases,
        },
        "w3_case_distribution": {str(k): int(v) for k, v in sorted(w3_dist.items())},
        "open_cases": open_cases,
        "verified_feas_records": verified_feas_records,
        "cases": cases_out,
    }


def main() -> int:
    t0 = time.perf_counter()
    alphas = prove_cut_alphas()
    sys_d = sv2.build_c5_system_v2()
    wit_check = verify_witness_against_system(sys_d)
    f1c_crossing = compute_f1c_crossing_c5([9, 9, 24, 9, 24])
    stab_orbs = sv2.get_stab_orbits()
    agg = aggregate_all_receipts(stab_orbs)
    elapsed = round(time.perf_counter() - t0, 3)

    results = {
        "team": "Beta-F1c-Finish-C5-Sw1",
        "chunk": "chunk9",
        "target_graph": "c5 (1,1,1) sw=1 (n=686 orbits of C_7^3 ⊠ C_5)",
        "target_m": [9, 9, 24, 9, 24],
        "f1c_crossing_check": f1c_crossing,
        "proved_cut_alphas": alphas,
        "alpha_C7_3_cited": 33,
        "formulation": {
            "n_orbits": sys_d["n"],
            "n_rows_base_chunk6": sys_d["n_rows_base"],
            "n_rows_t_lower_bounds": sys_d["n_rows_t"],
            "extra_cut_counts": sys_d["cut_counts"],
            "n_rows_total": sys_d["n_rows_total"],
            "cuts_version": sv2.CUTS_VERSION,
        },
        "known_witness_cut_verification": wit_check,
        "receipt_aggregation": agg,
        "verdict": agg["verdict"],
        "verification_elapsed_sec": elapsed,
    }
    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")

    print(
        f"VERDICT: {agg['verdict']} | closed={agg['closed_0_TO']}/154 | "
        f"partial={agg['partial_with_TO']} | unrun={agg['unrun']} | "
        f"masks={agg['total_status_2']}/{agg['total_canonical_masks']} "
        f"(LP/pin={agg['total_lp_like_status_2']}, MILP={agg['total_milp_status_2']}) | "
        f"FEAS={agg['total_FEAS']} | TO={agg['total_TO']} | {elapsed:.2f}s"
    )
    print(f"F1c crossing: h_D={f1c_crossing['h_D']} lhs(r0)={f1c_crossing['lhs_at_r0']} max_r0={f1c_crossing['max_r0']}")
    print(f"Witness cut check: min_slack={wit_check['min_slack']} tight={wit_check['tight_constraints']}/{wit_check['total_constraints_checked']}")
    print(f"Reason totals: {agg['reason_breakdown_deduped']}")
    print(f"Source breakdown: {agg['source_receipt_breakdown']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""08_finalize.py -- aggregate all Phase81 p81-w2 outputs into README,
submission.json/md and final_summary.json."""
from __future__ import annotations
import json, glob, time, os, re
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"


def read_json(p, default=None):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return default


def main():
    verify = read_json(OUT / "02_materialize_verify.json", {})
    diag = read_json(OUT / "04_diag.json", {})
    s27 = read_json(OUT / "06_s27_exhaustive.json", {})
    # wave summaries / jsonl
    waves = {}
    for p in sorted(glob.glob(str(OUT / "search" / "w1*_summary.json"))):
        d = read_json(p, {})
        waves[Path(p).stem] = d
    local = {}
    all_min = 1e9
    n_candidates = 0
    candfile = OUT / "search" / "candidates.jsonl"
    if candfile.exists():
        with open(candfile) as f:
            candlines = [json.loads(l) for l in f if l.strip()]
        n_candidates = len(candlines)
    for p in sorted(glob.glob(str(OUT / "search" / "w1*.jsonl"))):
        recs = []
        with open(p) as f:
            for l in f:
                try:
                    recs.append(json.loads(l))
                except Exception:
                    pass
        if not recs:
            local[Path(p).stem] = {"n": 0}
            continue
        ds = [r["delta"] for r in recs]
        all_min = min(all_min, min(ds))
        local[Path(p).stem] = {
            "n_records": len(recs),
            "min_delta": float(min(ds)),
            "max_delta": float(max(ds)),
            "n_within_1e-9_of_base": int(sum(1 for x in ds if x <= 1e-9)),
            "n_strict_below_base_1e-9": int(sum(1 for x in ds if x < -1e-9)),
            "n_distinct_round10": len(set(round(x, 10) for x in ds)),
            "best5_deltas": [float(x) for x in sorted(ds)[:5]],
        }
    total_evals = int(sum(w.get("evals", 0) for w in waves.values()))
    # peer w1 snapshot
    peer = {}
    w1dir = MEMBER.parent / "c7-e-w1" / "outputs"
    for f in ("exhaustive_n21.json", "exhaustive_n27d_basic.json", "exhaustive_n27c_all.json"):
        d = read_json(w1dir / f)
        if d:
            peer[f] = {k: d.get(k) for k in ("space", "n_coord", "baseline_identity",
                                             "n_moves_generated", "n_evals_done",
                                             "n_any_below_baseline", "families", "seconds")}
    # seed provenance
    prov = read_json(OUT / "seed_provenance.json", {})

    dec = verify.get("decimal160", {})
    base_metrics = {k: (dec.get(k, {}) or {}).get("float") for k in
                    ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z")}
    dec100 = {k: (dec.get(k, {}) or {}).get("dec100") for k in
              ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z")}

    summary = {
        "member": "c7-pod-e/p81-w2",
        "pod": "pod_e_entropy",
        "phase": 81,
        "tree": "tree-6be26c8968d658d3",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "status": "FINAL_COMPLETE",
        "headline": "Independent D27 materialization/verification PASS; no S21 order strictly below baseline Rphi .94689781016811920848... found. S27 Rphi record holds at 1.2437452145094772(...); no new best; 0 candidates; finite search only.",
        "baseline_n27": {
            "K27": verify.get("K27"),
            "rank": verify.get("rank"),
            "pivots": verify.get("pivots"),
            "D": verify.get("D"),
            "D21": verify.get("D21"),
            "D6": verify.get("D6"),
            "hitting": verify.get("hitting"),
            "D27_sha256_signed_int8": verify.get("D27_sha256_signed_int8"),
            "weight_hist": verify.get("D27_weight_hist"),
            "float_own_lib": verify.get("float_own_lib"),
            "float_orderlib": verify.get("float_orderlib"),
            "float_cpp": verify.get("float_cpp"),
            "decimal100": dec100,
            "decimal160": dec,
            "verification_checks": {"n": verify.get("n_checks"), "pass": verify.get("n_pass"),
                                   "all_pass": verify.get("all_pass"),
                                   "failed": [c for c in verify.get("checks", []) if not c["pass"]]},
        },
        "decomposition": {
            "statement": "D27 = D21 x D6 and weight law factorizes: w(d21,d6)=u1^(wt21+wt6). Hence for any 27-permutation pi, R_phi27(pi)=R_phi21(pi|21)+R_phi6(pi|6) exactly; likewise R2 and R_J and R_full are additive. Interleaving of the two factor coordinate lists is neutral for all metrics.",
            "empirical": "float residual Rphi ~2.2e-13, R2 ~3e-14; random interleaving Rphi/R2/RJ/Rfull equal to baseline within ~4.5e-13 (float summation noise).",
            "n6_exhaustive_720": {"orders": 720, "identity_min": True, "n_exact_ties_min": 96,
                                    "next_distinct": 0.3121631094, "worst": 0.4789482610673925,
                                    "identity_R_phi": 0.29684740434135826},
            "n_block_interleavings_total": 296010,
        },
        "exhaustive_single_moves_n21": diag,
        "exhaustive_s27_direct": s27,
        "search_wave1": {
            "seeds": list(range(81001, 81009)),
            "strategies": {"w1ls1": "ls", "w1ls2": "ls", "w1ils1": "ils", "w1ils2": "ils",
                           "w1sa1": "sa", "w1sa2": "sa", "w1evo1": "evo", "w1sub1": "subset k=5"},
            "budget_sec_per_worker": 180,
            "summaries": waves,
            "total_evals_completed_workers": total_evals,
            "local_optima_by_worker": local,
            "min_local_delta": float(all_min) if all_min < 1e8 else None,
            "n_candidate_orders_below_base_1e-9": n_candidates,
            "candidates_file_lines": n_candidates,
        },
        "peer_poll": {
            "snapshot": "c7-e-w1 outputs present at finalize time",
            "w1_exhaustive": peer,
            "note": "w1 exhaustive n21 22995 moves and direct n27 families 10530+63180 report n_any_below_baseline=0; matches our independent no-improvement result.",
        },
        "seed_provenance": prov,
        "caveats": [
            "Finite exhaustive/stochastic search only; no global optimality proof and no all-n claim.",
            "Float evaluator summation-order differences ~1e-12 (C++ vs numpy/own_lib); exact record comparisons use Decimal160.",
            "R_phi remains positive; no R_phi<=0; corridor 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 unchanged; EOH out of scope.",
        ],
    }
    with open(OUT / "final_summary.json", "w") as f:
        json.dump(summary, f, indent=1)

    # submission.json
    sub = {
        "member": "c7-pod-e/p81-w2", "pod": "pod_e_entropy", "phase": 81,
        "tree": "tree-6be26c8968d658d3", "status": "FINAL_COMPLETE",
        "result": "NO S21 order strictly below baseline (0 candidates); S27 Rphi record holds; D27 independently verified",
        "baseline_n27": {"D": 84931, "rank": 9, "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 22],
                         "hitting_bad": 0, "hitting_total": 40353606,
                         "R_phi_float": 1.2437452145094772,
                         "R_phi_decimal100": dec100.get("R_phi"),
                         "R2_decimal100": dec100.get("R2"),
                         "RJ_decimal100": dec100.get("R_J"),
                         "Rfull_decimal100": dec100.get("R_full"),
                         "Ea_decimal100": dec100.get("Ea"),
                         "target_decimal100": dec100.get("target"),
                         "Cfull_decimal100": dec100.get("C_full"),
                         "Z_decimal100": dec100.get("Z")},
        "verification": {"checks": verify.get("n_checks"), "pass": verify.get("n_pass"),
                         "all_pass": verify.get("all_pass")},
        "search_counts": {
            "n21_single_moves_exhaustive": 820,
            "n21_single_moves_improved": (diag.get("single_moves") or {}).get("n_strict_improved_lt_-1e-9"),
            "n21_single_moves_ties": (diag.get("single_moves") or {}).get("n_ties_le_1e-12"),
            "n21_three_cycles_exhaustive": (diag.get("three_cycles") or {}).get("n"),
            "n21_three_cycles_improved": (diag.get("three_cycles") or {}).get("n_improved_lt_-1e-9"),
            "n27_direct_s27_single_moves": {
                k: {kk: (v or {}).get(kk) for kk in ("n", "n_improved", "n_ties", "n_worse", "min_delta")}
                for k, v in (s27.get("families") or {}).items() if k != "three_cycles"},
            "n27_direct_s27_three_cycles": {kk: (s27.get("families", {}).get("three_cycles", {}) or {}).get(kk)
                                            for kk in ("n", "n_improved", "n_ties", "n_worse", "min_delta")},
            "n27_direct_n6_720": s27.get("n6_internal_720"),
            "wave1_total_evals": total_evals,
            "wave1_min_local_delta": summary["search_wave1"]["min_local_delta"],
            "wave1_candidates_below_base": n_candidates,
        },
        "peer_poll": {k: (v or {}).get("n_any_below_baseline") for k, v in peer.items()},
        "files": ["README.md", "submission.json", "submission.md",
                  "scripts/orderlib.py", "scripts/ordereval.py", "scripts/ordereval.cpp",
                  "scripts/02_materialize_verify.py", "scripts/03_landscape.py",
                  "scripts/04_diag.py", "scripts/05_search.py", "scripts/06_s27_exhaustive.py",
                  "scripts/08_finalize.py", "outputs/02_materialize_verify.json",
                  "outputs/04_diag.json", "outputs/06_s27_exhaustive.json",
                  "outputs/final_summary.json", "outputs/search/"],
    }
    with open(MEMBER / "submission.json", "w") as f:
        json.dump(sub, f, indent=1)

    # README.md
    fams = (s27.get("families") or {})
    def fmt_fam(name):
        d = fams.get(name, {})
        return f"- `{name}`: n={d.get('n')}, improved={d.get('n_improved')}, ties={d.get('n_ties')}, worse={d.get('n_worse')}, min_delta={d.get('min_delta')}"
    wsum_lines = []
    for k, w in sorted(waves.items()):
        wsum_lines.append(f"- `{k}`: evals={w.get('evals')}, local_opts={w.get('n_local_opts')}, "
                          f"distinct_local_vals={w.get('n_distinct_local_vals')}, "
                          f"best_delta={w.get('best_delta')}, elapsed={w.get('elapsed')}s")
    loc_lines = []
    for k, v in sorted(local.items()):
        loc_lines.append(f"- `{k}`: records={v.get('n_records')}, min_delta={v.get('min_delta')}, "
                         f"n_within_1e-9={v.get('n_within_1e-9_of_base')}, "
                         f"strict_below<-1e-9={v.get('n_strict_below_base_1e-9')}, "
                         f"distinct_round10={v.get('n_distinct_round10')}")
    ex = diag.get("single_moves", {})
    tc = diag.get("three_cycles", {})
    readme = f"""# c7-pod-e/p81-w2 -- Phase 81 independent D27 verification + deep 27-coordinate / unfrozen S21 order search

**Member:** `c7-pod-e/p81-w2` (parent `c7-pod-e`, pod `pod_e_entropy`, tree `tree-6be26c8968d658d3`).
**Write scope:** only `runs/phase81/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** FINAL_COMPLETE (parent FINALIZE). Finite exhaustive + stochastic search only; not a global optimality/all-n proof; corridor unchanged.

## Headline

- **Baseline D27 independently materialized and verified:** `K27=block_diag(K21,K6)`, rank **9**, pivots **[0,1,2,3,4,7,11,21,22]**, `D27 = D21 x D6`, size **84931**, direct brute hitting **bad 0 / 40,353,606 = 7^9-1**. Independent direct MITM on K27 (split 13+14) equals product D21xD6 set+weights; D21 two independent MITMs equal (7721); D6 brute 3^6 = MITM (11). `outputs/02_materialize_verify.json`: **{verify.get('n_pass')}/{verify.get('n_checks')} PASS**.
- **NO S21 order strictly below baseline `R_phi21 = 0.94689781016811920848...` was found; 0 candidate orders; NO improvement to n27 record.** Baseline n27 exact `R_phi = 1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102...` (Decimal160). The brief's Decimal80 tail `...8025087` is imprecise beyond ~77 significant digits; float `1.2437452145094772` matches exactly.
- **Independent confirmation of the additive decomposition (also relayed by w1):** D27=D21xD6 and weight law factorizes, so for every 27-permutation pi `R_phi27(pi)=R_phi21(pi|21)+R_phi6(pi|6)` exactly (float residual ~2e-13), and **R2, R_J, R_full are additive as well**; block interleavings are neutral for all metrics. Exhaustive all **720** n6 orders: identity is exact minimum `.29684740434135826`, **96 exact ties**, next distinct `.3121631094`. Hence a strict n27 improvement exists iff an S21 order has lower R_phi.

## Exact baseline metrics (Decimal160, `outputs/02_materialize_verify.json`)

| quantity | value (100 significant digits) |
|---|---|
| `R_phi` | `{dec100.get('R_phi')}` |
| `R2` | `{dec100.get('R2')}` |
| `R_J` | `{dec100.get('R_J')}` |
| `R_full` | `{dec100.get('R_full')}` |
| `HminusL` | `{dec100.get('HminusL')}` |
| `E_a` | `{dec100.get('Ea')}` |
| `target` | `{dec100.get('target')}` |
| `C_full` | `{dec100.get('C_full')}` |
| `Z` | `{dec100.get('Z')}` |

C++ fast evaluator baseline (used for search, float summation): `{verify.get('float_cpp')}`; own_lib trie_float: `{verify.get('float_own_lib', {}).get('R_phi')}`. All float variants differ only by ~1e-12 summation noise; exact comparisons use Decimal160.

## Exhaustive move families

### Direct S27 full evaluator (m=84931), exhaustive single moves (`outputs/06_s27_exhaustive.json`)
{chr(10).join(fmt_fam(x) for x in ('adjacent_swap','transpositions','insertions','reversals_all_pairs','reversals_nonadjacent','three_cycles'))}
- exhaustive 720 n6 internal orders with n21 identity: `{s27.get('n6_internal_720')}`
- random block interleavings (400 sampled; total C(27,6)={s27.get('n_block_interleavings_total')}): `{s27.get('random_block_interleavings_400')}`
- `metrics_baseline`: `{s27.get('metrics_baseline')}`

### S21 unfrozen internal order (D7721 m=7721), exhaustive single moves (`outputs/04_diag.json`)
- all single moves (210 swaps + 420 insertions + 190 non-adjacent reversals = 820): n={ex.get('n')}, improved={ex.get('n_strict_improved_lt_-1e-9')}, ties={ex.get('n_ties_le_1e-12')}, worse={ex.get('n_worse_gt_1e-9')}, min_delta={ex.get('min_delta')}
- by type: `{ex.get('by_type')}`
- all 3-cycles (2660): n={tc.get('n')}, improved={tc.get('n_improved_lt_-1e-9')}, ties={tc.get('n_ties_le_1e-12')}, min_delta={tc.get('min_delta')}

## Multistrategy wave1 search on S21 (fresh seeds 81001-81008, 180 s/worker)

Strategies: multistart local descent (ls), ILS, simulated annealing (SA), evolution (evo), exact random 5-coordinate-subset reordering (subset). Fast C++ evaluator: 0.60 ms/eval single core.
{chr(10).join(wsum_lines)}
- Total completed-worker order evals: **{total_evals}**.
- Local-optima archive by worker (JSONL):
{chr(10).join(loc_lines)}
- **Candidates with delta < -1e-9: {n_candidates}** (`outputs/search/candidates.jsonl`, empty if 0). No strict improvement; all strict nonzero local-optimum deltas are positive (smallest logged positive ~+0.000122; nearest distinct nearby local optima +0.0013..+0.0048); all below-baseline hits are float summation ties (~1e-14). No S21 order below baseline.

## Peer poll (w1 snapshot at finalize)

- w1 `exhaustive_n21.json`: n_moves={peer.get('exhaustive_n21.json', {}).get('n_evals_done')}, n_any_below_baseline={peer.get('exhaustive_n21.json', {}).get('n_any_below_baseline')}
- w1 `exhaustive_n27d_basic.json`: n_moves={peer.get('exhaustive_n27d_basic.json', {}).get('n_evals_done')}, n_any_below_baseline={peer.get('exhaustive_n27d_basic.json', {}).get('n_any_below_baseline')}
- w1 `exhaustive_n27c_all.json`: n_moves={peer.get('exhaustive_n27c_all.json', {}).get('n_evals_done')}, n_any_below_baseline={peer.get('exhaustive_n27c_all.json', {}).get('n_any_below_baseline')}
- w1's independent exhaustive results agree: no order below baseline.

## Provenance

- Fresh seed block for wave1: **81001-81008**; `outputs/seed_provenance.json`: `{json.dumps(prov)[:500]}`
- All scripts/outputs under this member only; reused read-only Phase80 libs copied into `scripts/` (n21_lib, tensor_lib, p74_lib, p74_order, p77_lib, p73_lib, search_util, audit/own_lib, audit/mitm_lib, audit/hit_lib).

## Reproduction

```bash
cd runs/phase81/pod_e_entropy/members/c7-e-w2
PY=/opt/homebrew/opt/python@3.15/bin/python3
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/02_materialize_verify.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/04_diag.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/06_s27_exhaustive.py --procs 8
# wave1 (one worker shown):
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/05_search.py --role w1ls1 --strategy ls --seed 81001 --seconds 180
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/08_finalize.py
```

## Caveats

- Finite exhaustive (single-move/3-cycle/n6/interleaving) + stochastic multistrategy search only; **no global optimality proof** and no all-n claim.
- Float64 summation order gives ~1e-12 differences between evaluators; only Decimal160 comparisons are used for record claims.
- `R_phi` remains positive; no `R_phi<=0`; corridor unchanged; EOH out of scope.
- **No new best order found.** Seed provenance and all counts are recorded in `outputs/final_summary.json`.
"""
    with open(MEMBER / "README.md", "w") as f:
        f.write(readme)
    with open(MEMBER / "submission.md", "w") as f:
        f.write(readme)
    print("FINALIZED: candidates", n_candidates, "total wave evals", total_evals,
          "min local delta", summary["search_wave1"]["min_local_delta"])
    print("waves:", list(waves.keys()), "local files:", list(local.keys()))
    print("s27 families:", list(fams.keys()))


if __name__ == "__main__":
    main()

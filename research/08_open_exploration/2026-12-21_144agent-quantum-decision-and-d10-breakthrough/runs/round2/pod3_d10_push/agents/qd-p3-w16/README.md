# qd-p3-w16 — Round 2 d=10: exact/tight set-packing optimization on the 134753 support

- **Agent / pod:** `qd-p3-w16`, Pod 3 Round 2 `runs/round2/pod3_d10_push/` (all writes in this directory; round1 only read-only inputs copied under `inputs/`).
- **Subtasks:** column generation / LP / MILP set-packing on the canonical d10 `M=134753` support; per-coset independent inner sets; masters with cross-coset compatibility; pricing of unused cosets. Goal `M>134753` or exact restricted optimum / tight upper bound.
- **Environment:** `CUDA_VISIBLE_DEVICES=""`, pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no new agents, no git, no installs, no protected-path writes; no `__pycache__`.
- **Status:** `completed_negative_no_new_witness` — no witness `M>134753`; no baseline beat; no new corridor movement.

## Headline result

**No improvement above the valid 134753 canonical-PS d10 witness was found.** Best remains
`M=134753` (root `3.25802073729324`, still 340 below the d10 threshold 135093).
Exact structure and optimization evidence (all scripts runnable; outputs captured):

1. **Support decomposition.** First-layer coset view `Z7^10 = Z7^5 (c) × Z7^5 (y)`:
   710 used cosets; fiber-size histogram `{8:335, 19:3, 26:5, 341:5, 348:3, 359:327, 367:32}`.
   Coset conflict graph: 2014 undirected edges; one giant component of 678 cosets plus 32 isolated
   size-367 cosets. **Only 12 distinct (allowed-mask, fiber) types** occur; each type has exactly one
   fiber set and one allowed mask across all its cosets (see `structure_analysis_results.json`).
   Large cosets (341/348/359) are adjacent **only** to small cosets (size-8, plus size-19/26 for
   341/348); no edge joins two large cosets. Size-367 cosets are isolated (allowed mask full grid).
2. **Exact small-allowed optima.** For the small allowed masks (sizes 8,16,28,43) exact HiGHS MILP
   gives `alpha = current fiber size` for every coset: 8 (335 cosets/2 types), 19 (3), 26 (5);
   zero gain. Only one geometry per type: for the allowed-16 type (290 cosets) the induced
   graph on 16 points has alpha=8 with **108 maximum independent sets** (current is one); the
   allowed-8 types have a unique set; size-19 allowed28 and size-26 allowed43 have a unique
   maximum independent set in our enumeration.
3. **Single-coset refill/swap rigidity.** Exact 1-point-addable count is 0 (matches Pod 3).
   Blocker histograms inside allowed masks: large cosets have minimum blocker count 2
   (`size359` types: blocker counts start at 2; `size341`: {1:2,2:127,...}; `size367`: {1:8,2:254,...}).
   Exact r=2 and r=3 union-of-blocker-set scans over all unique large masks found **0 positive
   replacements** (`swap_search_results.json`). Targeted hypergraph LNS (~23k trials/group × 7 groups,
   ~160k trials total) found best gain negative (no positive move; `lns_hypergraph_results.json`).
   Alternative translates of the fiber classes fitting each allowed mask: **1** (the current fiber)
   for every large type; 108 max sets exist only for the allowed-16 size-8 type (all same size 8).
   No superset translate fits any large allowed mask.
4. **Restricted master MILP/LP with cross-coset compatibility (HiGHS).**
   `master_milp.py` builds 32,030 columns: current fiber for all 710 cosets + all 108 maximum
   size-8 sets for each of the 290 size-8/allowed-16 cosets. Cross-coset conflict-pair constraints
   between confusable cosets and incompatible column pairs are included (0 incompatibilities in this
   restricted pool: every one of the 108 size-8 max sets is compatible with all current neighboring
   large fibers). Result: LP relaxation optimum = **134,753.0**; MILP optimum = **134,753** (HiGHS
   status Optimal, gap 0). This is a restricted optimum only (no column > current size exists in the
   generated pool); it is not a global upper bound.
5. **Pricing over unused cosets.** For all 16,097 unused first-layer cosets, the allowed inner mask
   under the current configuration has **total 0 points across all unused cosets** (0 nonempty) — no
   positive column can be added without changing other fibers. Script computes this directly from
   neighborhood masks (`master_milp_results.json`; 73 s). This agrees with the 0 single-addable
   maximality census.
6. **Exact local-exchange MILP / LP status.** The exact local-exchange formulation
   (`local_exchange_milp.py`: box-clique constraints on added points + blocker implication rows;
   optimum = alpha(allowed)-k) is built and recorded; HiGHS MILP and LP relaxations on the large
   allowed masks (11k–15k vars, 30k–31k rows, ~550k nnz) hit the time limit (45/120 s) without
   closing the bound; no exact local upper bound is claimed for those large masks. Small allowed
   masks were solved exactly (above). The raw logs are captured (`local_exchange_test_stdout.txt`,
   `local_exchange_lp_stdout.txt`).

**No candidate `M>134753` was materialized; `witness_path: null`.** No baseline-beating witness, so
no immediate new-witness message was triggered.

## Key exact numbers

- Input witness: `inputs/witness_d10_M134753_canonicalPS.json`, sha256
  `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`, M=134753, d=10.
- Threshold d10 = `135093`; exact `M*10^160 > 32588407547461085^10` is False for M=134753.
- Coset graph: 710 used cosets, 2014 undirected edges, degrees `{0:32, 2:2, 3:11, 4:35, 5:177, 6:250, 7:168, 8:25, 9:10}`; components: 1 giant 678 + 32 isolated.
- Allowed sizes by fiber size: `8: [8..16]`, `19: 28`, `26: 43`, `341: 11619`, `348: 12531`,
  `359: 14123..14981`, `367: 16807`; total single addable 0.
- Blocker histograms (outside allowed points relative to current fiber), e.g. size359 type1:
  `{2:204, 3:1338, 4:2800, 5:3362, 6:3506, 7:2478, 8:738, 9:141, 10:53, 11:2}`;
  all unique types have 1 variant. (Full table in `blocker_analysis_results.json`.)
- Master: 32,030 columns, 710 partition rows, 0 compatibility rows, LP objective 134753.0
  (0.61 s), MILP objective 134753 (1.37 s, gap 0); unused-coset pricing total allowed points 0.

## Exact commands + captured outputs

From this directory:
```bash
$PY -B -W error structure_analysis.py      # -> structure_analysis_results.json, structure_data.npz, coset_graph.npz, structure_analysis_stdout.txt
$PY -B -W error small_allowed_exact.py     # -> small_allowed_exact.json, small_allowed_exact_stdout.txt
$PY -B -W error blocker_analysis.py        # -> blocker_analysis_results.json, blocker_analysis_stdout.txt
$PY -B -W error translation_fit.py         # -> translation_fit_results.json, translation_fit_stdout.txt
$PY -B -W error swap_search.py             # -> swap_search_results.json, swap_search_stdout.txt
$PY -B -W error lns_hypergraph.py 8        # -> lns_hypergraph_results.json, lns_hypergraph_stdout.txt
$PY -B -W error enumerate_columns.py       # -> enumerate_columns_results.json, enumerate_columns_stdout.txt
$PY -B -W error master_milp.py             # -> master_milp_results.json, master_milp_stdout.txt
$PY -B -W error local_exchange_milp.py 4 45  # attempted; time limit (stdout captured)
$PY -B -W error local_exchange_lp.py large   # attempted; LP time limit (stdout captured)
```
All `$PY` are `/opt/homebrew/opt/python@3.15/bin/python3` with `CUDA_VISIBLE_DEVICES=""`; all commands
used `-B -W error`. Round-1 canonical witness and prior w09 base data are copied read-only into
`inputs/` with hashes recorded in `inputs/` sources.

## Honest limitations / blockers

- No new witness; best remains 134753. The master MILP optimum 134753 is **restricted** to the
  candidate columns generated (current fibers + 108 size-8 max sets); it is not a proof of global
  optimality of 134753 nor of `alpha(C7^10)`.
- The exact local-exchange MILP/LP for the large allowed masks was time-limited by HiGHS; no exact
  upper bound for those restricted maximum-independent-set subproblems is certified.
- Alternative size-8 fibers (the 108 max sets) are compatible with all current neighboring large
  fibers in our check; coordinated changes that might expand a neighbor's allowed mask and allow a
  larger large-coset column were not exhaustively resolved before the checkpoint. The initial
  `probe_size8_choices.py` used a neighborhood-intersection test that is too strong for compatibility;
  the master script's point-vs-fiber conflict check is the correct one (0 incompatibility rows).
- Unused-coset pricing was evaluated only under the current configuration (0 allowed points); under
  altered small-fiber choices pricing was not run to completion.
- No baseline-beating claim; no corridor movement.

## Files

`structure_analysis.py`, `structure_analysis_results.json`, `structure_analysis_stdout.txt`,
`structure_data.npz`, `coset_graph.npz`, `small_allowed_exact.py`, `small_allowed_exact.json`,
`small_allowed_exact_stdout.txt`, `blocker_analysis.py`, `blocker_analysis_results.json`,
`blocker_analysis_stdout.txt`, `translation_fit.py`, `translation_fit_results.json`,
`translation_fit_stdout.txt`, `swap_search.py`, `swap_search_results.json`,
`swap_search_stdout.txt`, `lns_hypergraph.py`, `lns_hypergraph_results.json`,
`lns_hypergraph_stdout.txt`, `enumerate_columns.py`, `enumerate_columns_results.json`,
`enumerate_columns_stdout.txt`, `master_milp.py`, `master_milp_results.json`,
`master_milp_stdout.txt`, `local_exchange_milp.py`, `local_exchange_test_stdout.txt`,
`local_exchange_lp.py`, `local_exchange_lp_results.json`, `local_exchange_lp_stdout.txt`,
`probe_size8_choices.py`, `size8_choices_probe.json`, `probe_size8_choices_stdout.txt`,
`inputs/`, `submission.json`, `README.md`.

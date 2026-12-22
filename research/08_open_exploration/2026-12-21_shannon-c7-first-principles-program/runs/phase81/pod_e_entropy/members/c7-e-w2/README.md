# c7-pod-e/p81-w2 -- Phase 81 independent D27 verification + deep 27-coordinate / unfrozen S21 order search

**Member:** `c7-pod-e/p81-w2` (parent `c7-pod-e`, pod `pod_e_entropy`, tree `tree-6be26c8968d658d3`).
**Write scope:** only `runs/phase81/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** FINAL_COMPLETE (parent FINALIZE). Finite exhaustive + stochastic search only; not a global optimality/all-n proof; corridor unchanged.

## Headline

- **Baseline D27 independently materialized and verified:** `K27=block_diag(K21,K6)`, rank **9**, pivots **[0,1,2,3,4,7,11,21,22]**, `D27 = D21 x D6`, size **84931**, direct brute hitting **bad 0 / 40,353,606 = 7^9-1**. Independent direct MITM on K27 (split 13+14) equals product D21xD6 set+weights; D21 two independent MITMs equal (7721); D6 brute 3^6 = MITM (11). `outputs/02_materialize_verify.json`: **33/33 PASS**.
- **NO S21 order strictly below baseline `R_phi21 = 0.94689781016811920848...` was found; 0 candidate orders; NO improvement to n27 record.** Baseline n27 exact `R_phi = 1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102...` (Decimal160). The brief's Decimal80 tail `...8025087` is imprecise beyond ~77 significant digits; float `1.2437452145094772` matches exactly.
- **Independent confirmation of the additive decomposition (also relayed by w1):** D27=D21xD6 and weight law factorizes, so for every 27-permutation pi `R_phi27(pi)=R_phi21(pi|21)+R_phi6(pi|6)` exactly (float residual ~2e-13), and **R2, R_J, R_full are additive as well**; block interleavings are neutral for all metrics. Exhaustive all **720** n6 orders: identity is exact minimum `.29684740434135826`, **96 exact ties**, next distinct `.3121631094`. Hence a strict n27 improvement exists iff an S21 order has lower R_phi.

## Exact baseline metrics (Decimal160, `outputs/02_materialize_verify.json`)

| quantity | value (100 significant digits) |
|---|---|
| `R_phi` | `1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006966575917281` |
| `R2` | `0.7755337971462545657809017993362489146993501591113014963158636178287042901606977713311139204600528268` |
| `R_J` | `0.5620598867419434212207259591342545896439088668100646411057078446006187451055563849622665816901551776` |
| `R_full` | `-0.4200042080601212966433770011139072766982700655228883012304991620732738500281198392772758913477560243` |
| `HminusL` | `2.646311718334069719596827974342518890501243225897386966442000624011757558260953751127666666792965448` |
| `E_a` | `9.265642064456991529096644506390586835436768994174343447091092417975408571272359454379013618434909822` |
| `target` | `5.456190130131173705210753305680260322508057333095943597249841964902170749704568342929098266709213375` |
| `C_full` | `0.006498486846214765926674729140607751192995249099249514131309902640265977307498860090965294831043854467` |
| `Z` | `14.10193071756907996786118252831725689667550907838889977215027584023241491490619473245114060232031991` |

C++ fast evaluator baseline (used for search, float summation): `{'R_phi': 1.2437452145114953, 'R2': 0.7755337971408327}`; own_lib trie_float: `1.2437452145097456`. All float variants differ only by ~1e-12 summation noise; exact comparisons use Decimal160.

## Exhaustive move families

### Direct S27 full evaluator (m=84931), exhaustive single moves (`outputs/06_s27_exhaustive.json`)
- `adjacent_swap`: n=26, improved=0, ties=15, worse=11, min_delta=0.0
- `transpositions`: n=351, improved=0, ties=77, worse=274, min_delta=-3.552713678800501e-15
- `insertions`: n=702, improved=0, ties=230, worse=472, min_delta=-4.440892098500626e-14
- `reversals_all_pairs`: n=351, improved=0, ties=77, worse=274, min_delta=-3.552713678800501e-15
- `reversals_nonadjacent`: n=325, improved=0, ties=62, worse=263, min_delta=-3.552713678800501e-15
- `three_cycles`: n=5850, improved=0, ties=526, worse=5324, min_delta=-3.197442310920451e-14
- exhaustive 720 n6 internal orders with n21 identity: `{'n': 720, 'min_delta': 0.0, 'max_delta': 0.18210085672263787, 'n_improved': 0, 'n_ties': 96, 'n_worse': 624, 'best_value': 1.2437452145114953, 'sec': 10.15}`
- random block interleavings (400 sampled; total C(27,6)=296010): `{'n': 400, 'min_delta': -1.6191492591133283e-12, 'max_delta': 5.435651928564766e-13, 'n_improved': 0, 'n_ties': 400, 'n_distinct_round12': 3, 'all_within_1e-11': True, 'note': 'all C(27,6)=296010 block interleavings are exactly neutral by additive decomposition; 400 sampled with full evaluator'}`
- `metrics_baseline`: `{'R_phi': 1.2437452145114953, 'R2': 0.7755337971408327, 'R_J': 0.5620598867437678, 'R_full': -0.42000420806011896, 'target': 5.456190130131173, 'C_full': 0.006498486846214757}`

### S21 unfrozen internal order (D7721 m=7721), exhaustive single moves (`outputs/04_diag.json`)
- all single moves (210 swaps + 420 insertions + 190 non-adjacent reversals = 820): n=820, improved=0, ties=231, worse=589, min_delta=-4.440892098500626e-14
- by type: `{'swap': {'n': 210, 'ties_le_1e-12': 57, 'min_delta': -3.552713678800501e-15}, 'ins': {'n': 420, 'ties_le_1e-12': 128, 'min_delta': -4.440892098500626e-14}, 'rev': {'n': 190, 'ties_le_1e-12': 46, 'min_delta': -3.552713678800501e-15}}`
- all 3-cycles (2660): n=2660, improved=0, ties=2063, min_delta=-3.552713678800501e-15

## Multistrategy wave1 search on S21 (fresh seeds 81001-81008, 180 s/worker)

Strategies: multistart local descent (ls), ILS, simulated annealing (SA), evolution (evo), exact random 5-coordinate-subset reordering (subset). Fast C++ evaluator: 0.60 ms/eval single core.
- `w1evo1_81007_summary`: evals=87597, local_opts=98, distinct_local_vals=4, best_delta=0.0, elapsed=180.13s
- `w1ils1_81003_summary`: evals=82937, local_opts=38, distinct_local_vals=7, best_delta=-4.440892098500626e-14, elapsed=180.05s
- `w1ils2_81004_summary`: evals=84694, local_opts=37, distinct_local_vals=8, best_delta=-3.197442310920451e-14, elapsed=180.0s
- `w1ls1_81001_summary`: evals=84340, local_opts=42, distinct_local_vals=6, best_delta=-4.440892098500626e-14, elapsed=180.01s
- `w1ls2_81002_summary`: evals=84373, local_opts=41, distinct_local_vals=7, best_delta=-4.440892098500626e-14, elapsed=180.0s
- `w1sa1_81005_summary`: evals=76057, local_opts=9, distinct_local_vals=8, best_delta=0.0, elapsed=180.14s
- `w1sa2_81006_summary`: evals=75505, local_opts=9, distinct_local_vals=8, best_delta=0.0, elapsed=180.07s
- `w1sub1_81008_summary`: evals=79638, local_opts=1, distinct_local_vals=1, best_delta=0.0, elapsed=180.11s
- Total completed-worker order evals: **655141**.
- Local-optima archive by worker (JSONL):
- `w1evo1_81007`: records=98, min_delta=0.004756202766790452, n_within_1e-9=0, strict_below<-1e-9=0, distinct_round10=4
- `w1ils1_81003`: records=38, min_delta=-4.440892098500626e-14, n_within_1e-9=14, strict_below<-1e-9=0, distinct_round10=7
- `w1ils2_81004`: records=37, min_delta=-3.197442310920451e-14, n_within_1e-9=8, strict_below<-1e-9=0, distinct_round10=8
- `w1ls1_81001`: records=42, min_delta=-4.440892098500626e-14, n_within_1e-9=18, strict_below<-1e-9=0, distinct_round10=6
- `w1ls2_81002`: records=41, min_delta=-4.440892098500626e-14, n_within_1e-9=18, strict_below<-1e-9=0, distinct_round10=7
- `w1sa1_81005`: records=9, min_delta=0.00012189739899781671, n_within_1e-9=0, strict_below<-1e-9=0, distinct_round10=8
- `w1sa2_81006`: records=9, min_delta=0.0, n_within_1e-9=2, strict_below<-1e-9=0, distinct_round10=8
- `w1sub1_81008`: records=1, min_delta=0.0, n_within_1e-9=1, strict_below<-1e-9=0, distinct_round10=1
- **Candidates with delta < -1e-9: 0** (`outputs/search/candidates.jsonl`, empty if 0). No strict improvement; all strict nonzero local-optimum deltas are positive (smallest logged positive ~+0.000122; nearest distinct nearby local optima +0.0013..+0.0048); all below-baseline hits are float summation ties (~1e-14). No S21 order below baseline.

## Peer poll (w1 snapshot at finalize)

- w1 `exhaustive_n21.json`: n_moves=22995, n_any_below_baseline=0
- w1 `exhaustive_n27d_basic.json`: n_moves=10530, n_any_below_baseline=0
- w1 `exhaustive_n27c_all.json`: n_moves=63180, n_any_below_baseline=0
- w1's independent exhaustive results agree: no order below baseline.

## Provenance

- Fresh seed block for wave1: **81001-81008**; `outputs/seed_provenance.json`: `{"generated": "2026-12-22 03:51:48", "member": "c7-pod-e/p81-w2", "wave1_seeds": [81001, 81002, 81003, 81004, 81005, 81006, 81007, 81008], "seed_arg_token_hits_in_phase78_80_prior_scripts": 0, "scan_note": "grep -rlE \"(--seed|seed[ =]+)[\"']?8100[1-8]\" phase78 phase79 phase80 (excluding current member) found no seed-argument usage. Raw substring matches of 81001 etc. in large JSON/numeric outputs are incidental digits, not seed declarations.", "fresh": true}`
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

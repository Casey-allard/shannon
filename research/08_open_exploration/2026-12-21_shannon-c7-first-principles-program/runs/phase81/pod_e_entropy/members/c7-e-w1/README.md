# Phase 81 Pod E w1 — D27 materialization, order structure, exhaustive + SA/ILS/beam order search

Member `c7-pod-e/p81-w1`; pod `pod_e_entropy`; parent `c7-pod-e`; tree `tree-6be26c8968d658d3`.
Pinned env: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Result first

- **NO strict R_phi improvement below the n27 identity baseline.** The exact record remains the identity block order of `K27 = blockdiag(K21, K6)` with `R_phi = 1.24374521450947723254340422972370701946694620926202771671489840924906060680251688...` (Decimal, guard precision 125; `float = 1.2437452145094772`).
- **250,936 order evaluations** with 0 strict improvements: 154,231 in 8 fresh-seed search workers (seeds `811001–811008`, 60 s each) + 96,705 in exhaustive one-move families (n21 22,995; n27 composite-exact 63,180; n27 direct C++ 10,530).
- **All float-lower events are exact ties** at the float summation-noise level: `~4e-14` for n21 / `~5e-12` for n27. Independent w5 Decimal audit of 16 unique n21 projections from our exhaustive top-20: 16 ties, 0 lower, 0 higher. Our own Decimal audit of 26 further near-band n21 projections (from state archives): 26 ties at tolerance `1e-100`; the only nonzero raw deltas were `±1e-124` (one ulp at working precision 125) and shrink to `3e-154` at working precision 155 — pure rounding noise.
- Corridor unchanged; no global proof; no unconditional Theta; EOH out of scope.

## Baseline exact validation (`outputs/final_validation.json`, 30/30 PASS)

`K27` is block diagonal with the canonical n21 `D7721` RREF (rank 7, pivots `[0,1,2,3,4,7,11]`, hitting bad 0 / 823,542) and `K6 = [[1,0,3,4,6,2],[0,1,0,3,2,0]]` (rank 2, pivots `[0,1]`, hitting bad 0 / 48).

| check | result |
| :--- | :--- |
| K27 RREF/rank/pivots | already canonical RREF; rank 9; pivots `[0,1,2,3,4,7,11,21,22]` |
| hitting | K21 brute bad 0 / 823,542; K6 brute bad 0 / 48; **full brute over all 7^9−1 = 40,353,606 nonzero coefficients of K27: bad 0**, hit 40,353,606 (25.0 s) |
| D27 materialization | exact product `D27 = D21 × D6`: \|D21\|=7,721, \|D6\|=11, \|D27\|=**84,931**; all rows unique; digits in `{0,1,6}`; all in `ker K27`; weight = nonzero count; exact product array equality |
| D27 SHA-256 | `a9bcdea1268f0c2d62efc198474ee05ae217d750d78597a0fb741baf4e517f29` |
| weight histogram w=0..27 | `[1,0,0,4,8,16,26,60,108,232,446,692,1170,1838,2906,4522,5964,7298,9058,11076,12500,11774,8508,4524,1704,428,64,4]` |
| C++ trie identity (D27, n=27) | `R_phi = 1.243745214513619`, `R2 = 0.7755337971438943` (float sums; differ from Decimal by `~4e-12` / `~2e-12` summation noise) |
| pure-Python trie identity | `R_phi = 1.2437452145076175`, `R2 = 0.7755337971436145`, `R_J = 0.5620598867413085`, `R_full = -0.42000420806011896` |

### Decimal exact baseline (prec 100, guard 125; 80 fractional digits)

- `R_phi = 1.24374521450947723254340422972370701946694620926202771671489840924906060680251688`
- `R2    = 0.77553379714625456578090179933624891469935015911130149631586361782870429016069777`
- `R_J   = 0.56205988674194342122072595913425458964390886681006464110570784460061874510555638`
- `R_full= -0.42000420806012129664337700111390727669827006552288830123049916207327385002811984`
- `E_a   = 9.26564206445699152909664450639058683543676899417434344709109241797540857127235945`
- `target= 5.45619013013117370521075330568026032250805733309594359724984196490217074970456834`
- `C_full= 0.00649848684621476592667472914060775119299524909924951413130990264026597730749886`
- `Z     = 14.10193071756907996786118252831725689667550907838889977215027584023241491490619473`

Note: the brief's Decimal80 R_phi matches our value for the first ~73 fractional digits (`...0606068025`); its last ~7 digits are precision noise in the brief's underlying computation. Our 80-digit value agrees with w5's independent Decimal120 value (`...0606068025168781020069665...`) and matches all other brief prefixes. Float brief value `1.2437452145094772` is reproduced.

## Block additivity / decomposition theorem (key structural finding)

`D27 = D21 × D6` with product weight law `u1^{wt21+wt6} = u1^{wt21}·u1^{wt6}`. For any permutation `π` of the 27 coordinates, let `π|21`, `π|6` be the relative orders of the two blocks. Then

`R_phi27(π) = R_phi21(π|21) + R_phi6(π|6)`,

and identically `R2`, `R_J`, `R_full` add (`E_a`, `target` add; `C_full`, `Z` multiply). Proof sketch: when revealing the next coordinate of one block, the conditional distribution of that block's prefix given the other block's prefix is unchanged (independence); the parent collision probability `C` and the expected `φ(C)` at that step depend only on the depth and relative order inside that block. Hence interleaving is completely neutral for all four objectives, and the 27-coordinate order problem reduces exactly to `S_21 × S_6`.

Numerical verification: 12 random 27-permutations direct C++ D27 vs composite `r21+r6` agree to `<4e-12`; direct Decimal n27 identity equals Decimal n21+n6 to `<2e-119`; direct n27 `R+j` etc. verify all checks in `outputs/final_validation.json` (`decimal_additive_*`).

**n6 solved exactly:** all 720 orders of D6 evaluated in Decimal: identity is the exact minimum
`R_phi6 = 0.29684740434135802405932432586705963257454652248374768939327818549659820128161951`
(96 orders tie exactly; next distinct value `0.312163109445988250382016...`). The n21 identity value is
`R_phi21 = 0.94689781016811920848407990385664738689239968677828002732162022375246240552089736...`.
Their sum is exactly the n27 baseline. Therefore any strict n27 improvement requires an n21 order with `R_phi21 < 0.94689781016811920848...`.

## Exhaustive one-move families (identity start, margin 1e-9)

`baseline_identity` values: n21 `0.9468978101682843` (C++), n27c `1.2437452145096426` (composite), n27d `1.243745214513619` (direct C++).

| space | families | evals | below margin | tie | worse | file |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| n21 | adj swaps 20, transpositions 210, insertions 400 unique, reversals 210, block swaps 1540, 3-cycles 2660, double transpositions 17955 | 22,995 | **0** | 1,930 | 21,065 | `outputs/exhaustive_n21.json` |
| n27 composite-exact | same 7 families: adj 26, trans 351, ins 676, rev 351, block 3276, 3-cycles 5850, double trans 52650 | 63,180 | **0** | 4,137 | 59,043 | `outputs/exhaustive_n27c_all.json` |
| n27 direct C++ | adj swaps, transpositions, insertions, reversals, block swaps, 3-cycles | 10,530 | **0** | 1,700 | 8,830 | `outputs/exhaustive_n27d_basic.json` |

Tie counts agree between composite and direct C++ for every common family. All top-20 low values are within float noise of baseline (argmin e.g. n21 insertion `[0..7,18,8..17,19,20]`).

## Search results (fresh seeds 811001–811008, 60 s each, 8 workers)

| worker | seed | algorithm | order evals | best | delta vs baseline | strict imps |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| sa21 | 811001 | SA on S21 (3 chains, T0 cycles) | 11,559 | 0.9468978101682843 | 0.0 | 0 |
| sa21low | 811002 | low-T SA on S21 | 11,713 | 0.9468978101682399 | −4.44e-14 (noise) | 0 |
| ils21 | 811003 | ILS: full swap descent + insertion/reversal polish (5 iters, 38 descent steps) | 11,265 | 0.9468978101682399 | −4.44e-14 (noise) | 0 |
| lahc21 | 811004 | late-acceptance hill climbing (L=2000) | 12,032 | 0.9468978101682399 | −4.44e-14 (noise) | 0 |
| evo21 | 811005 | evolutionary OX crossover+mutation (pop 80, 159 generations) | 11,240 | 0.9468978101682399 | −4.44e-14 (noise) | 0 |
| beam21 | 811006 | exact incremental prefix beam over subsets (8 passes, B 16–256) | 74,029 | 0.9468978101682843 | 0.0 | 0 |
| sa27c | 811007 | direct S27 SA with composite exact evaluator (10,873 composite orders) | 21,746 | 1.243745214509598 | −4.46e-14 (noise) | 0 |
| sa27d | 811008 | direct C++ S27 trie SA | 647 | 1.2437452145136154 | −3.55e-15 (noise) | 0 |

Plus a 60 s smoke run (`seed 811900`, not counted in the production table) verified all 8 roles and exit codes. All production workers exit 0 (`outputs/logs/_exits_search.txt`), state checkpoints complete under `outputs/states/`, records under `outputs/queue/`.

## Exact audit of near-band candidates

- w5 independent audit (`../c7-e-w5/outputs/ptc_phase81_w1_top20_exact_n21_audit.json`): 16 unique n21 projections from w1 exhaustive n27c top-20 → **0 strictly lower, 16 exact ties, 0 higher**.
- w1 own audit (`outputs/decimal_audit_state_candidates.json`): all 26 near-band state-archive n21 projections not already in w5's 16 → 26 ties under tolerance `1e-100`; raw deltas at most `2e-124` (rounding floor); prec-130 recheck of two nonzero-delta candidates gives `−3e-154` and `+1e-154` (`outputs/decimal_audit_prec130_recheck.json`).
- Therefore the exact best record stays the identity block order; all lower float events are tie noise, not improvements.

## n33 / n36 note

By the same product theorem, `R_phi(n21 ⊕ n12) = R_phi21(π21)+R_phi12(π12)` and `R_phi(n21 ⊕ n15) = R_phi21(π21)+R_phi15(π15)`. w3 independently searched n12 (12,523 evals) and n15 (20,811 evals) candidate orders (`../c7-e-w3/outputs/03_search_n12.json`, `03_search_n15.json`): identity best for both (n12 `R_phi=0.559088`, n15 `R_phi=0.687485`), no lower candidate order; n33/n36 baseline sums match the brief (`1.5059860904577344`, `1.6343827662191055`). w1 did not run separate n33/n36 computations beyond this cross-reference.

## Files

- `README.md`, `submission.json`, `submission.md`
- `scripts/`: `n27_lib.py` (K27, D27 materialization, generic C++ trie wrapper, pure-Python stats, `default_phi`), `order_eval.cpp` + `liborder_eval.dylib`, `enumerate_moves.py`, `search_orders.py`, `decimal_stats.py`, `validate_n27.py`, `audit_n21_candidates.py`, `finalize_p81w1.py`, `run_search_p81w1.sh`, plus reused `n21_lib.py`, `tensor_lib.py`, `p74_lib_ref.py`.
- `outputs/`: `baseline_n27_candidate.json`, `final_validation.json`, `best_overall.json`, `search_summary.json`, `exhaustive_n21.json`, `exhaustive_n27c_all.json`, `exhaustive_n27d_basic.json`, `state_candidates_summary.json`, `state_near_n21_projections.json`, `decimal_audit_state_candidates.json`, `decimal_audit_prec130_recheck.json`, `states/`, `queue/`, `logs/`.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase81/pod_e_entropy/members/c7-e-w1
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/validate_n27.py
$PY -B -W error scripts/enumerate_moves.py --space n21 --workers 5 --out outputs/exhaustive_n21.json
$PY -B -W error scripts/enumerate_moves.py --space n27c --workers 3 --out outputs/exhaustive_n27c_all.json
$PY -B -W error scripts/enumerate_moves.py --space n27d --families adjacent_swaps,transpositions,insertions,reversals,block_swaps,three_cycles --workers 4 --out outputs/exhaustive_n27d_basic.json
bash scripts/run_search_p81w1.sh 60
$PY -B -W error scripts/finalize_p81w1.py
```

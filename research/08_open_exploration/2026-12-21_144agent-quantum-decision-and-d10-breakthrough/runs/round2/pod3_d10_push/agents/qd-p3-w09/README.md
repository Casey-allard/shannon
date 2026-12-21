# qd-p3-w09 — Round 2: alternate d=5 M=367 families with high private-pair count t

- **Agent:** `qd-p3-w09` (Pod 3, d=10 seat; Round 2 write scope: this directory only)
- **Environment:** `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
- **Status:** `computer-assisted (exact arithmetic + bounded heuristic search)`.
- **Round-1 directory is read-only input only** (used for the 21-code census and
  baseline comparisons). No git, no installs, no new agents, no protected paths.

## Round-2 headline (honest)

Found **3 distinct fresh exact d=5 M=367 independent sets with private-pair
count `t_priv = 15`** (beyond the round-1 maximum 12 and the 21-code library).
This is still below the target `t >= 21` (or asymmetric `t1*t2 >= 404`):
**`t_priv = 15` gives at most `t1*t2 = 225` and no d10 witness > 134753 was
found. No baseline-beating witness was found.**

All three t=15 codes have exact maximum **valid selected-pair count `t = 10`**
in any partial Gao orientation (not 15). Their best exact translation/cross-code
auxiliary Gao profiles at `t=10` give only:

| fresh code sha256 | t_priv | valid orientations max t | best t=10 min overlap | s | exact best profile `(a,t,s,o,h,v)` | d10 M |
|---|---:|---:|---:|---:|---|---:|
| `feb8e9b317622f3f6f802f8127660fa3fef311f1961461168a2bc841c3280e26` | 15 | 10 | 7 | 360 | `(367,10,360,330,15,15)` | **134649** |
| `8a6c2c8c34285b0c377245255849df5150be88c7d6cb27429c7ff2c3b8951821` | 15 | 10 | 8 | 359 | `(367,10,359,330,14,15)` | **134629** |
| `108e2cb0b7068662f0482e4d856ce5ad1ef0b44d86d2b21317573be5fab694df` | 15 | 10 | 7 | 360 | `(367,10,360,330,15,15)` | **134649** |

These are **below** the canonical-PS value 134753 and the d=10 baseline
threshold 135093. No pinned-verifier claim is made for a >134753 witness
(none exists); the fresh d5 codes themselves were exact-verified as
independent (0 conflicts) and their private-pair censuses exact-checked by
the scripts below.

## Atomic wrap-up check (saved data only)

Requested check: whether any valid orientation of the 3 fresh codes with
selected `t >= 11` can reach `M = 134689 + t(t - 734 + 2s) > 134753`.

- **No valid orientation with selected `t >= 11` exists for any of the 3
  codes.** The exact full backtracking counts saved in
  `count_valid_t15_stdout.txt`, `count_valid_t15_seed2_stdout.txt`,
  `count_valid_t15_seed107_stdout.txt` have maximum selected `t = 10`
  (240 / 480 / 240 orientations respectively at t=10; counts at t=11..15 are
  zero).
- **At `t=10` (all orientations screened in saved `cross_aux_*_t10.json`):**
  required for `>134753` is `s >= 366`; the exact best over translations of
  all 22 known codes (21 prior + the fresh code itself) was `s=360, 359, 360`
  → `M=134649, 134629, 134649`, all below 134753. No pinned witness produced.
- **Caveat (honest, not claimed as checked):** for `t <= 9` and `s <= 367`,
  only `t=9, s=367` could exceed 134753 (`M = 134770`); t=9 orientations
  (3,480 / 5,040 / 3,480) were not exhaustively screened across auxiliary
  families in Round 2, and no arbitrary-X search was run for these fresh
  codes. `s >= 368` would require a d5 independent set >367, none was found
  (all 3 codes are size 367; all greedy/SA/LNS searches stayed at size 367).

## Fresh codes found (saved JSONs)

1. `t_best_seed1.json` (also `t_best_seed103.json`, `t_anneal_best_seed2.json`,
   `t_lns_best_seed7.json`, `t_2swap_best_seed5.json`):
   hash `feb8e9b3...380e26`, `t_priv=15`, found from the prior t=12 code
   (`26172bddbfb2`) by `t_hillclimb.py 20 1` at step 130 (t 12→13→15 in 0.7 s).
   Valid orientation counts by t: `{1:30, 2:372, 3:2492, 4:9910, 5:24178,
   6:36062, 7:31748, 8:15332, 9:3480, 10:240}` (total 123,844).
2. `t_best_seed2.json` (same set as `t_best_seed3/4/102/110.json`):
   hash `8a6c2c8c...951821`, `t_priv=15`, overlaps code 1 in 366/367 points.
   Valid orientation counts: `{1:30, 2:374, 3:2534, 4:10258, 5:25664,
   39640, 7:36720, 8:19224, 9:5040, 10:480}` (total 139,964; key 6=39640).
3. `t_best_seed107.json`:
   hash `108e2cb0...a694df`, `t_priv=15`, overlaps codes 1/2 in only 5/367
   points (a distinct basin); found by `t_hillclimb.py 30 107 7` starting from
   round-1 code index 7 (a t=7 code). Valid orientation counts identical to
   code 1 (total 123,844, max t=10).

No fresh `t_priv >= 16` code was found. No d=5 independent set of size >367
was found.

## Exact commands and captured outputs

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod3_d10_push/agents/qd-p3-w09
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""

$PY -B -W error t_hillclimb.py 20 1                  # found t=15 (seed1)
$PY -B -W error t_hillclimb.py 45 2                  # found t=15 (seed2)
$PY -B -W error t_hillclimb.py 45 3                  # found t=15 (seed2)
$PY -B -W error t_hillclimb.py 45 4                  # found t=15 (seed2)
$PY -B -W error t_hillclimb.py 30 101 1              # X5 start: stuck t=10
$PY -B -W error t_hillclimb.py 30 102 2              # lib_01 start: t=15 seed2
$PY -B -W error t_hillclimb.py 30 103 3              # t=15 seed1
$PY -B -W error t_hillclimb.py 30 106 6              # canonical start: stuck t=10
$PY -B -W error t_hillclimb.py 30 107 7              # found distinct t=15 seed107
$PY -B -W error t_hillclimb.py 30 110 10             # t=15 seed2
$PY -B -W error t_anneal.py 60 2 t_best_seed1.json   # 39,952 iters, best t=15
$PY -B -W error t_2swap.py 60 5 t_best_seed1.json    # 17,251 iters, 113 kicks, best t=15
$PY -B -W error t_lns.py 60 7 t_best_seed1.json      # 42,695 iters, best t=15
$PY -B -W error t_lns.py 45 8 start_X5_t10.json      # 39,133 iters, stuck t=10
$PY -B -W error structured_starts.py 25
$PY -B -W error count_valid_new.py t_best_seed1.json
$PY -B -W error count_valid_new.py t_best_seed2.json
$PY -B -W error count_valid_new.py t_best_seed107.json
$PY -B -W error cross_aux_newcode.py t_best_seed1.json 10
$PY -B -W error cross_aux_newcode.py t_best_seed2.json 10
$PY -B -W error cross_aux_newcode.py t_best_seed107.json 10
$PY -B -W error k2_alpha8_probe.py 2 100            # first pass
$PY -B -W error k2_alpha8_probe.py 10 100           # 59/62 exact no size8, 3 timeout
$PY -B -W error k2_alpha8_milp.py 20                # plane48 optimal7; 6,55 timeout
```

Stderr/stdout captures for all runs are alongside this README
(`*_stdout.txt`, `*_stderr.txt`), including `t_hillclimb_seed1/2/3/4/101/102/103/106/107/110_*`,
`t_anneal_seed2_*`, `t_2swap_seed5_*`, `t_lns_seed7/8_*`, `structured_starts_*`,
`count_valid_t15*`, `cross_aux_*_t10*`, `k2_alpha8_*`, `k2_probe_test_*`.

## Search methods and exact results

### New objective: private-pair count t via 1-swaps / SA / 2-swaps / LNS

- `t_hillclimb.py` (incremental conflict-count arrays over `Z7^5`, exact
  `cnt[v]=|N[v] cap S|`): starts from each of the 21 R1 codes, moves along
  valid 1-swaps `r -> q` where q is an outside private neighbor of r
  (`cnt[q]=1`), greedily improving t. Several starts converge to t=15;
  canonical (t=8) and X5(t=10) starts stick at t=10.
- `t_anneal.py`: Metropolis annealing over all 1-swap private moves from t=15;
  39,952 iterations (60 s) did not exceed t=15.
- `t_2swap.py`: exact 2-codeword exchange neighborhood at t=15 codes:
  code1 has 88 valid 2-swaps (t_new histogram {14:2,13:6,12:16,11:17,10:12,9:22,8:13}),
  code2 has 89 (best t_new=14); no 2-swap increases t above 15. 60 s run with
  113 random 2-swap kicks + 1-swap annealing kept best t=15.
- `t_lns.py`: ruin-and-recreate (remove k random codewords or kick an outside
  vertex with <=3 conflicts, greedy random refill). From code1: 42,695
  iterations, 20,060 accepted, 22,684 size-367 successes, best t=15.
  From X5 (t=10): 39,133 iterations, best t=10. No size>367 ever appeared.

### Structured fresh-code attempts

- `structured_starts.py` (`structured_starts_output.json`):
  - `d4 M=108` x each of the 7 maximal independent triples in `C7` = 324-point
    cores; 210 random greedy maximal extensions all ended at size **324**
    (all 7 triples; no growth).
  - `d6 M=1120` slices along all coordinates (42 slices, 210 greedy trials):
    maximum maximal-extension size **309**.
  - No fresh 367-code (and no >367) came from these grafting families.
- `k2_alpha8_probe.py` / `k2_alpha8_milp.py` (read-only prior
  `pod2_d5_push/agents/lq-pod2/lead_k2_all_valid.npz`): the 62 k=2 linear
  quotient planes with greedy independent set 7 (M=343; theta allows 8 ->
  M=392) were tested for exact independent set 8 in the 343-vertex quotient:
  - bitset branch-and-bound (10 s/plane): **59/62 proved exact no size 8**;
    3 timed out (planes 6,48,55; sparse |F|=122/128).
  - HiGHS MILP (20 s/plane) on the 3 timeout planes: plane 48 **Optimal
    max=7**; planes 6 (incumbent 7) and 55 (incumbent 6) hit time limit.
  - Thus **60/62 planes exactly closed with no size-8**; 2 planes remain
    open/time-limited. **No M=392 witness was found** (so no baseline beat
    from this family).

### Round-1 reference values (unchanged)

Canonical PS `I5` + `X5` profile `(367,8,367,322,26,19)` -> M=134753;
verified best seed family 134705; alternate R1 code 134714. The three fresh
t=15 codes do not improve on these (best exact translation/cross-code Gao
bound 134649 at t=10, s=360).

## Honest limitations

- The t-search is bounded heuristic SA/hill-climb/LNS/2-swap, not an
  exhaustive proof that no d=5 M=367 code has `t>=16` or that no t>=21 code
  exists. No proof of `alpha(C7^{boxtimes 5}) = 367`.
- For the fresh t=15 codes only the t=10 orientations (240/480/240) were
  screened across translations of all 21 prior codes + the new code itself;
  lower-t orientations were not exhaustively screened (their best possible
  translation M is below 134753 unless s is very high, and no s=367 hit was
  found at t=10). No arbitrary auxiliary-set local search was run in Round 2
  for these codes.
- k=2 quotient: 2 of 62 promising planes remain open at the 20 s MILP/10 s
  B&B limits (not proved infeasible). All other k=2 planes were only greedily
  screened in the prior campaign; not redone here.
- No new witness M>134753 was produced, so no pinned-verifier certification
  was required or claimed for a new record. Exact code/private-pair/profile
  computations are internal exact integer arithmetic (no floats except FFT
  cross-correlation rounded to integers and exact-reported profiles computed
  directly by set arithmetic).
- All writes are confined to this Round-2 directory. (A shell-precedence
  mistake created six empty/error log files in the workspace root; they were
  removed immediately and no data or other path was modified.)

# lq-p2-w08 — Periodic k-point / coset-basis (Bragg) torus packings, d=5..8

## Outcome (exact, verified)

No periodic-subgroup / k-point coset candidate beats the certified baseline or the
same-d discrete record. Best **exactly verified** rational continuous-torus
witnesses found by this worker's periodic coset-basis family:

| d | witness | M | structure | min cyclic L_inf | beats baseline? |
|---:|---|---:|---|---:|---|
| 5 | `witness_d5_M343.json` | 343 | H order 49 (dim 2), k=7 cosets | 1 | no (target 368) |
| 6 | `witness_d6_M1029.json` | 1029 | H order 49 (dim 2), k=21 cosets | 1 | no (target 1198) |
| 7 | `witness_d7_M3430.json` | 3430 | H order 343 (dim 3), k=10 cosets | 1 | no (target 3904) |
| 8 | `witness_d8_M7203.json` | 7203 | H order 343 (dim 3), k=21 cosets | 1 | no (target 12721) |

All four pass exact `Fraction` cyclic-L_inf verification (`pod2_exact.verify_torus`,
min_sep = 1), exact `Z_7^d` discrete verification (`verify_discrete`), and the
campaign-root `checks/verify_lower_and_quantum.py --witness` (4/4 accepted,
`campaign_verifier_output.txt`). sha256 values are in `submission.json` and
`verification_report.json`.

## Method

1. **Equivalence used.** Work on scaled torus `T=(R/7Z)^d`, separation >=2;
   discrete integer points correspond to torus points `x = X/2` in `[0,7/2)^d`.
   Half-grid rounding `R(2x)=floor(2x+1/2) mod 7` maps every valid continuous
   packing to a zero-conflict `Z_7^d` code of the same M (lead/w13 lemma,
   independently checked), so `M_torus(d)=alpha(C7^{boxtimes d})` and the
   continuous/periodic search cannot exceed the discrete record in the same d.
2. **Periodic coset ansatz.** Choose a valid linear subspace `H <= F_7^d`
   (`H cap {-1,0,1}^d = {0}`), let `D = phi({-1,0,1}^d)` in the quotient
   `F_7^d/H`. Independent sets of size k in the quotient Cayley graph lift to
   codes of size `M = k * 7^r` invariant under `H` (`coset_common.py`,
   `search_periodic.py`). Search: randomized greedy + ruin-and-recreate local
   search (`search_H_list.py`, `explore_cosets.py`); exact MILP for the d=5
   r=2 quotient (`mis_milp.py`, HiGHS; k=7 optimal for 3 of 4 tested H, one
   timed out).
3. **Line scan d=5 (r=1, order 7).** All 2801 projective lines enumerated
   (`scan_lines.py`): 2680 valid; `|D|` in {189,207,219,225,227,231,235,237,239,241,243};
   local search on lowest-|D| lines gave only M=224 (k=32), generic H gave
   M=315 (k=45); neither reaches M>=368. Full table in `candidates/lines_d5.json`.
4. **Exhaustive N=2 lattice check d=5.** Subgroups of `(Z_14)^5` of order
   `392=2^3*7^2` split by CRT as `H_2 x H_7` (dim 3 over F_2, dim 2 over F_7).
   Checking all 155 dim-3 subspaces of F_2^5 against all 140050 dim-2 subspaces
   of F_7^5 (`search_N2_d5.py`) gives **0 solutions** (`candidates/N2_d5_solutions.json`).
   Since 392 is the only divisor of `14^5` in `[368,525]`, no N=2 rational
   lattice packing in d=5 can beat threshold 368.

## Commands (environment lock applied to every run)

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
       OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error search_periodic.py 5 1 53 3 25 12   # best k=45 -> M=315
$PY -B -W error search_periodic.py 5 2 8 8 8 14     # best k=7  -> M=343
$PY -B -W error search_H_list.py 5 1 53 candidates/H_d5_r1_best.json 12 21 8
$PY -B -W error mis_milp.py 5 2 4 14 30             # exact k=7,6,7 (4th time limit)
$PY -B -W error scan_lines.py 5                     # all 2801 lines
$PY -B -W error search_N2_d5.py                     # 0 order-392 subgroups
$PY -B -W error search_periodic.py 6 2 25 3 25 31   # k=21 -> M=1029
$PY -B -W error search_periodic.py 7 3 12 3 20 32   # k=10 -> M=3430
$PY -B -W error search_periodic.py 8 3 38 1 3 41    # k=21 -> M=7203 (bounded 3s)
$PY -B -W error make_witnesses.py                   # exact verify + hash, ALL_OK True
(cd ../../../../.. && $PY -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round1/pod2_torus_highd/agents/lq-p2-w08/witness_d5_M343.json \
  --witness runs/round1/pod2_torus_highd/agents/lq-p2-w08/witness_d6_M1029.json \
  --witness runs/round1/pod2_torus_highd/agents/lq-p2-w08/witness_d7_M3430.json \
  --witness runs/round1/pod2_torus_highd/agents/lq-p2-w08/witness_d8_M7203.json)
```

## Captured outputs

- `make_witnesses.py`: `d5 M343 minsep=1`, `d6 M1029 minsep=1`, `d7 M3430
  minsep=1`, `d8 M7203 minsep=1`; `ALL_OK True`; all `beats_baseline=False`.
- `campaign_verifier_output.txt`: `checked=4, passed=4, failed=0,
  accepted_as_certificate=4`.
- `out_d5r2.log`, `out_d6r2.log`, `out_d7r3.log`: per-H local-search best k.

## Honest status / blockers

- Nothing here is a record improvement: M values are below the d=5..8
  thresholds 368/1198/3904/12721. Structural equivalence means only a larger
  same-d discrete `Z_7^d` code can move the certified lower bound; periodic
  torus packings, rationals at any denominator, and off-grid perturbations
  round to discrete codes.
- d=8 result is only a 3s bounded greedy (k=21 of target k=38); no claim of
  optimality for periodic families in d=6..8.
- `mis_milp.py` exactness for d=5 r=2: 3 H solved to optimality (k=7,6,7); one
  H hit the 30s time limit at incumbent k=6. No k=8 found in any search.

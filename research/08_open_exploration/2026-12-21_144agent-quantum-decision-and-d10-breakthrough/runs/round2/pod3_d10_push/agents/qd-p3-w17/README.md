# qd-p3-w17 — Round 2: d=10 domain-wall / cyclic-layer / piecewise-lattice constructions

**Agent:** `qd-p3-w17` (Pod 3 `pod3_d10_push`, Round 2)
**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
**Write scope:** `runs/round2/pod3_d10_push/agents/qd-p3-w17/` only (round 1 read-only).
**Inputs (read-only copies in `inputs/`):** d5 seed M=367, canonical PS d5 M=367
(extracted read-only from `round1/.../qd-p3-w02/input_w09_base_data.json`,
`canonical_PS_I5`), d4 seed M=108, d6 seed M=1120, d10 canonical-PS witness
M=134753, d10 seed M=134705. Pinned Python
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`.

## Headline (honest)

**No valid d=10 candidate above M=134753 and no baseline-beating witness was
produced.** Best new valid constructions built from the assigned families are
**below** the seed 134705 / PS 134753 (best new implied code M=120743 from the
d4-factor cyclic lift / pure-fibre tensor independent set). Every family tried
is quantitatively far from the threshold 135093 (+340 over 134753) or even from
the seed: the d5×d5 product tile is 134689, and the assigned
domain-wall/cyclic/piecewise constructions only reach 95k–121k.

Targets: baseline threshold **d10 = 135093**; any new record needs **≥134754**.

## Exact commands (from this directory)

```bash
MY=".../runs/round2/pod3_d10_push/agents/qd-p3-w17"; cd "$MY"
PY=/opt/homebrew/opt/python@3.15/bin/python3
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/factor_shift_matching.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/cyclic_lift_d5block.py 40 8
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/cyclic_lift_factor.py d4 80 5
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/cross_code_matching.py 150
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/direct_product_mis.py --t5 6,0,5,1,0 --t4 0,1,5,6 --trials 8 --budget 50
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/true_product_mis.py --t5 6,0,5,1,0 --t4 6,6,3,6 --trials 8 --budget 60
```

Pinned verifier `checks/verify_lower_and_quantum.py` was not needed for a new
record (none exists); the read-only M=134753 witness was verified in Round 1
and is copied unchanged as an input only.

## Families tried and exact results

### 1. Factor shift-conflict graphs for two-translate products (`factor_shift_matching.py`)

For a d5/d4 block A define G_A(t) (bipartite, A vs A, edge iff `a-a' ∈ t + box`).
A perfect matching in both factors implies a perfect matching in the tensor
product, so the union of a product tile `A×B` with its translate `(A+t)×(B+u)`
cannot exceed `|A||B| = 134689 < 134753`.
- d5 seed A (367): exact conflict counts for all 16564 outside-box shifts;
  **~4,700 lowest-conflict shifts tested within the 120 s budget, all have a
  perfect matching (ν=367, deficiency 0)**; minimum conflict count 697.
  *(Caveat: the JSON field `tested` records the full shift list length 16564 by
  a script bookkeeping slip; only the top ~4,700 were actually matched.)*
- d4 seed A (108): **all 2320 outside-box shifts tested, all perfect matching
  (ν=108, deficiency 0)**; minimum conflict count 169.
- Consequence: the two-translate product-union ceiling is exactly the product
  size 134689 on every shift tested — no gain over the seed, far below 134753.

### 2. Cross-code two-block products, seed vs canonical PS (`cross_code_matching.py`)

`P=A×B`, `P'=(A'×B')+(t,u)` with `A,A',B,B' ∈ {seed367, PS367}`; cross-conflict
graph is the tensor product of the two factor shift graphs. **150 lowest-conflict
shifts tested for each of the 4 ordered pairs, all with ν=367, deficiency 0,
0 isolated vertices**:
- seed→PS: min conflict 1862; PS→seed: 1862; PS→PS: 696; seed→seed: 697.
Since the factor graphs have perfect matchings, the tensor product has a perfect
matching, so the maximum independent set of the union is `2N−N = N = 134689`
on all tested shifts — no new record.

### 3. Cyclic layer-phase lift `S={(s,c+s·δ)}` with s∈Z7 over the d9 block `A5×A4`

For `C' ⊂ A5×A4` with `(C'−C') ∩ (δ+box9) = ∅`, `S` is an exact independent
set in Z7^10 of size `7|C'|`. Needs `|C'|≥19251` for a new record and
`≥19299` for the baseline threshold 135093.

**(a) Pure-fibre reductions (exact MILP).**
- d4 factor: `C'=A5×U4`, U4 independent in the 108-vertex conflict graph
  `K_t` (edges diff ∈ ±t+box4). **Exact HiGHS MILP on the 80 lowest-conflict
  shifts: optimal α = 47 max** at t=[6,6,3,6] (edges 205; `best_U_d4.npy`).
  Implied d10 code `7·367·47 = 120743` (<134705 seed). Need u≥53
  (`7·367·53=136157`): **not reached**.
- d5 factor: `C'=U5×A4`, U5 independent in the 367-vertex graph K_t. Top 40
  shifts, HiGHS MILP 8 s each: **incumbent α = 147–148** (all status 1 = time
  limit, not proven optimal); best u=148 at t=[0,6,0,5,6] (`best_U_d5.npy`),
  implied M `7·148·108=111888`. Need u≥179 (`7·108·179=135324`): **not
  reached**. Best greedy 131–140.

**(b) Full tensor-product independent set over `C'=A5×A4` (exact conflict graph).**
Exact true conflict graph (directed factor relations E5(t5), E4(t4)):
**39636 vertices, 142885 edges, avg degree 7.21** for t5=[6,0,5,1,0],
t4=[6,6,3,6]; directed factor edge counts 697 and 205.
- Exact greedy seed `U4×A5`: **17249** independent (verified `independent_bad=0`);
  this is the same M=7·17249=120743 implied d10 code.
- 8 randomized/degree greedy trials best **17249**; 1-for-many local improvement
  (60 s) stayed **17249** (maximal in tested neighbourhood).
- Threshold `|C'|≥19299` (M≥135093) / `≥19251` (new record): **not reached**;
  gap at least 2050 in C'. The independent set search is bounded, not an
  optimality proof for the tensor graph.
- For reference, a deliberately over-constrained symmetric product graph
  (235586 edges, avg deg 11.89) has independent sets ~13.6k; the true graph's
  independently verified best is 17249. (An earlier directed-CSR bug produced
  invalid oversized "solutions"; it was fixed by symmetrizing edges and
  `independent_bad` is now 0. No invalid candidate is claimed.)

### 4. Piecewise / layered observations (negative ceilings)

- Any layered code built as `W × A4` with W a d6 code in Z7^6 has size
  `108·|W|`; with the d6 seed 1120 this is 120960 (<134689), and even the
  trivial upper bound `108·floor(θ^6)=108·1333=143964` is only an ambient
  ceiling requiring a d6 code ≥1251 (unknown/not existing in current records).
- The d10 best code 134753 (canonical PS Gao product) = `367²+8²`; product tiles
  are 134689 and the Gao bonus is only 64. None of the cyclic/domain-wall
  families above reaches even the product tile with a valid independent set
  larger than the trivial factors.

## Artifacts

- `scripts/`: `wd_common.py`, `factor_shift_matching.py`,
  `cyclic_lift_d5block.py`, `cyclic_lift_factor.py`, `cross_code_matching.py`,
  `direct_product_mis.py`, `true_product_mis.py`.
- `outputs/`: `factor_shift_d5.json`, `factor_shift_d4.json`,
  `cross_code_matching_results.json`, `cyclic_lift_d5block_results.json`
  (+`best_U_d5.npy`,`best_t_d5.npy`), `cyclic_lift_factor_d4_results.json`
  (+`best_U_d4.npy`,`best_t_d4.npy`), `true_product_mis_result.json`
  (+`true_product_best_sel.npy`), `direct_product_mis_result.json`,
  cross-difference histograms `cross_hist_*.npy`, and captured
  `*_stdout*.txt` for every run.
- `inputs/`: unchanged read-only copies (sha256 in README/first command output).
- `submission.json`: machine-readable summary.

## Honest limitations

- No new record, no baseline beat, no witness materialized (no candidate above
  the seed exists).
- d5-factor MILP incumbents are not proven optimal (time-limited, status 1);
  d4-factor α=47 is exact only for the 80 tested lowest-conflict shifts.
- Tensor-product MIS search is a bounded heuristic (17249 best, 60 s); no exact
  optimum/MILP proof for the 39636-vertex graph.
- `factor_shift_d5` actually matched ~4,700 lowest-conflict shifts, not all
  16564 (JSON `tested` bookkeeping caveat above).
- All writes inside this directory; no git/installs/new agents/pycache/binaries.

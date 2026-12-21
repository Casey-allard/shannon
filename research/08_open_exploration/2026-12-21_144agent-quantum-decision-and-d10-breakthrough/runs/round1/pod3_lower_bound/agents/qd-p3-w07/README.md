# qd-p3-w07 — d=10 outer-layer maximum independent set / exact set-packing MILP

Agent `qd-p3-w07`, Pod 3 (`pod3_lower_bound`), Round 1, seat **d10**.
Write scope: this directory only. No git, no installs, no agents spawned.
All computations used `CUDA_VISIBLE_DEVICES=""` and pinned
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (numpy 2.5.4,
scipy 1.18.1 / HiGHS 1.12, Python 3.15); no `__pycache__` or binaries written.

## Result in one paragraph

No witness larger than the seed **M=134705 was found** by the outer-layer
survey, the symmetry/cavity scans, the exact block-uniform cycle DP, or the
exact restricted MILPs; therefore no baseline beat (d10 threshold 135093) and
no witness >134753 was produced. The best valid object in this directory is
the pinned-verifier-accepted seed `seeds/d10_M134705.json`
(sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`,
accepted 1/1, failed 0/1). The exact structural reason is recorded below: the
seed is a 5-cycle routing of five independent outer groups, and each group's
inner slice is already cavity-tight for all symmetry images of the d=5
367-code and for the tested hole families. **Any `M=135002` cavity number is a
retracted bug artifact** (lead wrap-up directive); it is not an artifact of
this directory and is not supported by any exact check here.

## 1. Exact outer-layer decomposition of the seed (`analyze_outer.py`)

Command:
```
cd <this dir>
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_outer.py
```
Outputs: `outer_seed_analysis.json`, `analyze_outer_stdout.txt`
(empty stderr). Runtime 8.69 s.

Exact bitset checks over `Z7^5` (base-7 vertex index, closed neighbourhood
`{-1,0,1}^5`, only Python integer bit operations):

- M=134705, d=10; first-layer support has **738 cosets**, slice-size
  histogram `{363:363, 358:4, 9:4, 4:367}` (sum 134705).
- Support is exactly `I ∪ X ∪ Q` (disjoint; |I|=|X|=367, |Q|=4). It is a
  dominating set of `C7^5` (lead's independent check).
- Outer confusability graph on the 738 cosets has **1352 edges**. The cosets
  partition into five outer-independent groups forming a **C5 blow-up**:

  | group | size | seed inner slice | slice size | words |
  |---|---:|---|---:|---:|
  | `G_B` (⊂ B) | 363 | `B = I\R` | 363 | 131769 |
  | `G_X0XV` (⊂ X0∪XV) | 358 | `R` | 4 | 1432 |
  | `G_Q` (= Q) | 4 | `XV` | 9 | 36 |
  | `G_R` (= R) | 4 | `X0∪XH` | 358 | 1432 |
  | `G_XH` (⊂ XH) | 9 | `Q` | 4 | 36 |

  Outer edges only occur between consecutive groups in the cycle
  `G_B — G_X0XV — G_Q — G_R — G_XH — G_B` (edge counts 1298, 10, 4, 9, 31).
  The five inner slice types form a compatible C5:
  `B—R—XV—(X0∪XH)—Q—B`, and every consecutive pair is exactly
  cross-independent (all other pairs among these five conflict).
- Exact slice checks: every slice is independent and every confusable outer
  pair has cross-independent slices, so the materialized seed is an exact
  independent set (confirmed by the pinned verifier below).
- Gadget facts re-verified exactly: `P_H = R`, `P_V = Q`; `X0,XH,XV` partition
  `X=I+(0,0,0,6,0)`; each `q∈Q` is confusable with `I` only at its paired
  `r∈R`.

## 2. Inner cavity regions and symmetry images (`scan_symmetries.py`)

For each group, fix the other groups to the seed slices and compute the
allowed inner region `Z7^5 \ N[union of neighbour slices]`:

| group | neighbours' seed slices | region size | seed slice | exact α / best symmetry image |
|---|---|---:|---:|---|
| `G_B` | R, Q | 15401 | 363 | 363 |
| `G_R` | XV, Q | 14566 | 358 | 358 |
| `G_Q` | R, X0∪XH | 13 | 9 | **exact α = 9** |
| `G_X0XV` | B, XV | 4 | 4 | **exact α = 4** (region is R) |
| `G_XH` | B, X0∪XH | 4 | 4 | **exact α = 4** (region is Q) |

For the two large regions we scanned images of the d=5 367-code `I`:
- all 16807 translations: best `G_B` = 363 at shift 0 (unique), best `G_R` =
  358 at shift `(0,0,0,6,0)` (unique);
- all 32 sign-flips × 16807 translations (537,824 images): best stays 363
  (`G_B`) and 358 (`G_R`);
- 4000 deterministic random full `Aut(C7^5)` images (permutation + signs +
  translation): best 363 / 358, never exceeded the seed slice.

Command:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scan_symmetries.py
```
Outputs: `symmetry_scan.json`, `symmetry_scan_stdout.txt` (runtime 143.1 s).

### Hole families from removing private centres

For `A` a subset of the 7 private centres of the seed, the region left free
for a neighbour of `I\A` is `H(A) = Z7^5 \ N[I\A]`.  Exact enumeration for
all 128 subsets gives `|H(A)| = 2|A|`; for `A=R` (4 centres) `H(R)=R∪Q` is 4
disjoint edges `r_i—q_i`, so every maximal independent transversal has size
`|A|` (exactly 4). For every `A` with `|A|≤4` we verified `α(H(A))=|A|`, and
the block-cycle library explicitly enumerates all maximal transversals for
`A=R` and the seven supersets of R of sizes 5–7; all have size `|A|`.
Thus removing `k` centres from every `I`-coset costs `k` words per coset and
buys at most `k` words per neighbouring coset: a conserving tradeoff, not a
route to +388 words.

## 3. Block-uniform outer-layer optimisation (`block_cycle.py`)

With the verified C5 blow-up structure, every group chooses one inner slice
from a library of **440 options / 436 unique masks**:
- the named gadget sets `{I,X,B,R,Q,X0,XH,XV,X0∪XH,X0∪XV,XH∪XV}` plus empty;
- all 128 `I\A` for `A` a subset of the 7 private centres;
- all maximal independent transversals of `H(A)` for `A=R` and the seven
  supersets of R of size 5–7 (432 transversals; each of size `|A|`).

The exact maximum of `Σ_i |G_i|·|slice_i|` subject to adjacent slices
cross-independent is computed by exact DP over the 5-cycle.

Command:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error block_cycle.py
```
Outputs: `block_cycle_results.json`, `block_cycle_stdout.txt` (runtime 6.0 s).

**Exact block-uniform optimum = 134705** (equals seed; the DP finds both the
identity placement and the reflected C5 placement). It never exceeds the
seed, so no block-uniform re-choice of these inner families improves M.

## 4. Per-coset outer-layer set-packing MILP (`outer_milp.py`, `warm_milp.py`)

Exact model on the fixed 738-coset seed support:
- binary `z_{c,o}` for each coset `c` and inner-slice option `o` (empty
  option included, so cosets can be dropped/replaced);
- `Σ_o z_{c,o} ≤ 1` for every coset;
- `z_{c,o}+z_{c',o'} ≤ 1` for every outer confusable pair `(c,c')` and every
  incompatible option pair `(o,o')` (i.e. `N[o]∩o' ≠ ∅`);
- maximize `Σ |o| z_{c,o}`.
Any 0/1 solution materializes to an exact zero-conflict Z7^10 code.

Commands:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error outer_milp.py --preset seed5 --time-limit 240 --write-witness
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error warm_milp.py --preset seed5 --time-limit 60 --write-witness
```
Preset `seed5`: 6 options (empty + `B,R,Q,XV,X0∪XH`), 4428 binary variables,
21018 rows, 44988 nonzeros. Results (honest):
- `outer_milp.py` (scipy.optimize.milp): status **time limit** after 240.1 s,
  incumbent **721** (only 2 nonempty cosets) — HiGHS did not find a strong
  incumbent; no optimality claim. LP relaxation optimum is 266049 (0.58 s),
  so the LP bound is far too weak.
- `warm_milp.py` (scipy-bundled HiGHS `_core`, supplied the seed assignment
  via `setSolution`): API accepted `setSolution` (`kOk`), but the returned
  incumbent was still **1079** at time limit (120.4 s reported solve time,
  `kTimeLimit`, dual bound -141881, gap 130.5); the warm start was not
  preserved as the MIP incumbent. No optimality claim.
- Outputs: `outer_milp_seed5_results.json`, `outer_milp_seed5_stdout.txt`,
  `warm_milp_seed5_results.json`, `warm_milp_seed5_stdout.txt`.

## 5. Exact restricted-neighbourhood MILPs (`local_milp.py`)

To obtain exact MILP certificates that do not depend on the weak full-model
LP bound, for every one of the 738 seed cosets `c` we form its radius-1 closed
outer neighbourhood `W` (window sizes 3–8 cosets, 738 windows), fix every
coset outside `W` to its seed slice, allow every coset in `W` to choose any
`seed5` option or be dropped, and solve that set-packing MILP exactly with
HiGHS.

Command:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error local_milp.py --radius 1 --preset seed5 --write-witness
```
Outputs: `local_milp_r1_seed5_results.json`,
`local_milp_r1_seed5_stdout.txt` (runtime 10.33 s).

**All 738/738 windows solved to proven optimality**
(`status_counts {"0":738}`), every optimum is **134705**, `improved=0`.
Thus no joint re-choice inside any single-coset radius-1 outer
neighbourhood improves the seed, and no witness was written.

## 6. Pinned verifier on the best witness

Command (from campaign root):
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness seeds/d10_M134705.json \
  --json-out runs/round1/pod3_lower_bound/agents/qd-p3-w07/seed_verifier_report.json
```
Result: `ok=true`, `accepted_as_certificate=1`, `passed=1`, `failed=0`,
verifier v1.1.0; see `seed_verifier_report.json` / `seed_verifier_stdout.txt`.
Seed sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`.

## 7. Structural obstruction summary (below 135093)

1. The seed is a 5-cycle routing of five outer-independent groups; the five
   slice types form the matching compatible C5. Every outer coset is tightly
   constrained by its 2–7 confusable partners.
2. For the two dominant groups the allowed inner regions are the cavity
   regions of sizes 15401 and 14566. Exhaustive translation, signed-translation
   and random full-automorphism images of the 367-code never exceed the seed
   fills 363 and 358. The other three group regions are tiny: exactly 13
   vertices with α=9 (`G_Q`, seed fill 9) and exactly 4 vertices with α=4
   (`G_X0XV`, `G_XH`, seed fills 4). These are exact bitset/MILP obstructions
   at fixed neighbouring slices.
3. Hole expansion by removing `k` private centres from `I` gives regions of
   size `2k` with maximal independent sets of size `k`; the tradeoff is
   conserving (`|G_B|·Δbig` vs `(|G_X0XV|+|G_XH|)·Δsmall`), and exact
   block-uniform optimisation over 440 slices returns 134705.
4. Exact restricted MILPs on all 738 radius-1 windows return 134705; the
   unrestricted per-coset MILP with 4428 variables is not tractable to
   optimality with the available HiGHS (weak LP bound 266049, time-limit
   incumbents 721 / 1079). Honest status: **no improvement found; global
   per-coset MILP not proven optimal**; exact block-uniform and local-window
   optima are proven equal to 134705.

## 8. Files and status

Scripts: `outerlib.py`, `analyze_outer.py`, `scan_symmetries.py`,
`block_cycle.py`, `outer_milp.py`, `warm_milp.py`, `local_milp.py`.
Artifacts: `outer_seed_analysis.json`, `symmetry_scan.json`,
`block_cycle_results.json`, `outer_milp_seed5_results.json`,
`warm_milp_seed5_results.json`, `local_milp_r1_seed5_results.json`,
`seed_verifier_report.json`, plus captured `*_stdout.txt` / `*_stderr.txt`.
No new witness was materialized (none improved M=134705); `witness_path` is
therefore `null` in `submission.json`.

Status: **computer-assisted (exact bitset / MILP negative result)**; no
baseline-beating witness, no corridor move, no claim on the unrestricted
per-coset MILP optimum. M=135002 cavity is a retracted bug artifact and is
not used or endorsed here.

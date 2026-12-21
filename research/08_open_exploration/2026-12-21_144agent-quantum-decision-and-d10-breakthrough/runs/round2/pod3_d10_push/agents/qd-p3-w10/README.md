# qd-p3-w10 — Round 2: twist/affine/nonlinear gluing & piecewise-layer constructions on the canonical-PS d=10 witness (M=134753)

Agent `qd-p3-w10`, Pod 3 Round 2 (`runs/round2/pod3_d10_push/`), parent `qd-pod3`, root `lead`.
Write scope: this directory only. Round-1 directories read-only. No git/installs/protected paths.

## Status (honest)

**No new witness; no M > 134753; no baseline beat.** The best valid d=10 witness
remains the unchanged canonical-PS witness `M=134753` (340 short of the
baseline-beating d=10 threshold `135093`). Our output is an exact structural
classification of every requested twist/shear/layer/block family around that
witness plus exact replacement/exchange probes; all preserve size 134753 with
**0 addable points**, or break independence.

## Exact commands (pinned Python, CUDA hidden, `-B -W error`)

Run from this directory:

```text
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_canonical_baseline.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_canonical_twist_constraints.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_symmetries_freedom.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_block_translation_csp.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_twist_sweep_canonical.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 07_local_1for2_layers.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 08_layer_lns.py
```

Pinned verifier on our unchanged copy of the canonical witness:

```text
cd <campaign root>
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --witness runs/round2/pod3_d10_push/agents/qd-p3-w10/input_witness_d10_M134753.json \
  --json-out runs/round2/pod3_d10_push/agents/qd-p3-w10/verify_canonical_M134753.json
```

Verifier result: `ok=true`, `accepted=true`, `status=verified`,
`accepted_as_certificate=1`, `failed=0`, `beats_certified_baseline=false`,
`root_M=3.25802073729324`, sha256
`661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`.
Runtime: 01 ≈5 s, 02 ≈9 s, 03 ≈19 s, 04 ≈8 s, 05 ≈247 s, 07 ≈5 s, 08 ≈4 s.

Inputs (local copies): `input_witness_d10_M134753.json` (prior w02 canonical-PS
witness, sha256 `661c3bf2…1e94`), `input_base_data.json` (canonical d5 gadget
I/R/PH/PV/X0/XH/XV decoded by w09), helpers `r2data.py`, `common.py`, `gtlib.py`.

## 1. Baseline rebuild, fibre classes and exact maximality (`01_canonical_baseline.py`)

Rebuilt the 7 canonical Gao blocks `B1xB2, R1xX20, PH1xX2H, PV1xX2V, X10xR2,
X1HxP2V, X1VxP2H` from the canonical d5 gadget; the materialised set is
**exactly equal** to the canonical witness (134753 unique points).

Fibre-over-x histogram (710 used layers): `{8:335, 19:3, 26:5, 341:5, 348:3,
359:327, 367:32}`; fibre-over-y histogram: `{8:335, 19:5, 26:3, 341:3, 348:5,
359:327, 367:32}`. The 32 outer layers with fibre size 367 all have fibre
**exactly the canonical d5 code I** (one unique fibre-content class `equals_I`).

Exact bitset independence check (both orientations): **True**.
**Total addable points = 0**; for all 16807 layers the allowed single-addable
count is 0 (`max_allowed_count = 0`). Hence the literal reading of “32 size-367
cosets with allowed(c)=16807” as single-point addability is **false** (that
number arises only when `allowed_A(x)` is defined *excluding layer x's own
fibre*, see §4).

## 2. Exact fibre-translation twist classification (`02_canonical_twist_constraints.py`)

For `(x,y) -> (x, y+phi(x))` (phi arbitrary, not assumed linear), independence
is equivalent to `phi(x')-phi(x) not in D[x,x']` for every confusable pair of
the 710-point x-support (exact 5-axis mod-7 numpy-roll computation).

Primal (fibres over x): 9 fibre-content classes C0..C8 (outer layer counts and
fibre sizes `(327,359), (290,8), (32,367), (26,8), (19,8), (5,26), (5,341),
(3,348), (3,19)`). Confusable class pairs with allowed shift counts:

| pair | confusable outer pairs | allowed shifts |
|---|---:|---:|
| C0-C1 | 1697 | 1 (= {0}) |
| C0-C3 | 149 | 1 |
| C0-C4 | 106 | 1 |
| C3-C5 | 13 | 1855 |
| C3-C7 | 17 | 1 |
| C4-C6 | 18 | 1 |
| C4-C8 | 3 | 3646 |
| C5-C6 | 5 | 1 |
| C5-C8 | 3 | 252 |
| C7-C8 | 3 | 1 |

The zero-only pairs connect **678 support points into one component**. The
remaining **32 outer points are class C2 (fibre = I) and are isolated: they have
zero confusable outer partners**. Therefore:

> **Primal classification.** Any fibre-translation twist preserving
> independence must be constant on the 678-point component (one global
> translation there), and may be **arbitrary independently on each of the 32
> isolated C2 layers** (each phi(x) ∈ Z7^5). No other freedom exists.
> The affine span rank of the support is 5, so the linear subcase likewise.

Dual `(x,y) -> (x+psi(y), y)` (fibres over y): identical 678+32 structure, with
allowed counts `C0-C1/C0-C3/C0-C4/C3-C7/C4-C6/C5-C6/C7-C8 = 1`, `C3-C5 = 3646`,
`C4-C8 = 1855`, `C5-C8 = 252`. Hence psi is constant on its 678-point component
and arbitrary on the 32 isolated dual layers (fibre I).

## 3. Symmetries and freedom of the 32 isolated layers (`03_symmetries_freedom.py`)

- **Translation stabilizer trivial:** `|S| mod 7 = 3 != 0`, so no nonzero
  translation can stabilise S.
- **No nontrivial signed coordinate permutation symmetry:** the 10 coordinate
  marginal histograms are pairwise distinct and none is negation-invariant;
  the only signed-permutation candidate matching all marginals is the identity.
- **Isolated layers:** exactly 32 x-layers (and 32 y-layers dual), all with
  fibre `I`, all with 0 confusable outer partners.
- **Phase twists on the 32 isolated layers:** 3 random independent phase
  assignments phi(x) ∈ Z7^5 give independent sets of size 134753 that **differ**
  from the base set, and all have **addable = 0**. Exact reason: `I` is maximal
  in C7^5 (`N[I] = Z7^5`, verified) and translations preserve this, so the
  forbidden set at every qx confusable to an isolated layer is already full;
  all other qx have unchanged forbidden sets (all full). Hence **no phase twist
  can create an addable point**.
- **Alternative 367-set replacement on the 32 isolated layers:** replacing the
  fibre I on all 32 isolated layers by `X` (the BPZ auxiliary, also 367 and
  maximal) or by the campaign w07 d5 seed `I'` (367, maximal) gives independent
  sets of size 134753 with 0 addable points, different from base. Any
  independent 367-set J can be used on these layers since they have no outer
  neighbours; if J were non-maximal (`N[J] != Z7^5`) it would extend to a d5
  368-code (which would itself beat the baseline). No such J is known; all
  three available 367-codes satisfy `N[J]=Z7^5`.
- **Unions of shifted canonical-PS products:** S is maximal and has trivial
  translation stabilizer, so `S ∪ (S+t)` is not independent for any `t != 0`
  (explicit conflict pair found for 10/10 random nonzero shifts). Verified
  explicitly as well.

## 4. Exact layer-replacement candidate sets `allowed_A(x)`

For each used layer x, `allowed_A(x) = Z7^5 \ ⋃_{x' ∈ N5[x], x'≠x} N5[F_{x'}]`
(points nonconfusable with all OTHER layers). Current fibre F_x ⊆ allowed_A(x).
Allowed sizes by current fibre size: `8→8 (45 layers) / 16 (290)`,
`19→28 (3)`, `26→43 (5)`, `341→11619 (5)`, `348→12531 (3)`,
`359→14123 (44) / 14414 (29) / 14636 (56) / 14981 (198)`,
`367→16807 (32)`. Only the 32 isolated layers have the full `16807` candidate
set; other layers are constrained but their allowed candidate sets are still
larger than their current fibre (the current fibres are local optima, not
forced sets).

## 5. Coordinate-unit / permutation / general layer-mixing twists (`05_twist_sweep_canonical.py`)

- **Global diagonal unit scalings** `y_i -> u_i y_i` (7776 maps) and
  `x_i -> u_i x_i` (7776 maps): only **32 = {±1}^5** preserve independence on
  each layer (all 7776 pass the self-fibre filter, full cross-layer constraints
  eliminate non-±1 units).
- **Single-class signed coordinate permutations** (all `120*32=3840` per class,
  applied to one outer class's fibre only): on the isolated class C2, **3839**
  nontrivial signed permutations preserve (isometric copies of I; the 3840th is
  the identity leaving the set equal); on each of the other 8 classes **0**
  nontrivial signed permutations preserve. Same in dual orientation.
- **Single-class diagonal units** (120 random unit tuples per class): C2 has
  119 nontrivial preserving; every other class has 0 nontrivial preserving.
- **General linear/monomial maps mixing the two layers** (17 concrete maps:
  identity, swap x0↔y0, random coordinate permutation, 4 elementary shears
  y0+=a x0 / x0+=a y0, block shears x+=y and y+=x, 3 random sparse shears,
  3 random monomial maps with units 1..6, 2 random dense 10x10 matrices):
  only the **3 isometries** (identity + 2 coordinate permutations) preserve
  independence, each with **addable = 0**; the other 14 all fail with explicit
  conflict pairs recorded in the JSON.
- **Dual isolated-layer random phase twist:** independent, addable 0, differs
  from base.

## 6. Domain-wall switching between the 7 Gao blocks (`04_block_translation_csp.py`)

Each block i is A_i×C_i translated by an arbitrary t_i ∈ Z7^10. For pair i<j
with δ=t_j−t_i=(dx,dy), cross-independence is equivalent to
`dx ∈ Ax_ij OR dy ∈ Ay_ij` where Ax_ij/Ay_ij are the exact complements of
{a−a'+b}. All 21 allowed sets were computed exactly.

- **Single-block shifts:** for each of the 7 blocks, the only allowed shift is
  the zero shift (allowed-shift count = 1).
- **Uniform shifts of any nontrivial subset of blocks:** none (all 126
  nontrivial subsets have only the zero shift).
- **Full reduced CSP:** eliminating block 0 forces blocks 1,2,3 to have
  x-translation 0 (free y-shift a1,a2,a3) and blocks 4,5,6 to have y-translation
  0 (free x-shift c4,c5,c6). Pairwise constraints force a1=a2=a3=a and
  c4=c5=c6=c (the singleton allowed differences are {0}). Exhaustive
  enumeration of the remaining 9 cross constraints over all 16807² pairs (a,c)
  gives exactly **1 solution, the trivial (0,0)** (0 nonzero solutions).

> **Conclusion:** no nonconstant block-translation / domain-wall switching
> between the 7 Gao blocks preserves independence; only a global translation
> of the whole set does.

## 7. Replacement / local-exchange probes

- **Exact per-layer 1-for-2 probe (`07_local_1for2_layers.py`):** for all
  134753 points p=(x,y0), compute `C = allowed_A(x) \ N5[F_x \ {y0}]`. Since
  S is maximal every q∈C is confusable to y0; a nonconfusable pair in C would
  allow replacing y0 by two points (+1). `|C|` histogram: `{1: 132167, 2: 2586}`;
  max 2; the 2586 size-2 cases are exactly `{y0, q}` with y0,q confusable →
  **no 1-for-2 gain anywhere**.
- **Randomized destroy-and-refill LNS inside layers (`08_layer_lns.py`):**
  22 representative layers covering all 11 `(cur fibre, allowed size)` groups,
  k ∈ {1,2,3,5,8,12,20,30} random removals + random-order greedy refill from
  `allowed_A(x)`, **3400 trials** total, no subset larger than the current
  fibre found (best = cur for every representative).
- **Maximality under all tested single-point additions/removals and twists:**
  no witness >134753 was found. These LNS/1-for-2 probes are bounded heuristics
  / exact local checks, not global optimality proofs.

## Artifacts

| file | description |
|---|---|
| `01_canonical_baseline.py/.out/.json` | rebuild, independence, maximality, fibre classes |
| `02_canonical_twist_constraints.py/.out/.json` | exact primal/dual twist classification + CSP |
| `03_symmetries_freedom.py/.out/.json` | symmetries, isolated layers, phase twists, replacements, shifts |
| `04_block_translation_csp.py/.out/.json` | block-translation / domain-wall exact analysis |
| `05_twist_sweep_canonical.py/.out/.json` | units, signed perms, single-class units, general maps, dual twist |
| `07_local_1for2_layers.py/.out/.json` | exact per-layer 1-for-2 probe (all 134753 points) |
| `08_layer_lns.py/.out/.json` | randomized layer LNS (22 reps, 3400 trials) |
| `04_probe_singleblock.out`, `04_probe_subset_translations.out`, `05_probe_block_solutions*.out`, `06_probe_layer_allowed.out`, `07_probe_greedy_layer.out` | auxiliary exploratory captured outputs |
| `input_witness_d10_M134753.json`, `input_base_data.json`, `r2data.py`, `common.py`, `gtlib.py` | inputs + helpers |
| `verify_canonical_M134753.json/.stdout/.stderr` | pinned verifier: accepted, ok=true, baseline not beaten |
| `submission.json`, `hashes.txt` | summary + sha256 list |

Status: `computer-assisted (exact arithmetic)` plus bounded local heuristics;
no corridor movement, no new record, no witness > 134753.

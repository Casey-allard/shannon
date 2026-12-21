# qd-p3-w10 — Twisted/skew outer-layer variants and non-product gluings for d=10

Agent `qd-p3-w10`, Pod 3 (`pod3_lower_bound`), seat d10, parent `qd-pod3`, root `lead`.
Write scope: this directory only. No git, no installs, no agents spawned outside the roster.

## Status (honest)

**No new witness and no baseline-beating witness was produced.** The best valid
witness remains the unchanged campaign d=10 seed `M=134705` (the `lq-p3-w07`
Gao binary product), which is 388 short of the baseline-beating d=10 threshold
`135093`. Our contribution is an **exact negative classification** of the
twist/skew families around that witness, plus exact maximality and local-exchange
probes showing why fibre twists cannot create new addable points.

- best valid witness: `d=10, M=134705`, `root=3.257904665615056271977...`,
  `beats_certified_baseline = false` (`134705*10^160 > 32588407547461085^10`
  is **False**; minimum M to beat baseline is `135093`, shortfall 388).
- The pod's earlier provisional `M=135002` cavity extension was retracted by its
  author (`qd-pod3`): the pinned verifier rejected it with conflict pair
  `[44744, 134938]`; the claimed cavity came from a 2-D array masking bug.
  Independent check here: the freshly computed `forbidden` row for the claimed
  cavity coset does **not** contain that point (see note at the end).
- No witness `> 134753` exists from this seat; `134753` itself is the pre-existing
  canonical-PS record recovered by sibling `qd-p3-w02`, not a new result of this
  seat and not produced here.

## Exact commands (pinned Python, CUDA hidden, `-B -W error`)

Run from this directory (`<ROOT>` = iCloud `shannon` root):

```text
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_gao_baseline.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_twist_constraints.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_fibre_twists.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_dual_twists.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_twist_sweep.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 06_local_exchange_probe.py
```

Pinned verifier on the unchanged seed copy:

```text
cd <campaign root>
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness runs/round1/pod3_lower_bound/agents/qd-p3-w10/input_d10_M134705.json \
  --json-out runs/round1/pod3_lower_bound/agents/qd-p3-w10/verify_d10_M134705.json
```

Outputs captured in `*.out`, `verify_d10_M134705.{json,stdout,stderr}`.
`02_common.py`, `gao_data.py`, `gtlib.py` are shared local helper modules.
`01`/`02`/`03`/`04`/`06` take seconds to ~1 minute; `05` took ~17 minutes
(dominated by exact materialised independence checks of 56 general maps).

## Inputs (read-only prior sources; local copies hashed in `input_hashes.txt`)

- `input_gadget_w07.json` sha256 `d400153de297f61d535ff5fbcd5cabd3ec65cf6d63a647ab375a750c1c98a3c1`
  — prior `lq-p3-w07` d5 Gao gadget (`gadget.json`).
- `input_d10_M134705.json` sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`
  — campaign seed d10 witness (same set as the w07 materialised product).
- Prior reports read: prior campaign `runs/round1/pod3_blowup/POD_REPORT.md`,
  `lq-p3-w07/README.md`, `gao_product.py`, `gadget.json`, and
  `runs/round2/pod3_d6_support/ROUND2_REPORT.md`.

## 1. Rebuilt baseline and exact maximality (`01_gao_baseline.py`)

Rebuilt all 7 Gao blocks from the gadget (`B1xB2` 363x363, `R1xX20` 4x349,
`PH1xX2H` 4x9, `PV1xX2V` 4x9, `X10xR2` 349x4, `X1HxP2V` 9x4, `X1VxP2H` 9x4),
verified factor independence and all 21 block-pair separations, and materialised
the `134705`-point set; it is **exactly equal** to the campaign seed.

Independent bitset independence check (fibres over x; bit index = base-7
encoding, exact Python-int arithmetic, no floats): **True**.

Fibre structure over x (support_x = 738):
`{fibre size 4: 367 cosets, 9: 4, 358: 4, 363: 363}`.

**Addable points to the full 134705-set: 0.** The set is maximal (greedy
augmentation trace: addable 0 in round 0, size stays 134705).

## 2. Exact constraint criterion for fibre-translation twists

For `(x,y) -> (x, y + phi(x))` (phi arbitrary `Z7^5 -> Z7^5`), independence is
equivalent (for every confusable pair `x, x'` of the 738-point x-support) to

```
phi(x') - phi(x)  not in  D[x,x'] = { c - c' + b : c in fibre(x), c' in fibre(x'), b in {-1,0,1}^5 }.
```

`D` depends only on the fibre-content classes. Computed exactly with numpy
5-axis mod-7 rolls (integer bool arrays) in `02_common.py`.
`02_twist_constraints.py` is the initial diagnostic letter-class pass (it
included some vacuous class pairs with 0 confusable outer pairs, e.g. B-R).
`03_fibre_twists.py` is the authoritative generic pass driven only by the
actual confusable outer pairs:

### Primal (fibres over x): classes C0..C4

| class | outer size | fibre size |
|---|---:|---:|
| C0 (B) | 363 | 363 |
| C1 (X0 u XH) | 358 | 4 |
| C2 (XV) | 9 | 4 |
| C3 (PV) | 4 | 9 |
| C4 (R=PH) | 4 | 358 |

All confusable outer class pairs and allowed-shift set sizes:

| pair | confusable outer pairs | allowed shifts |
|---|---:|---:|
| C0-C1 | 1298 | **1** (= {0}) |
| C0-C2 | 31 | **1** (= {0}) |
| C1-C3 | 10 | 11517 |
| C2-C4 | 9 | **1** (= {0}) |
| C3-C4 | 4 | **1** (= {0}) |

The zero-only edges connect **all 738 support points into one component**
(`zero_forced_components = [738]`). Therefore:

> **Theorem (exact, for the full 134705 set).** Any family `(x,y) -> (x, y+phi(x))`
> preserving independence has `phi(x') = phi(x)` for every edge of the
> connected zero-forced graph, hence `phi` is constant on the entire support.
> Up to a global y-translation, the only such twists are the identity.
> (The support has affine span rank 5 over F7, so the linear subcase
> `phi(x)=A x` likewise forces `A=0`; only the zero matrix of the 233 tested
> linear matrices preserves independence.)

Concrete checks in `03`: 233 linear matrices (0, scalar, 25 elementary,
6 scalars, 200 random) -> only `A=0` passes, 0 nonzero pass; a random quadratic
and a random nonlinear phi fail with explicit violating edges; 30 random dual
linear psi all fail.

### Dual (fibres over y): `(x,y) -> (x + psi(y), y)`

Same analysis with roles swapped:
allowed sizes `{C0-C1:1, C0-C2:1, C1-C4:2, C2-C3:11516, C3-C4:1}`;
zero-only graph components = `[730, 2, 2, 2, 2]`.
`04_dual_twists.py` resolves the remaining 4 small components: the only
nonzero-only allowed shift is `e3=(0,0,0,1,0)` in `allowed(C1,C4)`, but
`e3` is **not** in `allowed(C2,C3)` and each 2-point component has edges to
both C1 and C2. The intersection of allowed values per small component is
`{0}` for all four components.

> **Dual theorem.** Any `psi` preserving independence is constant on the
> 738-point y-support, hence a global x-translation only.

Explicit falsifier for the nonconstant candidate (psi=e3 on one small
component): allowed-set violation on C2-C3, conflict pair
`[[5,4,2,3,0,3,2,3,6,4], [5,4,2,2,6,4,3,2,5,4]]`; the baseline psi=0 passes
and the exact bitset check is True.

## 3. Other twist families (`05_twist_sweep.py`, all exact)

- **Global diagonal unit scalings** `y_i -> u_i y_i`, `u in (Z7*)^5` (7776 maps):
  only **32** preserve independence, exactly `u in {1,6}^5 = {±1}^5`
  (the isometries). Same result for scaling the first layer: 32 = `{±1}^5`.
  (Self-fibre independence filter admitted all 7776 scaled B-sets; the full
  cross-fibre constraints eliminate all non-±1 units.)
- **Layer-dependent coordinate permutations / sign flips**: single-class
  deviations `y -> signed-permutation(y)` applied to one outer class at a time,
  all `120*32 = 3840` signed permutations for each of the 5 classes:
  **0 nontrivial preserving** (only the identity map leaves the fibre set
  unchanged). Global coordinate permutations are automorphisms of `C7^⊠10`
  (isometries) and preserve independence.
- **Layer-dependent diagonal units**: 120 random unit tuples per class,
  0 nontrivial preserving.
- **General linear / monomial maps mixing the layers** (56 concrete maps:
  identity, 2 coordinate-permutation positive controls, elementary shears
  `y0+=a x0`, `x0+=a y0`, double shears, block shears `x+=a y`, `y+=a x`,
  20 random sparse shears, 10 random monomial maps with units 1..6, 8 random
  dense `GL(10,7)`): only **3** preserve independence — identity and the two
  coordinate permutations (all isometries), each with **0 addable points**.
  Every non-monomial/unit shear or random map is broken; first conflict pairs
  are recorded in `05_twist_sweep.json`.
- **Twisted-phase pure product** `S_phi = {(x, y+phi(x)) : x,y in I}` with
  `I` the 367-point d5 seed code (`M=367^2=134689`): tested phi = zero, linear,
  quadratic, digits-product. All are independent (the x-support `I` is
  independent, so distinct fibres never constrain each other) and all have
  **0 addable points**. Reason: each fibre is an isometric translate of the
  maximal d5 code `I`, whose closed neighbourhood `N[I] = Z7^5`; since `I` is
  maximal in `Z7^5`, every x-projection sees a support fibre and is fully
  forbidden. So twists of the pure product are maximal and cannot be enlarged.

## 4. Local 1-for-k exchange probe (`06_local_exchange_probe.py`)

Remove one point p from the 134705-set and compute exactly (bitset arithmetic)
the new addable set A_p. Sampled 400 uniform random points + all 1468 points of
tiny (<=4-element) fibres = 1864 points. Distribution of `|A_p|`:
`{1: 453, 2: 1399, 3: 12}`; 1411 removals give >1 new addable point, but in
**every** such case the new addable points are pairwise confusable (the removed
point p is always among them), so no 1-for-2 independent gain exists
(`found_1_for_2_gain = null`). Validated against an independent full recompute
of `addable_points` on modified fibres (`06_local_exchange_validation.json`).

This is a bounded exact local probe (1864/134705 points), not a global
optimality proof.

## 5. Caveat about the retracted pod-lead cavity claim (context only)

During the round the pod lead provisionally reported `M=135002` from a cavity of
6550 addable points in the `134753` canonical-PS witness and then retracted it:
`agents/qd-pod3/verify_d10_M135002.json` shows the pinned verifier rejected that
witness with conflict pair `[44744, 134938]`; the cause was
`forbidden[W-1] &= mask_last` masking a 2-D array row instead of the last word
column. Recomputing the forbidden row for coset 262 directly gives that the
claimed second-layer point 9912 is in fact forbidden. Our own results above use
per-row bitsets with proper per-row masks and are unaffected.

## Artifacts

| file | description |
|---|---|
| `01_gao_baseline.py/.out/.json` | rebuild, exact independence, maximality (0 addable) |
| `02_twist_constraints.py/.out/.json` + `02_allowed_sets.npz` | initial letter-class allowed-set diagnostic |
| `02_common.py`, `gao_data.py`, `gtlib.py` | exact helper modules |
| `03_fibre_twists.py/.out/.json` | primal & dual exact constraint classification |
| `04_dual_twists.py/.out/.json` | dual small-component resolution, explicit conflict |
| `05_twist_sweep.py/.out/.json` | unit/permutation/shear/monomial/pure-product sweep |
| `06_local_exchange_probe.py/.out/.json` | local 1-for-k exchange probe |
| `06_validate.stdout`, `06_local_exchange_validation.json` | validation of the probe |
| `input_gadget_w07.json`, `input_d10_M134705.json`, `input_hashes.txt` | inputs |
| `verify_d10_M134705.json/.stdout/.stderr` | pinned verifier: accepted, ok=true, baseline not beaten |
| `submission.json`, `hashes.txt` | deliverable summary + sha256 list |

Status: `computer-assisted (exact arithmetic)`; negative twist classification and
bounded local probe; no corridor movement, no new record claimed.

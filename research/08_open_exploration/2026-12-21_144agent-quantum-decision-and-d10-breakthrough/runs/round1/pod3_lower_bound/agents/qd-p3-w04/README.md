# qd-p3-w04 — d=10 seat 4/12: Reed–Solomon / algebraic outer codes over Z7^5 coset partitions, phase families, Delsarte bounds

- **Agent:** `qd-p3-w04` (Pod 3 lower-bound assault, d=10 seat 4/12)
- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Write scope:** this directory only. No git, no installs, no agents spawned, no writes outside this directory.
- **Environment:** all runs `CUDA_VISIBLE_DEVICES=""` with pinned
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (unbuffered `-u` for captured logs); no `__pycache__`.
- **Baseline:** `B = 3.2588407547461085`; a d=10 discrete witness beats it iff
  `M*10^160 > 32588407547461085^10`, i.e. **M ≥ 135093**. Prior best d=10 seed: **M=134705**
  (`seeds/d10_M134705.json`, Gao product; not mine).

## Status (honest)

**No new record and no baseline-beating witness.** Best witness constructed and verified in this
seat: **d=10, M=134689** (the RS/coset-partition realization of `367^2`; below seed 134705,
below threshold 135093). No witness >134705 (or >134753) was produced. All upper bounds below are
exact integer/logical bounds for the stated families; where a bound relies on the d5 frontier this
is stated explicitly.

## Headline scientific findings

### 1. Exact structural obstruction for the d5 seed (translate / full-inner phase families)

For the d5 seed `I` (M=367, `seeds/d5_M367.txt`), exact integer enumeration gives

- `|I − I| = 8805` of 16807 group elements;
- `(I − I) + B = Z7^5` with `B = {−1,0,1}^5` (16807/16807 covered, **0 good shifts**);
- equivalently, for **every** `d ∈ Z7^5` an explicit pair `(x,y) ∈ I²` with `x − y + d ∈ B` was
  materialized (16807/16807 witnesses, verified).

Consequences (exact):

1. **No nonzero translate `I+d` is cross-independent from `I`.** The translate-concatenation
   outer-code family (inner set `σ+I` for every outer symbol `σ`) has ceiling
   `M ≤ |I|² = 367² = 134689` (only the one-symbol outer code can be nonempty).
2. **Full-inner phase family** `S = {(a, x+f(a)) : a∈A, x∈I}` with arbitrary nonlinear
   `f : Z7^5 → Z7^5`: any two confusable layers `a,b` (`a−b∈B\{0}`) conflict for **every** `f`,
   because `f(a)−f(b)` lies in `(I−I)+B = Z7^5`; hence `A` must be independent in `C7^5` and
   `M = |A|·367 ≤ α(C7^5)·367 ≤ 401·367 = 147167` (proven Delsarte ceiling below).
   Reaching 135093 via this family requires `|A| ≥ 369`, i.e. a **d=5 independent set of size ≥369**
   (best known is 367; finding one would already be a major d5 record; a d5 code of size 368 alone
   gives `368²=135424 > 135093` at d10).
3. **Scalar F7-linear phases are killed for every nonempty inner `J`.** For
   `f(a)=c·a`, `c∈F7`: `c=±1` maps `B\{0}` into `B`; for `c∈{2,3,4,5}`, exact enumeration gives
   `cB − B = Z7^5` (16807/16807), so no nonempty `J` has a good shift along all of `cB0`.
4. **Nonlinear phases with shrunk inner code do exist locally.** Example: `J ⊂ I`, `|J|=20`, has
   38 good shifts; the explicit two-layer phase code `{a}×(J+f(a)) ∪ {b}×(J+f(b))` of size 40
   (with `a−b∈B\{0}`) was materialized and exactly pairwise-checked independent. Its size is tiny;
   the good-shift trade-off collapses fast (`|J|=25`: 2–10 good shifts; `|J|=40`: 0).
   For the full 367-code, square/cube/random phases all produced explicit conflicts on every
   tested confusable layer pair (10/10 each).

### 2. Reed–Solomon / evaluation-code outer codes over F7 and over the 16807-symbol alphabet F_{7^5}

**Block-concatenation model.** `d=10` split into blocks `k_1+…+k_n=10`; outer code over `F7`
(or F_{7^5} for n=2 blocks (5,5)), inner independent packing `P_{i,s} ⊂ Z7^{k_i}` for each
symbol `s`. If the inner packings in each coordinate are pairwise cross-independent (a partition
of one independent set suffices), every pair of distinct outer words is separated in a coordinate
where their symbols differ, and

  `M = Σ_{outer words} Π_i |P_{i,a_i}| = Π_i (Σ_s |P_{i,s}|) ≤ Π_i α(C7^{k_i})`.

Conversely a 7-part partition of a maximum independent set in each block attains `Π α(C7^{k_i})`
for the full outer space. Exact small values: `α(C7)=3`, `α(C7²)=10` (**exact MILP, gap 0**;
certificate `small_alpha.json`, `d2_code_M10.json`). Delsarte/theta ceilings (rigorous rational
intervals from the algebraic root of `8c³−4c²−4c+1=0`, `c=cos(π/7)`):
`floor θ(C7)^k = 3, 11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557` for `k=1..10`.
Using exact `α1=3, α2=10` and `α_k ≤ floor θ(C7)^k` for k≥3, **30 of the 42 block compositions of
10 have a proven ceiling < 135093** (`block_family_ceilings.json`). The largest ceilings:
`(5,5)`: 160801 (realized 134689 with the 367-code, i.e. the pure product — no gain);
`(4,3,3)`: 156816 (realized 117612 with seeds 33,33,108);
`(10)`: 161557 = `floor θ(C7)^10` (general Delsarte ceiling for all of Z7^10).
Notably `(2,2,2,2,2)` has exact ceiling `10^5 = 100000` (equals the realized tensor code);
`(2,2,3,3)` proven ceiling `10·10·36·36 = 129600 < 135093`.

**Materialized & verified witnesses (pinned verifier, both accepted `ok=true`):**

| witness | construction | M | sha256 | verifier |
|---|---|---:|---|---|
| `witness_rs_outer_d10_M134689.json` | blocks (5,5), full `F7²` outer code; inner packs = 7-part partition of d5 seed `I`; equals `I×I` | **134689** | `7f68580ce3c298cd506d2fc6a808e1b4a9742d88f0a6ce9c4368f1061dec2818` | accepted, below B, floor 135093 |
| `witness_rs_outer_d10_M100000.json` | blocks (2,2,2,2,2), full `F7⁵` outer code; inner packs = 7-part partition of exact `α(C7²)=10` code; equals `C2⁵` | **100000** | `65072bad25066a7e745c304c17b0a24eeba78b2dde9d529a1b62d2e384e05ef9` | accepted, below B |

**Outer RS over the 16807-symbol alphabet `F_{7^5}`** (explicit finite field, irreducible modulus
`x^5+3x+1` over F7; addition = coordinatewise mod 7, `rs_field_eval.py`):

- length-2 `RS[2,1]` repetition `{(a,a)}`: **not independent** — 2,033,647 confusable unordered pairs;
- length-2 `RS[2,2]` full space: contains B-differences, not independent;
- length-3 `RS[3,1]` repetition in Z7^15: not independent; `RS[3,2]` has `16807²=282,475,249 >
  θ(C7)^15 ≈ 6.49e7` points, impossible by Delsarte. d=15 baseline threshold = `49,653,182`;
  pure `367³ = 49,430,863` is below it.
- "QR-like" graphs `{(a,a²)}` and `{(a,a³)}`: **not independent** (29,403 resp. 29,691 confusable
  unordered pairs). Linear graph codes `{(a,c·a)}` for `c∈{2,3,4,5}` are independent of size
  16807 (c=1,6 fail with 242 conflicts) — far below 135093.
- For the 16807-symbol outer alphabet with inner d5 packs (e.g. repetition `(σ,σ)`), the
  two-coordinate cross-independence condition makes the union an independent set of Z7^10, so the
  Delsarte ceiling is `θ(C7)^10 → floor 161557`; proven realizations with known inner codes reach
  at most `367² = 134689`. Exceeding threshold in this family requires inner d5 sets whose
  combined independent capacity exceeds 367 (i.e. again a d5 improvement).

### 3. Delsarte / Hoffman-style bounds (association scheme of `C7^5` = `Z7^5` Cayley graph)

- Orbit-reduced Delsarte LP on `Z7^5` (56 signed-permutation types, `delsarte_bounds.py`):
  optimum **401.94265850105205**, matching `θ(C7)^5`; rigorous rational interval gives
  **`floor θ(C7)^5 = 401`**, hence **`α(C7^5) ≤ 401`** (exact integer ceiling).
  For d=10, `floor θ(C7)^10 = 161557` (so the general Delsarte ceiling leaves a gap
  `161557 − 135093 = 26464`; it does **not** rule out 135093).
- Full-group (Hoffman) on `C7^5`: degree 242, `λ_min = −65.9569566`, bound **3599.65** — very weak.
- Quotient graphs `Z7^5/H` for all 55 line types `H` (lines up to signed permutations):
  degree 80–242; `λ_min` gives quotient Hoffman bounds 330.33–529.83 cosets, i.e. coset-union
  ceilings `7·Hoffman(Q)` = **2312.33–3708.81** points (`delsarte_bounds.json`), also weak.
- **Weighted coset-partition LP** (layers `a∈Z7^5`, weights `w_a=|C_a|`; every confusability
  clique Q of layers has `Σ_Q w_a ≤ α(C7^5)`; clique number `ω(C7^5)=2^5=32`; fractional
  clique cover by the 16807 translated `{0,1}^5` max cliques): exact LP optimum
  `16807·α/32`. With proven `α≤401`: **210612** (integer ceiling); conditional on the best
  known α=367: **192755**. Both exceed 135093, so this relaxation does not exclude layered codes
  reaching threshold. (Bounds honestly labeled as relaxations, not exact α(C7^10).)
- Result: association-scheme bounds do not rule out the coset/RS family reaching 135093; the
  binding obstruction for the concrete outer-code families is the d5 independent-set frontier
  (367 known, θ ceiling 401; need ≥369 for full-inner phases / ≥368 for product).

### 4. d10 seed layer structure (for context)

`seeds/d10_M134705.json` decomposes by first block (5 coords) into **738 layers**: fiber-size
histogram `{4: 367, 9: 4, 358: 4, 363: 363}`; first-block set `A = I ∪ (371 extra)` (I ⊂ A);
1352 unordered confusable layer pairs (2704 ordered) and **all** were exactly cross-checked with
0 conflicts; every layer fiber is independent in C7^5.

## Exact commands (all pinned Python, CUDA hidden; run from this directory)

```text
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error explore_basic.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error explore_layers.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error delsarte_bounds.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error coset_partition_analysis.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error small_alpha.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error rs_outer_construction.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error rs_field_eval.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error phase_linear_kill.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error block_family_ceilings.py
# pinned verifier (campaign root checks/verify_lower_and_quantum.py, cwd irrelevant):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  ../../../../../checks/verify_lower_and_quantum.py --witness witness_rs_outer_d10_M134689.json --json-out verify_M134689.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  ../../../../../checks/verify_lower_and_quantum.py --witness witness_rs_outer_d10_M100000.json --json-out verify_M100000.json
```

Captured outputs: `*_out.txt` / `*_err.txt` for every script (stderr empty for all final runs;
the d=3 HiGHS MILP probe in `small_alpha.py 3` was terminated during Round-1 wrap-up without
closing and is **not** used as a certificate; `small_alpha.py` default runs d=2 only and gives
the exact `α(C7²)=10` result).

## Deliverable files

- `submission.json` — machine-readable summary.
- `explore_basic.py`, `explore_layers.py`, `delsarte_bounds.py`, `coset_partition_analysis.py`,
  `small_alpha.py`, `rs_outer_construction.py`, `rs_field_eval.py`, `phase_linear_kill.py`,
  `block_family_ceilings.py` — runnable scripts.
- `explore_basic_out.txt`, `explore_layers_out.txt`, `delsarte_bounds_out.txt/json`,
  `coset_partition_analysis_out.txt/json`, `small_alpha_out.txt/json`, `d2_code_M10.json`,
  `rs_outer_construction_out.txt/json`, `rs_field_eval_out.txt/json`,
  `phase_linear_kill_out.txt/json`, `block_family_ceilings_out.txt/json`.
- `witness_rs_outer_d10_M134689.json` (sha256 `7f68580c…`), `witness_rs_outer_d10_M100000.json`
  (sha256 `65072bad…`); both accepted by pinned verifier (`verify_M*.json`, `verify_M*_stdout.txt`).
- `hashes.txt` — SHA-256 of all files.

## Honest caveats

- `α(C7^5) ≤ 401` is proven; the best known lower bound is 367 (seed). `α(C7³)` exact was not
  certified here (MILP probe not closed); all ceilings using k=3 use `floor θ³ = 36` and are
  therefore conditional only on theta, not on any unproven exact α.
- The weighted layer LP ceiling 210612 (or 192755 if α=367) is a relaxation, not an exact
  maximum for layered codes.
- All claims are finite constructive/exact negative results; no corridor movement is claimed.
- No witness >134705 exists in this directory.

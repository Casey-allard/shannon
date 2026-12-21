# c7-l-w4 — exact calibration laboratory for Pod L

**Worker:** `c7-l-w4` (direct worker, Pod L / `c7-pod-l`; no subagents, no git).
**Direction:** exact calibration, small-power checks, weight-rule validation, and a
θ / break-even / rate calculator.
**Status:** complete for Phase-0 calibration. Exact integer/rational arithmetic only;
all scripts run with `CUDA_VISIBLE_DEVICES=""` and
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No corridor movement is claimed.

All paths below are relative to this member directory unless noted. The read-only
repo root is `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
inside the Shannon workspace.

---

## 1. Exact small-power results (`scripts/01_exact_small_powers.py`)

Convention: words in `(Z/7Z)^n`; two distinct words conflict iff every coordinate
cyclic difference is in `{0,1,-1}`; a code is a pairwise non-conflicting set.

| object | result | how established in this run |
|---|---|---|
| `α(C7)` | **3** | independently proved here by exhaustive integer search: 7 independent 3-subsets, 0 independent 4-subsets; witness `{0,2,4}` verified. |
| `α(C7^2)` | **10** | independently proved here by two exact exhaustive bitset algorithms: max-clique branch-and-bound on the non-conflict graph (1061 search nodes) and Bron–Kerbosch enumeration (83,181 maximal sets, 980 maximum sets of size 10). Explicit 10-word witnesses (own search + `external/c7_proof_bundle/certificates/witness_k2_10.json`) each verify with **45 pairs, 0 conflicts**. Matches pure-kernel Lean `ShannonC7/SmallPowers.lean:97` `alpha_c7_pow2` and Baumert et al. 1971. |
| `α(C7^3)` | **33** (lower bound independently verified; upper bound cited) | explicit 33-word witness from `external/c7_proof_bundle/certificates/witness_k3_33.json` verifies exactly: **528 pairs, 0 conflicts**. The matching upper bound `≤33` is a pure-kernel Lean theorem in the read-only repo: `ShannonC7/AlphaC7Cube.lean:5679` `alpha_c7_pow3` (chain `alpha_c7_pow3_le` at line 5632), and is the literature value of Baumert et al. (1971). **Not independently recomputed here**: a raw exact max-clique search did not finish in a short exploration run, and HiGHS MILP only found feasible 33 with dual bound 37. |
| `C5` control | `α(C5)=2`, `α(C5^2)=5` | independently exact by exhaustive search/Bron–Kerbosch; the 5-word pentagon code `{(i, 2i mod 5) : i=0..4}` verifies with 10 pairs, 0 conflicts. `5^{1/2}=θ(C5)=√5` (Lovász). |
| `G27` contrast | `θ(G27)=9`, `Θ(G27)≤7` | recorded from the Pod V exact audit / prior calibration: rank-7 Haemers fitting matrix gives `Θ(G27)≤7<9=θ(G27)`. Not recomputed here. |

The full witness word lists and per-pair counts are in
`outputs/exact_small_powers.json`; the human summary is
`outputs/exact_small_powers.txt`.

## 2. Weight rule (2), Lemma 2.1, and toy validation (`scripts/02_weight_rule_toys.py`)

The preprint's certificate files `bpz_seed.json`, `rules.json`, `code.json`,
`rectangles.json`, `exchanges.txt` are **not present anywhere in the read-only
repository** (searched), so the paper's large count/weight instances could not be
replayed.  I implemented exact bitset/integer versions of the primitives and
validated them on self-made tiny instances:

- **Lemma 2.1, exhaustive:** all 28 nonempty independent subsets of `C7` used as
  factors; all `28×28=784` width-2 products are codes; for all
  `C(784,2)=306,936` row pairs,
  `product(A) ⊥ product(B)` iff some aligned factor separates — **0 mismatches**.
- **Neighbourhood test:** direct `N(F)` equals the preprint's successive
  `±e_i` translation computation on 30 deterministic tests at widths 1,2,3;
  the per-point test `F ∩ N({x})={x}` matches pairwise independence on 28 tests.
- **Weight rule (2):** for pairwise-separated toy unions of product rows,
  `Σ_R ∏_j |R_j|` equals the exact popcount of the union bitmask and the union
  is a code (all recorded seeds pass). A repeated-factor row `(F,F)` with
  `F={0,2,4}` gives `|F|^2=9`, exactly the popcount; each column contributes
  once even when the factor repeats.
- **Mixed block widths `[2,1]`:** 100 deterministic product-separation samples,
  0 mismatches.
- **Parity histogram identity used in Prop 3.1:** exact Minkowski-sum
  convolution on four toy parity types `∅,{0},{1},{0,1}` agrees with direct
  enumeration for depths 1–4.

## 3. θ, exact rational brackets, and rate thresholds

### 3.1 θ and the cubic (`scripts/03_theta_exact_brackets.py`)

`p(x) = x^3 + 7x^2 − 49x + 49`.

- `p(7/3) = −392/27 < 0`, `p(7/2)=49/8 > 0`, and `p'(x)=(x−7/3)(3x+21)>0` for
  `x>7/3`; hence `p` has a unique real root in `(7/3,7/2)`, and it is θ.
- Exact rational bracket at 90 decimal places (integers `lo,hi` with
  `lo/10^90 < θ < hi/10^90`):
  - lower: `3.317667207394095392733208298072381371461931021996677379180551322005774435309330447712567427`
  - upper: same prefix ending `...567428`
  - `p(lo/10^90)<0<p(hi/10^90)` verified by integer arithmetic.
  - This agrees with `c7-l-w3`'s 99-decimal θ to all 90 displayed decimals.
- Exact trigonometric identification: with `q(c)=8c^3−4c^2−4c+1`,
  the integer polynomial identity
  `T7(c)+1 = (c+1) q(c)^2` holds exactly (`T7(c)=64c^7−112c^5+56c^3−7c`), and
  `q(x/(7−x)) = 7 p(x)/(7−x)^3` holds exactly. Since `cos(π/7)∈(1/2,1)` is the
  unique root of `q` there and `x(c)=7c/(1+c)` maps it to the unique root of
  `p` in `(7/3,7/2)`, θ = `7cos(π/7)/(1+cos(π/7))` exactly.
- Exact floors `floor(θ^d)` for `d=1..10` are verified from the bracket:
  `3, 11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557`.
- Small-power upper checks `α(C7^n) ≤ θ^n`: verified exactly `3<θ`,
  `10<θ^2`, `33<θ^3` (and `θ^2>10`, `θ^3>33` by integer inequalities on the
  rational bracket). `α(C5^2)=5=θ(C5)^2`; `α(C5)=2<√5`. A 60-digit rational
  bracket for `√5` is in `outputs/theta_exact_brackets.json`.

### 3.2 Break-even formulas (`scripts/04_break_even_rate.py`)

For a width-block with total `J`, outside count `Q`, and context multiplicities
`a` (outside contexts) and `b` (inside contexts):

```
W = a Q + b (J − Q) = b J + (a − b) Q.
```

- **Brief normalization:** `λ_brief = (a−b)/b = a/b−1`, so
  `W = b (J + λ_brief Q)` and
  `ΔW = b (ΔJ + λ_brief ΔQ)`.
- **Paper normalization:** `λ_paper = b/(a−b) = 1/λ_brief`, so
  `W/(a−b) = λ_paper J + Q`; the preprint's `λ_k` values live here.
- For `ΔJ<0<ΔQ`, put `c=−ΔJ`, `g=ΔQ`. Then
  `ΔW>0 ⇔ λ_brief > c/g ⇔ λ_paper < g/c`, equivalently
  `a/b > (g+c)/g = (ΔQ−ΔJ)/ΔQ`.
- This equals preprint eq. (7):
  `xΔQ + y(ΔJ−ΔQ) = (x−y)ΔQ + yΔJ`.

**Note on `OBJECT.md` labels (important for CALIBRATION.md):** `OBJECT.md`
lines ~140–143 say "a (outside) and b (inside)" but write the weight as
`a J_k + (b−a) Q_k` and profit threshold `a/(b−a)`. That formula is consistent
if `a` means *inside* and `b` means *outside*; with the brief's labels
(`a`=outside, `b`=inside) the correct weight is `bJ+(a−b)Q`. Numerically
everything agrees; only the labels are inverted in that sentence.

### 3.3 Exact break-even numbers

**X^k tie prices** (`λ_paper = (R_k−Q_k)/(J_k−367^k)`, `R_k=(367^k−277^k)/2`):

| k | exact `λ_paper` | decimal | context threshold `a/b >` |
|---:|---|---:|---:|
| 2 | `367/16` | 22.9375 | 1.043596730245… |
| 3 | `614859/32576` | 18.874600933… | 1.052981252612… |
| 4 | `175663735/11063328` | 15.878019254… | 1.062980147838… |
| 5 | `171114181925/12532860832` | 13.653242003… | 1.073242677439… |
| 6 | `4255674265211/354978934790` | 11.988526214… | 1.083413088660… |
| 7 | `32786344470655831/3040237320693831` | 10.784139859… | 1.092728767717… |
| 8 | `3402534344122180118/344443392604567233` | 9.878355681… | 1.101231422748… |
| 9 | `5537506256953123577723/605472251689347128896` | 9.145763892… | 1.109340237933… |

The k=3..6 values round exactly to the paper's printed
`18.874601, 15.878019, 13.653242, 11.988526`.

**Primed alternatives** (observed `ΔJ, ΔQ`):

| k | `ΔJ` | `ΔQ` | observed `ΔQ/(−ΔJ)` | `λ_brief` break-even `(−ΔJ)/ΔQ` | `a/b >` |
|---:|---:|---:|---:|---:|---:|
| 3 | −2048 | 46976 | `367/16` = 22.9375 | `16/367` ≈ 0.043597 | `383/367` |
| 4 | −2084864 | 39486400 | `616975/32576` ≈ 18.939557 | `32576/616975` ≈ 0.052800 | `649551/616975` |
| 5 | −1416904704 | 22582906880 | `5513405/345924` ≈ 15.938197 | `345924/5513405` ≈ 0.062742 | `5859329/5513405` |
| 6 | −801656004608 | 10932089920448 | `170813905007/12525875072` ≈ 13.636884 | `12525875072/170813905007` ≈ 0.073331 | `183339780079/170813905007` |

Exact observation: the k=3 primed ratio equals `λ_2 = 367/16` exactly; the
k=4..6 primed ratios are close to but not equal to the preceding `λ_{k−1}`.

**θ-price thresholds.** Setting the weighted block count to `θ^{5k}`:

| k | `λ_brief` needed in `J+λQ=θ^{5k}` | `λ_paper` needed in `λJ+Q=θ^{5k}` |
|---:|---:|---:|
| 2 | 0.974298514209 | 0.994752626828 |
| 3 | 1.200816620657 | 1.052170869077 |
| 4 | 1.459296998304 | 1.136996672518 |
| 5 | 1.753915835855 | 1.244948486270 |
| 6 | 2.089426611664 | 1.373745632754 |
| 7 | 2.473564842102 | 1.522675247924 |
| 8 | 2.911708823366 | 1.691276461390 |
| 9 | 3.410953537833 | 1.879756135525 |

All are bracketed exactly in `outputs/break_even_rate.json` from the exact
`θ^{5k}` bracket. For every `k=2..9`, the observed X^k ratio `g/c` exceeds the
θ paper-price upper bound; for every primed `k=3..6`, the same holds, and the
observed `λ_brief` break-even `c/g` is below the θ-required `λ_brief` lower
bound (all exact comparisons True).

**At the paper's reported placement price** `λ_paper = 15.575061`:
- X^k switch is profitable (`λ_paper<g/c`) for k=3,4; not for k=5..9.
- primed switch is profitable for k=3,4,5; not for k=6.
- Width-5 repeat `(ΔJ,ΔQ)=(+786432,−10813440)` has break-even
  `λ_paper=55/4=13.75`; `15.575061>13.75`, positive exact change
  `(15.575061·786432−10813440)=22426349568/15625=1435286.372352>0`.

**Row-multiplicity ("price needed to reach θ") thresholds from the ceiling
models** (exact minimal integers, verified with rational θ bracket):
- single-level from `ρ_side=J_9^{1/45}`: `N_min=289955` (condition
  `J_9^{140} N^9 > θ^{6300}`);
- single-level from `R0=367^{1/5}`: `N_min=338630` (`367^{700}N^5>θ^{3500}`);
- iterated from `R0` at length 695: `N_min=309192` (`367^{139}N>θ^{695}`).
- At the paper's `N=22001`, both single-level ceilings are strictly below θ
  (exact integer comparisons True).
- The exact ordering of all 12 physical side-code rates is
  `J9 > J8 > J7 > J6 > Jp6 > J5 > Jp5 > J4 > Jp4 > J3 > Jp3 > J2`;
  the best is `J9^{1/45}` (verified by exact cross-multiplication).

## 4. Cross-worker re-checks (`scripts/05_cross_worker_recheck.py`)

Read-only inputs, independent reimplementation (no sibling script was executed
because several write into their own output directories):

- **c7-l-w1:** all 7 switch-price fractions (k=3..9) and primed ratios agree;
  placement arithmetic agrees (`22426349568/15625`); the 360-digit M in w1's
  float-ceiling script satisfies the preprint's 30-decimal bracket
  `m^700 < 10^21000 M < (m+1)^700` (arithmetic consistency only, not a
  reconstruction of the certificate); `N≈289954.276, 338629.740, 309191.155`
  match exact ceilings `289955, 338630, 309192`.
- **c7-l-w2:** all five dissociated-set witnesses (`greedy_m2` n=5,
  `greedy_m3` n=7, `greedy_m4` n=10, `dissoc_m2_n5`, `dissoc_m3_n7`) are
  verified dissociated in `F_7^m` by exact subset-sum enumeration and direct
  `{-1,0,1}` relation scan.
- **c7-l-w3:** its 99-decimal θ lies strictly inside my exact 90-decimal
  rational bracket, matches the 90-digit prefix, and `|p(decimal)|<10^-90`.
- **c7-l-w5:** its `known_alpha` table for C7 (3,10,33,108,367) matches the
  exact small values and explicit verification of the k4_108 and k5_367
  witnesses; its LP numbers are floating solver outputs and were not
  regenerated here.

## 5. Blockers / limitations

1. No real preprint certificate files (`bpz_seed.json`, etc.) exist in the
   read-only repo, so weight/separation validation is only on tiny toys.
2. `α(C7^3)≤33` is cited from the read-only pure-kernel Lean theorem
   `alpha_c7_pow3` + literature, not independently recomputed by this worker.
3. All results here are exact finite calibration / arithmetic; none changes the
   certified corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.
4. `OBJECT.md` has an `a,b` label inversion in its weight sentence (see §3.2).

## 6. Files

- `scripts/01_exact_small_powers.py` … `scripts/05_cross_worker_recheck.py`
- `outputs/exact_small_powers.{json,txt}`, `outputs/weight_rule_toys.{json,txt}`,
  `outputs/theta_exact_brackets.{json,txt}`,
  `outputs/break_even_rate.{json,txt}`,
  `outputs/cross_worker_recheck.{json,txt}`,
  `outputs/01_run.log` … `outputs/05_run.log`, `outputs/SHA256SUMS.txt`
- `submission.json`

Reproduce from this directory (each script standalone):

```bash
export CUDA_VISIBLE_DEVICES=""
for s in scripts/0*.py; do
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s"
done
```

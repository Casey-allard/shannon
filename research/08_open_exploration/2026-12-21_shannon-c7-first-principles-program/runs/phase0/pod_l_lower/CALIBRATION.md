# Pod L — CALIBRATION: exact small-power checks, constants, and rate screens

Worker `c7-l-w4` independently re-derived the cubic/chebyshev identities, the exact 90-digit θ bracket, the θ-price/break-even formulas and the toy validation of Lemma 2.1 / weight rule (2) (all 28 nonempty independent subsets of C7, all 784 width-2 products and all 306,936 row pairs: 0 mismatches). Its outputs are in `members/c7-l-w4/outputs/`.

All decisions below use exact integer / rational arithmetic. Runnable lead script:
`members/c7-pod-l/scripts/lead_analysis.py`; captured output:
`members/c7-pod-l/outputs/lead_analysis.json` (pinned interpreter
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).
Worker calibrations are in `members/c7-l-w*/outputs/`.

---

## 1. The constant `θ(C7)` — exact identity and rational enclosure

`θ = ϑ(C7) = 7cos(π/7)/(1+cos(π/7))` is the unique root `> 7/3` of
```
p(x) = x^3 + 7x^2 − 49x + 49.
```
- `p` has no rational root, so it is irreducible over `Q`; `disc(p) = 153664 = 392^2`.
- Exact rational bracket (from `lead_analysis.py`, bisection on `p`):
  \[
  \frac{414708400924261924091651037259}{125000000000000000000000000000}
  < \theta <
  \frac{3317667207394095392733208298073}{1000000000000000000000000000000},
  \]
  i.e. `3.3176672073940953744... < θ < 3.3176672073940953745...`
  (the script's 60-digit exact truncation is
  `3.317667207394095392733208298072381371461931021996677379180551`
  lower, `...552` upper).
- `p` has two other real roots: one in `(1,2)` (`≈1.274126679085…`, exact
  interval in output) and one in `(−12,−11)` (`≈−11.591793886480…`); the
  latter has modulus `> 11 > θ`.
  Hence **θ is not a Perron number** and cannot be the spectral radius of a
  nonnegative integer matrix (Proposition 3.3 of `OBJECT.md`).
- `θ^d ∉ Q` for every `d ≥ 1` (Lemma 3.4). Exact `floor(θ^d)` for `d = 1..10`:
  `3, 11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557`.
  So `α(C7^⊠d) ≤ floor(θ^d)` strictly, with equality impossible.

## 2. Certified corridor, records, and efficiency

Certified lower checkpoint `B = 3.2588407547461085`; external row-dependent
report `B_ext = 3.258840854198368...`; `θ = 3.3176672073940953927...`.
`θ/B = 1.0180513431`, so `(B/θ)^700 ≈ 3.6410·10^{−6}`: the best known
700-coordinate code is ~2.7·10^5 times smaller than `θ^700`. The gap is
asymptotic, not a finite constant.

Known lower records `M_d` (all from prior campaigns; not re-claimed) versus
exact `floor(θ^d)`:

| d | `M_d` | `M_d^{1/d}` | `floor(θ^d)` | `M_d / θ^d` |
|---:|---:|---:|---:|---:|
| 1 | 3 | 3.000000 | 3 | 0.90425 |
| 2 | 10 | 3.162278 | 11 | 0.90852 |
| 3 | 33 | 3.207534 | 36 | 0.90368 |
| 4 | 108 | 3.223710 | 121 | 0.89144 |
| 5 | 367 | 3.257866 | 401 | 0.91307 |
| 6 | 1120 | 3.222575 | 1333 | 0.83989 |
| 7 | 3686 | 3.232272 | 4424 | 0.83315 |
| 8 | 12143 | 3.239968 | 14677 | 0.82730 |
| 9 | 39652 | 3.242786 | 48696 | 0.81427 |
| 10 | 134753 | 3.258021 | 161557 | 0.83408 |

Note `M_d^{1/d}` is **not** monotone (`d=5` beats `d=6,7,8,9`); the rate
functional `R_m(A)` is defined with a supremum over all `N`, so non-monotone
finite records are expected and harmless.

## 3. Exact small-power codes and controls

### 3.1 `C7`

- `α(C7) = 3`: witness `{0,2,4}` (pairwise differences `±2,±3 ∉ {0,±1}`).
- `α(C7^⊠2) = 10`: explicit 10-code found and verified by
  `lead_analysis.py`:
  `[(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]`;
  exact maximum confirmed independently by `scipy.optimize.milp` (HiGHS,
  optimal value 10), by prior exact MILP/DP (`lq-p3-w23`, `LIFT_THEORY.md`)
  and by worker `c7-l-w4` via two exhaustive bitset algorithms
  (branch-and-bound 1061 nodes; Bron–Kerbosch 83,181 maximal sets, 980
  maximum 10-sets). Rate `√10 = 3.1622776602 < 3.25884`.
- `α(C7^⊠3)≥33`: worker `c7-l-w4` independently verified an explicit 33-word
  witness (528 pairs, 0 conflicts); the matching upper bound `≤33` is a
  prior pure-kernel Lean theorem `ShannonC7/AlphaC7Cube.lean:5679`
  (`alpha_c7_pow3`, line 5632 `alpha_c7_pow3_le`) and Baumert et al. 1971,
  not recomputed here.
- `α(C7^⊠4)=108`, `α(C7^⊠5)=367`, `α(C7^⊠6)=1120`,
  `α(C7^⊠7)=3686`, `α(C7^⊠8)=12143`, `α(C7^⊠10)≥134753` are prior records.
  None reaches `θ` (see table §2).

### 3.2 `C5` control (pentagon code attains the Lovász ceiling in a power)

- `θ(C5) = √5`, and `θ(C5)^2 = 5`.
- Explicit code in `C5^⊠2`: `{(i, 2i mod 5) : i=0..4}` =
  `[(0,0),(1,2),(2,4),(3,1),(4,3)]`; verified independent (each pair differs
  in a coordinate by `±2`). It has size `5`, so `α(C5^⊠2)=5=θ(C5)^2`
  (matches Lovász / Shannon).
- Conflict-graph calibration: `m=1` singletons on `Z5`, `H_A` = looped `C5`.
  `N=1` one-shot max `= α(C5)=2`; `N=2` gives `5` and rate `5^{1/(2)}=√5`.
  So this block-system family reproduces `R_1(Z5)=Θ(C5)=√5` exactly.
  **Calibration passed: the formalism does not over-kill C5.**

### 3.3 `G27` contrast (theta not attained — outside the lower-bound family)

`G27 = SRG(27,10,1,5)` has `θ(G27)=9` while `Θ(G27)≤7<9=θ(G27)`
(prior positive control). This is a reminder that `Θ<θ` is possible; it is
**not** evidence about `C7` either way. Recorded here only because the
calibration compass asks every pod to state it.

## 4. Block-system base-identity checks (Definitions 1.1–1.4)

Exact checks performed in `lead_analysis.py`:

| identity | exact check |
|---|---|
| B1 `R_1(Z7)=Θ(C7)` | singleton alphabet `Z7`; independent `W` in looped `C7^⊠N` = code in `C7^⊠N`; definition identity |
| B2 `R_1(Z5)=√5` | looped `C5`; `N=1`: max 2; `N=2`: pentagon code size 5 verified; `5^{1/2}=√5=θ(C5)` |
| B3 one-shot (`N=1`) | `α_w(H_A)`: for `Z7` singletons `=3`; for `Z5` singletons `=2` |
| B4 `s=1` | `R_m=w_1^{1/m}` (only row `a^N`) |
| B5 edgeless conflict graph | `m=1` versions `{0},{2},{4}` are pairwise separated; union size 3; `R_1=3=(Σw)^{1/1}`; `H_A^⊠N` edgeless so max weight `3^N` |
| B6 `N=2` C7 | 10-code verified; rate `√10` |
| B7 weighted-theta screen | unconditional `R_m(A)≤θ`; on `Z7` singletons `θ_w(C7)=θ` matches `3.317667...`; on `Z5` singletons `θ_w(C5)=√5` matches |

Note on B7: `θ_w(H_A)` is the vertex-weighted Lovász theta of the looped
conflict graph; for the singleton systems it reduces to the ordinary
`θ(C7)`, `θ(C5)`. The implementation of a general weighted-theta SDP is a
worker-level task (`c7-l-w4/w5`); no numeric SDP claim is used in any proof
above.

## 5. Constant match for the row-dependent (preprint) numbers

Extracted from the external preprint (finite data, not re-certified here):

- Unprimed baseline rate (before switches):
  `3.258840795535938242799773966346` (lower endpoint).
- After the 43 ordinary switches: `3.258840827669264950321601070159`.
- After primed versions (no further changes):
  `3.258840828731223554563197773125`.
- Final `M^{1/700}`: `> 3.258840854198368095938177042064`.
- Width-6 switch: `ΔQ = +153,204,273,547,596`,
  `|ΔJ| = 165,983,515,200,036` (an outside occurrence gains, an inside
  occurrence loses); the break-even ratio `ΔQ/|ΔJ| = 0.9230...`.
  The placement shadow price quoted in §5.6 is `a/(b−a) = 15.575061`.
- Width-5 alternative price `λ = 13.653242`; width-6 `λ = 11.988526`
  (first-order, before exact recomputation of (2)).

These are finite-layout data. In the `OBJECT.md` notation: the baseline
layout is a finite block system `A_0`; each switch changes the version
weights inside `A_0`, hence changes `R_m` by a tiny amount; the gains are
all at the `10^{−8}` level in rate and do not approach `θ` (see §2).

## 6. What is *not* claimed

- No finite code (`10`, `33`, `108`, `367`, `1120`, `134753`, the external
  `M` at `d=700`, or any worker witness) is a capacity proof.
- No weighted-theta SDP value above is used as a proved theorem; only the
  exact arithmetic identities and the unconditional `θ(C7)` upper bound are.
- `Θ(C7)=θ` and `Θ(C7)<θ` both remain open.


## 7. Worker calibration results (exact; full evidence in members/)

### 7.1 Small powers & weight-rule toys (`c7-l-w4`)

- `α(C7)=3` exhaustive (7 independent triples, no independent 4-set).
- `α(C7^2)=10` exact by two exhaustive bitset algorithms:
  - max-clique branch-and-bound on the non-conflict graph, 1061 nodes;
  - Bron–Kerbosch enumeration: 83,181 maximal sets, 980 maximum sets of size 10;
  - own 10-word witness verified (45 pairs, 0 conflicts), plus
    `external/c7_proof_bundle/certificates/witness_k2_10.json` verified.
- `α(C7^3)≥33`: explicit 33-word witness verified; upper `≤33` cited from
  read-only Lean `ShannonC7/AlphaC7Cube.lean:5679` (`alpha_c7_pow3`,
  line 5632 `alpha_c7_pow3_le`) and Baumert et al. (not recomputed here).
- C5: `α(C5)=2`, `α(C5^2)=5` exact; pentagon code verified.
- Lemma 2.1 / weight rule (2) toys: all 28 nonempty independent subsets of
  `C7`; all `784` width-2 products are codes; all `306,936` row pairs give
  `product(A)⊥product(B) ⟺ ∃ aligned separating factor` with 0 mismatches;
  weight rule equals popcount; repeated-factor example `9`; mixed-width
  `[2,1]` 100 samples 0 mismatches; parity-histogram identity depths 1–4.
- Real preprint `bpz_seed.json/rules.json/code.json/rectangles.json/
  exchanges.txt` are **absent repo-wide**; large finite instances not replayed.

### 7.2 Exact theta algebra / dual spectrum / defect (`c7-l-w3`)

- Roots of `p`: `θ=3.3176672073940953927332082980…`,
  `θ_2=1.2741266790854493564…`, `θ_3=−11.5917938864795447491…`
  (99 decimals in `members/c7-l-w3/outputs/theta_exact.json`).
- Unique optimal single-copy dual
  `M*=θI−J+((7−θ)/2)A(C7)`; eigenvalues `0` on `{0,±3}`, `α=5.61356415063…`
  on `±1`, `β=2.49827107525…` on `±2`; `rank M*=4`,
  `ker M*=span{1,Re χ_3,Im χ_3}`. Unique optimal primal `X*` circulant rank 3
  support `{0,±3}`.
- Explicit optimal dual for all `n`: `M_n=θ^n I−J+Y_n`,
  `(Y_n)_{x,z}=g(z−x)` on `D_n={−1,0,1}^n\{0}`, `g(d)=θ^{n−|supp d|}y^{|supp d|}`,
  `y=(7−θ)/2`; eigenvalues `μ̂_n(a)=∏_i w(a_i)−7^nδ_{a,0}`,
  `w(0)=7,w(±1)=α,w(±2)=β,w(±3)=0`; min positive eigenvalue `β^n`,
  max on `B_0\{0}` is `7^{n−1}α`; verified exactly for `n=1,2`, float
  `1e−13/2.5e−12` for `n=3,4`.
- Defect identity (★) and bounds (★bounds); `φ_1=0.09058`, `φ_2=0.06746`
  inside bounds; C5 `n=2` has `φ_2=0=δ_2` (equality).
- Mechanism LP: Layout A `M=U=9`; Layout B `M=6`, `U=17.5>θ^2=11.0069`.

### 7.3 Delsarte LP, circular rounding, gauge codes (`c7-l-w5`)

- Eigenvalues `λ_a=∏(1+2cos(2πa_i/7))−1`, degree `3^d−1`,
  `λ_min=−0.8019377·3^{d−1}−1`; Hoffman ratio bound at `d=1` equals `θ`.
- Delsarte LP over signed-permutation orbit types: `LP_n=θ^n` for `n=1..5`:
  `3.317667207, 11.006915699, 36.51728298, 121.152193, 401.942659`;
  C5 control `LP_n=5^{n/2}`; strict `LP_n>α_n` at all tested `n`; at `n=2`
  optimal inner distribution is fractional on six orbit types with positive
  dual weight on five types (no integral design).
- Appendix A phases `(0,14,83,220,379)`, `d=5,N=382`: 382 distinct images,
  31 conflict edges (max degree 3, non-circulant), HiGHS exact MIS `=362`;
  362-word code verified independent; rate `362^{1/5}=3.24894017`.
- Phase-averaged rounding `Θ≥(N−E)^{1/d}`: max over scanned power-7 slopes
  `d≤8` is `3.225373` (`d=5,N=382`); below `B`.
- Translation quotient codes: d=2 best 7, d=3 best 28; d=4 max
  translation-invariant `105` (verified union-of-cosets witness
  `H=⟨(1,2,6,1)⟩` with 15-point quotient MIS; upper uses `α(C7^4)=108`);
  d=5 explicit 343-word `[5,3]` linear code, quotient complete.
  Signed-permutation-invariant and sign-flip-invariant optima `3^d`
  (`{0,±2}^d`), rate 3.

### 7.4 Row budget / ordinary algebra / price (`c7-l-w1`)

- Ordinary seed algebra: `|N|=|E_k|=(367^k+277^k)/2`,
  `|R_k|=(367^k−277^k)/2`; balanced `B` rate `3.2586275362831`; universal
  monotone bound `3.292350390535855<θ`; exact componentwise DP over all
  ordinary tuples for widths `5k, k≤35`: max block rate
  `3.2613769998951416` (attained upper bound `k=35`, letter `B`);
  `N,A,D,O,H,V` rates equal `367^{1/5}`.
- Row-budget ceilings: `ρ_θ=3.270614297688`; ceilings
  `3.305468184792<θ` (`ρ_side=3.258588288071` from `J_9`),
  `3.308297016604<θ` (`ρ=3.261376999895`); iterated (`k=140`)
  `3.305075093874<θ` from `R_0=367^{1/5}`, `3.259175759779<θ` from actual
  rate; row thresholds `N_min=289955`, `338630`, `309192` (w4 exact integer
  checks); actual `22001`.
- Closure/min-cut equivalence verified 40/40 random instances; price identity
  `(x−y)ΔQ+yΔJ` exact; paper switch prices reproduced.

### 7.5 Linear/dissociated arithmetic codes (`c7-l-w2`)

- `D_7(1)=2, D_7(2)=5, D_7(3)=7, D_7(4)=10, D_7(6)=15, D_7(8)=20`;
  all lower witnesses verified by an independent meet-in-the-middle over
  `{−1,0,1}`-coefficients; exact values use the Lovász theta bound.
- `D_7(m) ≥ floor(5m/2)` (direct sums of `D_7(2)=5` and `D_7(1)=2`);
  `D_7(m) ≤ floor(m log_2 7)` and `≤ floor(2.606193906…·m)` (theta).
- Explicit `[5,3]` linear code `H=ker[[1,0,2,4,1],[0,1,1,1,3]]`: 343 words,
  0 bad pairs among 58,653; `Θ≥343^{1/5}=7^{3/5}=3.2140958497…`.
- `3/5 ≤ R_lin ≤ log_7 θ = 0.61629869609…`.
- Cyclic/power family: exhaustive over all monic irreducible degree-`m`
  polynomials: none for `(m,n)=(2,5)` [21], `(4,10)` [588], `(5,12)` and
  `(5,13)` [3360 each]; one for `(3,7)` (`f=t^3+t^2+t+2`, 20 tested).
- Open: `D_7(5) ∈ {12,13}`; `D_7(m)≤(5/2)m+O(1)` unproved.

### 7.6 Cross-checks

- `w4` exact-verified all five `w2` dissociated witnesses; `w3` θ decimal
  lies inside `w4`'s 90-digit bracket; `w1`/`w4` price/placement/M-threshold
  arithmetic agree; `w5` small witnesses re-verified by `w4`.

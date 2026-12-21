# T-4 theorem attempt (p3-w18): entropy + global Fourier / clique constraints

**Status: NUMERICAL ONLY — the all-d target inequality is NOT proved.**
Only the elementary all-d bound `m_d(I) ≥ 0` (equivalently `|I| ≤ (7/2)^d`) is proved.
The precise gap and the exact falsifiers of the intermediate entropy/Fourier
shortcuts are identified below. No counterexample to the target exists in this
work (the target is the open statement `Θ(C₇) < ϑ(C₇)`); the falsifiers are for
intermediate inequalities a proof would have needed.

## 0. Setting and notation

- `C₇` has vertex set `Z₇ = {0,…,6}` and edges `{a, a±1}`.
- `C₇^{⊠d}` has vertex set `Z₇^d`; distinct `u,v` are adjacent iff
  `u − v ∈ {0,±1}^d` (differ by `0` or `±1` in every coordinate).
- `I ⊆ Z₇^d` is an **independent set**, `M = |I| ≥ 1`, `x = 1_I`.
- `K := {0,±1}^d`; `r(e) := #{v ∈ I : v+e ∈ I}` for `e ∈ Z₇^d`. Independence
  is exactly `r(e) = 0` for `e ∈ K\{0}` and `r(0) = M`.
- `X` is uniform on `I`. All entropies are in **nats**: `H(X) = log M`.
- Fourier: `x̂(χ) = Σ_{v∈I} e^{−2πi χ·v/7}`, `m(χ) = |x̂(χ)|²`,
  `x̂(0) = M`; `χ ∈ Z₇^d`.
- `ϑ(C₇) = 7 cos(π/7)/(1 + cos(π/7)) = 3.3176672073940954`,
  `log(7/ϑ) = 0.7466482614752552`,
  `log(7/(2ϑ)) = 0.053501080915309696`.

## 1. Target theorem (open; attempted, not proved)

**Theorem T4.1 (target).** There exists `ρ < ϑ(C₇)` such that for every `d ≥ 1`
and every independent set `I ⊆ C₇^{⊠d}`, `|I| ≤ ρ^d`.

Equivalently, with the per-coordinate volume/Shannon entropy deficit
`δ_d(I) := (1/d)(d log 7 − H(X)) = log 7 − (1/d) log |I|`, the target is a
uniform gap `δ_d(I) ≥ log(7/ϑ) + ε` (all `d,I`, some `ε>0`).

**Derived all-d quantity (candidate margin).**
`m_d(I) := δ_d(I) − log 2 = log(7/2) − (1/d) log |I|`. It is a genuine all-d
quantity. Proved lower bound: `m_d(I) ≥ 0` (Lemma L1). The target would follow
from a uniform lower bound `m_d(I) > log(7/(2ϑ)) = 0.0535010809153` for all
`d,I` (strictly, `≥ log(7/(2ρ))` for some `ρ<ϑ`), because
`M^{1/d} ≤ (7/2) e^{−m} < ϑ`. **That uniform bound is not proved.**

## 2. Proved all-d lemmas

### L1 (2^d-clique packing / clique Parseval; equivalent forms)
For every independent `I ⊆ C₇^{⊠d}`:
`|I| ≤ (7/2)^d`, i.e. `m_d(I) ≥ 0`, i.e. `δ_d(I) ≥ log 2`.

*Proof 1 (double counting).* For `a ∈ Z₇^d` put `Q_a = a + {0,1}^d`. Distinct
points of `Q_a` differ by a nonzero vector in `{−1,0,1}^d`, so `Q_a` is a clique
in `C₇^{⊠d}` and `y(a) := |I ∩ Q_a| ≤ 1`. For each `v ∈ I` there are exactly
`2^d` values `a = v − e` (`e ∈ {0,1}^d`) with `v ∈ Q_a`. Hence
`2^d M = Σ_a y(a) ≤ 7^d`, so `M ≤ (7/2)^d`. ∎

*Proof 2 (Fourier; the form used against the window identity).*
`ŷ(χ) = x̂(χ) Π_j (1 + e^{2πiχ_j/7})`. Parseval and `y ∈ {0,1}` give
`2^d M = Σ_a y(a)² = (1/7^d) Σ_χ m(χ) W(χ)`, where
`W(χ) = Π_j 4 cos²(πχ_j/7) = Π_j (2 + 2cos(2πχ_j/7)) ≥ 0`. Dropping the
non-principal (`χ ≠ 0`) nonnegative terms:
`2^d M ≥ (1/7^d) M² W(0) = (4/7)^d M²`, hence `M ≤ (7/2)^d`. ∎

### L2 (exact global window / autocorrelation identity)
For every independent `I`:
`Σ_{e∈{0,±1}^d} r(e) = r(0) = M`; equivalently
`(1/7^d) Σ_χ m(χ) K(χ) = M`, where
`K(χ) = Π_j (1 + 2cos(2πχ_j/7))`.

*Proof.* `r(e) = Σ_v x(v)x(v+e) = (1/7^d) Σ_χ m(χ) e^{2πiχ·e/7}` (inverse DFT;
`m` is even). Summing over `e ∈ K`:
`Σ_{e∈K} e^{2πiχ·e/7} = Π_j (1 + e^{2πiχ_j/7} + e^{−2πiχ_j/7}) = K(χ)`.
So `Σ_{e∈K} r(e) = (1/7^d)Σ_χ m(χ)K(χ)`. The left side is
`r(0) + Σ_{e∈K\{0}} r(e) = M + 0 = M` by independence. ∎

### L3 (sign structure / odd-window decomposition)
`λ(k) := 1 + 2cos(2πk/7)` takes values
`λ(0)=3`, `λ(±1)=2.2469796037>0`, `λ(±2)=0.5549581321>0`,
`λ(±3)=−0.8019377358<0`. Hence `K(χ) = Π_j λ(χ_j)` has sign `(−1)^{b(χ)}`,
where `b(χ) := #{j : χ_j ∈ {3,4}}`. Define
`N_odd := Σ_{χ : b(χ) odd} m(χ)|K(χ)|` and
`N_even+ := Σ_{χ ≠ 0, b(χ) even} m(χ)K(χ)`. Then L2 is exactly
`3^d M² + N_even+ − N_odd = 7^d M`, i.e.
`N_odd − N_even+ = 3^d M(M − (7/3)^d)`.
In particular, if `M > (7/3)^d` then nonzero Fourier mass must sit on
negative-`K` (`b` odd) frequencies. ∎

### L4 (fiber conditional-entropy bound from independence)
For each coordinate `i` and each fixed `u ∈ Z₇^{d−1}`, the fiber
`S_u = {a : (u_{<i}, a, u_{>i}) ∈ I}` is an independent set of `C₇`, so
`|S_u| ≤ α(C₇) = 3`. Hence `H(X_i | X_{−i}) ≤ log 3`. Consequently
`Σ_i H(X_i | X_{−i}) ≤ H(X)` (since `X_{<i} ⊆ X_{−i}` implies
`H(X_i|X_{−i}) ≤ H(X_i|X_{<i})`, and `Σ_i H(X_i|X_{<i}) = H(X)`). ∎
This is a **lower**-type relation only; it yields no upper bound on `H(X)`.

### L5 (clique slice inequalities)
For every coordinate `i` and `t ∈ Z₇`:
`N_i(t) + N_i(t+1) ≤ (7/2)^{d−1}`, where `N_i(t) = |{v ∈ I : v_i = t}|`.
*Proof.* Sum `y(a)` (from L1) over all `a` with `a_i = t`. Each `v ∈ I` with
`v_i ∈ {t,t+1}` is counted `2^{d−1}` times (choice of `e_{−i} ∈ {0,1}^{d−1}`).
So `2^{d−1}(N_i(t)+N_i(t+1)) ≤ 7^{d−1}`. ∎
Summing over `t` recovers L1 (`2M ≤ 7(7/2)^{d−1}`). At record density the
constraint is `p_i(t)+p_i(t+1) ≤ (7/2)^{d−1}/M`, which for `d=5, M=367` is
`0.4089 > 2/7 = 0.2857`, so its entropy consequence is vacuous there.

### L6 (entropy / Shearer bounds; all valid)
`H(X) = log M`; `H(X_i) ≤ log 7`; `H(X_i,X_j) ≤ log 49`.
Pair Shearer (pairs cover every coordinate `d−1` times):
`H(X) ≤ (1/(d−1)) Σ_{i<j} H(X_i,X_j) =: U_pair`.
Also `H(X) ≤ Σ_i H(X_i)` (subadditivity). Both are all-d valid but loose:
trivially `U_pair ≤ (d/2) log 49 = d log 7`, which is weaker than L1's
`d log(7/2)`; and on every corrected-benchmark record `U_pair − H(X)` is huge
(see §4: `U_pair` = 7.68–13.29 nats vs `H(X)` = 4.68–8.21 nats).

## 3. Attempted proof of T4.1 and its exact gaps

**Attempted chain.**
1. *Volume step:* L1 gives `log M ≤ d log(7/2)`, i.e. `m_d(I) ≥ 0`.
2. *Entropy strengthening (hoped):* use independence to beat the trivial
   product bound. Three routes were tried:
   - (a) single-coordinate Shearer `H(X) ≤ (1/2)Σ_i H(X_i)` (would give
     `M ≤ 7^{d/2} = 2.64575^d < ϑ^d`);
   - (b) 2-point Shearer margin `mean_{i<j} I(X_i;X_j) > (3/7)^d`
     (round-1 `P3-PAIRMI-KILL`);
   - (c) pair Shearer `U_pair`.
   (a) and (b) are **false** with explicit record falsifiers (§4). (c) is valid
   but exponentially loose: `H(X_i,X_j)` is close to `H(X_i)+H(X_j) ≤ 2log7`,
   so `U_pair ≫ log M`.
3. *Fourier strengthening (hoped):* combine the exact window identity L2 with
   the clique Parseval identity L1 to forbid `M` near `(7/2)^d`. To test this
   precisely we solved the symmetry-reduced LP over **all** spectral measures
   `m(χ) ≥ 0` with `m(0) = M²`, `m(χ) ≤ M²` satisfying the three exact global
   identities (P) `Σm = 7^d M`, (W) `ΣmK = 7^d M`, (C) `ΣmW = 7^d·2^d M`
   (separately per pattern under signed coordinate permutations; the LP is the
   exact invariant reduction of the full relaxation). The optimal `M_LP(d)` is
   a numerical upper bound on every `M` not excluded by these identities:

   | d | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
   |---|---|---|---|---|---|---|---|---|
   | `M_LP(d)` | 11.006916 | 38.800998 | 137.024203 | 499.573942 | 1827.931238 | 6400.172202 | 22423.451507 | 78655.925578 |
   | `M_LP^{1/d}` | 3.317667 | 3.385434 | 3.421364 | 3.465133 | 3.496713 | 3.497371 | 3.498145 | 3.499211 |
   | `M_LP/(7/2)^d` | 0.898524 | 0.904980 | 0.913114 | 0.951173 | 0.994378 | 0.994753 | 0.995768 | 0.997974 |
   | `M_LP/ϑ^d` | 1.000000 | 1.062538 | 1.131009 | 1.242899 | 1.370765 | 1.446645 | 1.527706 | 1.615236 |

   The optimum rate climbs to `7/2 = 3.5` and `M_LP/ϑ^d` grows without bound
   (`1.615` at d=9). Hence **no inequality derived from the three exact
   second-moment Fourier identities plus `0 ≤ m ≤ M²` can imply the target
   `M ≤ ρ^d`, `ρ<ϑ`**; at d=7 the identities still admit `M` up to 6400 while a
   target `ρ=3.30` would need `M ≤ 3.30^7 ≈ 4262`. (LP solved with SciPy/HiGHS;
   finite-level numerical LP, not an exact rational certificate.)
4. *Entropy–Fourier coupling (the missing step):* what is missing is an
   inequality converting the forced negative-`K` mass of L3 (and the 0/1
   integrality of `x`, equivalently of `y = 1_{0,1}^d * x`) into an entropy
   deficit beyond `log 2`. The Fourier identities constrain only second
   moments of `x`; the entropy `H(X)` depends on the full distribution, and the
   LP extremal measures need not be realizable by any `0/1` vector. No such
   coupling was proved.

**Exact gap (one sentence).** It remains to prove that the 0/1 integrality of
`x` (equivalently `y ∈ {0,1}^{7^d}`) forces a strict exponential saving
`M ≤ (7/2)^d e^{−(log(7/(2ϑ))+o(1))d}` — a factor `(7/(2ϑ))^d = 1.05496^d`
below the clique/Fourier-second-moment optimum — whereas the proved all-d
machinery (clique packing, window identity, entropy chain rule/Shearer, fiber
bounds) only gives `M ≤ (7/2)^d`, and the second-moment Fourier/clique LP is
asymptotically tight at `7/2`.

## 4. Exact falsifiers of the intermediate inequalities

1. **Falsifier of `H(X) ≤ (1/2) Σ_i H(X_i)` (and hence of `M ≤ 7^{d/2}`).**
   The d=5 code `M=367` (`seed_d5_367.txt`) has `H(X)=5.905361848055` nats,
   `(1/2)Σ_i H(X_i)=4.862945347217` nats, deficit **1.042416500838 nats**;
   `M=367 > 7^{d/2} = 129.641814`. The inequality is false already at d=5.
2. **Falsifier of the 2-point Shearer/entropy margin
   `mean_{i<j} I(X_i;X_j) > (3/7)^d`.** Round-1 `P3-PAIRMI-KILL`: d=5 `M=367`
   has mean pairwise MI **0.005476436065** nats `< (3/7)^5 = 0.014458261439`
   (deficit 0.008981825374 nats); frozen gate fails at
   `species1.beats_local_decay.d5`. (Recomputed on the corrected benchmark:
   the d=5 mean MI is unchanged at 0.005476436065 nats.)
3. **Falsifier of "the three Fourier identities alone bound below ϑ":
   the LP table in §3** — `M_LP(d)^{1/d} → 3.5 > ϑ`. This is a quantitative
   no-go (numerical LP) rather than a single-record counterexample.
4. **Target T4.1 itself:** no counterexample exists or is claimed; proving it
   would resolve the open `Θ(C₇)` vs `ϑ(C₇)` question. It is reported open.

## 5. Numerical evaluation on the corrected benchmark

Benchmark (corrected d6 `M=1118` from
`runs/round1/pod4_witness/data/d6_stage25_1118.txt`; all five codes re-audited
here with **0 adjacent pairs** via exact FFT autocorrelation):

| code | d | M | rate `M^{1/d}` | `δ_d` (volume deficit) | `m_d` (clique slack) | target gap `log(ϑ/M^{1/d})` | mean pair MI | `U_pair` | Shearer slack/coord |
|---|---|---|---|---|---|---|---|---|---|
| M108_d4 | 4 | 108 | 3.223709795 | 0.775377342274 | 0.082230161714 | +0.028729080799 | 0.051226601720 | 7.676742 | 0.748653 |
| M367_d5 | 5 | 367 | 3.257865967 | 0.764837779444 | 0.071690598884 | +0.018189517969 | 0.005476436065 | 9.712200 | 0.761368 |
| M1118_d6 | 6 | 1118 | 3.221614965 | 0.776027373436 | 0.082880192876 | +0.029379111961 | 0.020887352 | 11.582049 | 0.760459 |
| M3670_d7 | 7 | 3670 | 3.230263939 | 0.773346300334 | 0.080199119774 | +0.026698038859 | 0.072377522 | 13.245815 | 0.719695 |
| M3686_d7 | 7 | 3686 | 3.232272032 | 0.772724843594 | 0.079577663034 | +0.026076582119 | 0.065837459 | 13.285032 | 0.724676 |

Per-dimension candidate margin `m_d = min over codes at d`: d4 0.082230161714,
d5 0.071690598884, d6 0.082880192876, d7 0.079577663034. All exceed the
Species-1 gate v6 baselines `(3/7)^d` = d4 0.033735943357, d5 0.014458261439,
d6 0.006196397759, d7 0.002655599040 (gate v6 formally PASSES, 0.078 s), and
all exceed the target slack 0.053501080915 — **but this is a finite-level
numerical fact on five records, not an all-d proof of a lower bound on `m_d`**.

**Exact global Fourier identities on the records (all five pass to machine
precision; relative residuals ≤ 1.3×10⁻¹⁵):** Parseval `Σm/(7^d M) = 1`;
window `ΣmK/(7^d M) = 1`; clique Parseval `ΣmW/(7^d 2^d M) = 1`;
signed decomposition `N_odd − N_even+ = 3^d M² − 7^d M`. Example d=5 M=367:
`N_odd = 3.1175×10⁷`, `N_even+ = 4.6140×10⁶`, RHS `2.6561×10⁷`.
Non-principal b-shell fractions `(b=0,1,2,3,4)`:
d4 `[.06929,.63424,.24134,.05220,.00294]`,
d5 `[.05993,.53565,.30116,.07925,.01448]`,
d6 `[.04590,.37207,.34655,.17100,.05078]`,
d7(3670) `[.01751,.20049,.45723,.23961,.06372]`,
d7(3686) `[.02046,.24186,.42512,.22670,.06322]`.
`max_{χ≠0}|x̂(χ)|/M`: 0.684613, 0.674063, 0.643811 (M1118), 0.740581, 0.692482.

## 6. Honest summary

- **Proved all-d:** `M ≤ (7/2)^d` / `m_d(I) ≥ 0` (L1), window identity (L2),
  odd-window identity (L3), fiber bound `H(X_i|X_{−i}) ≤ log3` (L4), slice
  inequalities (L5), Shearer/subadditivity (L6). None of these gives
  `M ≤ ρ^d`, `ρ<ϑ`.
- **Numerical only:** corrected-benchmark values of the genuine all-d
  quantities `δ_d, m_d`, the Fourier identity residuals and b-shell masses, and
  the LP table proving the second-moment identities saturate at rate 3.5.
- **Killed/failure:** the entropy-only shortcuts (a),(b); the Fourier/clique
  second-moment route (LP no-go); the target remains open with the exact gap
  `log(7/(2ϑ)) = 0.0535010809` nats/coordinate below the clique bound plus
  `0/1` integrality not captured by the identities.

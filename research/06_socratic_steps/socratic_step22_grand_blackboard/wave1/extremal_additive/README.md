# Wave 1 seat report — `extremal-additive` (task-21)

**Date:** 2026-12-16 · **Anchor:** origin/main `110162c` (wick) · **Seat dir:** `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/`
**Inputs read:** WAVE1_BRIEF, DISPATCH_PLAN, EXTERNAL_FRONTIER_AUDIT (I2/I5/I8), PROBLEM_ANATOMY_PHYSICS, STEP21_SYNTHESIS §0–3, STATE_SYNTHESIS §3; archive_search over `sum-product`, `sumset`, `additive energy`, `Stepanov`, `Bombieri`, `Hadamard`, `sunflower`, `multiplicity bound`, `polynomial method`, `Hasse derivative`, `rank increase`.
**Tags:** [Proved] / [Numerical] / [Idea] / [Refuted]. No commits; all writes are in this seat directory. No background jobs were left running.

## 0. One-screen verdict

- **No new Θ(C₇) bound, spectral point or construction.** Both imported mechanisms fail their first test; neither is decisive.
- **H22-016 (I5, effective sum–product): tested.** The exact optima are *not* random-like additively: |S+S| is 0.48–0.63 of 7^d (z = −3.9, −13.8, −92.2, −595.9 against a uniform random k-subset null), normalised E₊ (=E₊/(k⁴/N)) = 2.42, 2.48, 4.54, 6.25 vs null 1.61, 1.51, 1.37, 1.24; **multiplicatively they are random-like** (|S·S| within ±1 sd of the null). But every finite-field sum–product bound max(|S+S|,|S·S|) ≥ |S|^{1+ε} is **vacuous at this density**: k = 7^{0.60d} needs ε > 2/3. The small sumset lands the optima in the known high-additive-energy **NL-1** branch (E₊ = k³·7^{−0.20d}). No decision route.
- **H22-018 (I2, Stepanov–Bombieri): tested, refuted as a finite-field import.** The canonical multiplicity-1 Bombieri pair from 1_S*1_A=0 is u↦Au (u supported on S): injective because A is invertible, image vanishes on S ⇒ |S| ≤ 7^d/2 (24 / 171 for d=2,3, base 3.5) — **worse** than Delsarte ϑ^d (11.007 / 36.517). ERH's free-multiplicity step is a Frobenius r-th power; on the F₇ function algebra v↦v⁷=v is the identity. No beat of Delsarte.
- Side probes: 980 optimal C7² codes = 20 translation orbits = **3 orbits under Aut(C7²)=D7≀S2⋉Z7²**; the 588 codes with |S+S|=29 (12 orbits) are exactly the additively decomposable ones (S=A+B), the 392 with |S+S|=31 are not. OA profile: exact strength 0, chi²/cell at t=2 falls 0.80→0.095 (d=2→5; random null ≈1). All 12 new Hadamard orders are ≢0 mod 49 ⇒ no direct q=7 OA(·,·,7,2). Max nonzero affine-hyperplane occupancy ≈1/3 for all d (vs 1/7 random).

## 1. Hypothesis card H22-016 — effective sum–product at critical density

```
H22-016 effective sum–product at critical density            State: tested (no route; structural datum)
Claim (exact, one sentence): The exact optima have |S+S| ≈ 0.48–0.63·7^d (far from the uniform-random null)
  while |S·S| is random-like; and at |S|=7^{0.60d} every finite-field sum–product bound
  max(|S+S|,|S·S|) ≥ |S|^{1+ε} with ε<2/3 is vacuous, so the I5 dichotomy cannot constrain them.
Type: structural lemma / exact computation (negative import).
Assumption broken: A2/A9 — that only linear 2-point/conic conditions constrain S; I5 imports a genuinely
  nonlinear sum/product condition that no LP sees.
Nearest prior: additive energies E(I)/|I|³ = 0.47, 0.247, 0.2025, 0.1365, 0.0404 for d=2..6
  (c7_new_math/cycle23/coder/probe_fiber_mult_and_boolean_fourier_results.json, field gowers.E_I); sumset
  doubling K table (stage25_theta_c7/synth/CYCLE1_AUDIT_SYNTHESIS.md §3.1); Thm A6.4 (additive energy
  alone cannot cut the linear cone); NL-1 branch (stage25 CYCLE5_GRAND_SYNTHESIS §2.3; stage26 CYCLE17);
  EXTERNAL_FRONTIER_AUDIT §3 I5.
Why not sealed: |S+S| and |S·S| are non-conic, non-2-point statistics; archive_search finds no
  finite-field sum–product computation on the optima (only the audit lines and the stage25 K column).
Path to Θ(C₇): if a non-vacuous finite-field sum–product/dichotomy gave |S+S| or |S·S| small, BSG+PFR
  (NL-1) → subspace coset → edge-tolerant linear reduction → Θ_lin(C7)<ϑ (open) → Θ<ϑ; it hinges on
  Θ_lin anyway.
First test: compute |S+S|, |S·S|, E₊, E× for the d=2..5 witnesses in F_{7^d} (irreducible x²−3, x³−2,
  x⁴+x³+1, x⁵+4x+1) + 60 uniform random k-subsets each; success = non-random sumset or product set;
  kill = both random-like.
Calibration: W32.3 n/a (no spectral functional); G1 unaffected (no inequality asserted, C5 not over-killed);
  G27 n/a; G0-type null = uniform random k-subset: optimum is far from that flat ghost additively.
Result / evidence: see table §1.1; |S+S| z = −3.9/−13.8/−92.2/−595.9; |S·S| z = +0.7/+0.8/−0.2/−1.0;
  E₊ norm 2.42/2.48/4.54/6.25 vs null 1.61/1.51/1.37/1.24; E× norm 1.56/1.52/1.39/1.24 vs null
  1.94/1.66/1.44/1.25.
Verdict: [Numerical] optima sit in NL-1 (E₊ = k³·7^{−0.20d}); multiplicative branch empty; ε>2/3 needed
  ⇒ I5 refuted as a black-box route, only the structural datum is new.
```

### 1.1 Numbers (01_sumproduct_result.json, 08_summary.py → SUMMARY.json)

| d | k=α_d | 7^d | \|S+S\| | random mean±sd | z | \|S·S\| | z | E₊/k³ | η_d | E₊ norm (null) | E× norm (null) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 10 | 49 | 29 | 36.92±2.02 | −3.9 | 37 | +0.7 | 0.494 | 0.181 | 2.42 (1.61) | 1.56 (1.94) |
| 3 | 33 | 343 | 215 | 287.37±5.26 | −13.8 | 290 | +0.8 | 0.239 | 0.245 | 2.48 (1.51) | 1.52 (1.66) |
| 4 | 108 | 2401 | 1163 | 2216.97±11.43 | −92.2 | 2212 | −0.2 | 0.204 | 0.204 | 4.54 (1.37) | 1.39 (1.44) |
| 5 | 367 | 16807 | 8000 | 16528.23±14.31 | −595.9 | 16511 | −1.0 | 0.136 | 0.205 | 6.25 (1.24) | 1.24 (1.25) |

- **Vacuity arithmetic [Proved, elementary]:** log_N k = 0.592, 0.599, 0.602, 0.607 (<3/5!), so a bound
  `max ≥ c·|S|^{1+ε}` needs ε > 0.69, 0.67, 0.66, 0.65 (> 2/3) to exceed N=7^d and be non-vacuous. Standard
  finite-field sum–product exponents are far below 2/3; the number-field effective Erdős–Szemerédi
  statement does not literally apply. So I5 cannot bite without a new exponent >2/3.
- **h-fold saturation (04_extra_probes):** |3S| = 49, 343, 2392, 16790 and |S·S·S| = 48, 342, 2400, 16806
  (full group sizes 49, 343, 2401, 16807). Only the 2-fold sumset is depleted; 3-fold saturates.
- **Independence alone helps (02):** random greedy maximal independent sets (d=4, k≈81) have |S+S|≈1788
  (mean) vs 1163 at k=108 (random k=108 null 2217). Part of the anomaly is generic to independence; the
  optima are smaller still. Greedy d=3: k≈27, |S+S|≈225; d=2: k≈9, |S+S|≈30.
- **Hyperplane concentration (04b):** max over nonzero affine hyperplanes: 4/10, 12/33, 39/108, 126/367
  = 0.400, 0.364, 0.361, 0.343 (random 1/7≈0.143). Persistent ~1/3 concentration; no consequence derived.

## 2. Hypothesis card H22-018 — Stepanov–Bombieri multiplicity / rank increase

```
H22-018 Stepanov–Bombieri multiplicity / rank increase       State: refuted (as a finite-field import)
Claim (exact, one sentence): The ERH/Frobenius Stepanov–Bombieri pair built from the independence relation
  has multiplicity m=1 only, and there its bound is the trivial regularity bound |S| ≤ 7^d/2 = 3.5^d
  (weaker than Delsarte ϑ^d); its free-multiplicity step degenerates over F7 and the polynomial-
  multiplicity alternative is sealed by G33(a).
Type: structural lemma (negative import).
Assumption broken: the premise of I2 — that an auxiliary-object existence proof (injective map vs
  kernel map agreeing on S, with multiplicity) is neither a relaxation nor a degree bound and so can
  escape the Delsarte LP seal.
Nearest prior: ERH paper (OpenAI Dec 12, /tmp/extaudit_pdf/4.txt §1.2.2–2.2) — maps Φ(w⊗v)=wv^Q vs
  Ψ(w⊗v)=wv, r-th-power multiplicity, rank increase; G33(a) (any polynomial vanishing to Hasse order m
  on N(C7^d) has deg ≥ (p−3)md = 4md); G37/S43 CLP; Q-Ψ strength-blind; STATE_SYNTHESIS §3 family 2.
Why not sealed: audit I2 explicitly excluded it from the sealed degree-bound family; we test the
  concrete pair and its numbers.
Path to Θ(C₇): a Bombieri pair (Φ injective, ker Ψ≠0, ev_S∘Φ=ev_S∘Ψ) gives 0≠Φ(u) vanishing on S
  with multiplicity m and degree D; m|S|≤D; if D/m < ϑ^d then Θ<ϑ. (3 lines.)
First test: A = adjacency matrix of C7^{⊠d}; 1_S*1_A=0 on S ⇒ u∈C^S ⇒ Au vanishes on S. Φ: u↦Au is
  injective iff A invertible; dim image = k ⇒ k ≤ 7^d−k. Verify A invertible (min|λ|: 0.2470 (d=2),
  0.0761 (d=3); rank(A)=49,343), rows of A[:,S] on S all zero, rank(A[:,S])=k. Compare with ϑ^d.
Calibration: W32.3 n/a; G1: same argument on C5 gives 5^d/2 = 2.5^d ≥ √5^d (valid, no over-kill); G27 n/a
  (pair is built on the Cayley box C7^{⊠d}); G0: the bound holds for every S incl. the ghost (cannot
  separate, hence cannot beat ϑ).
Result: m=1 bound floor(7^d/2) = 24 (d=2), 171 (d=3); ϑ^d = 11.007, 36.517; α = 10, 33. So 3.5^d is
  strictly worse than Delsarte — no beat. Multiplicity m≥2: ERH gets it from an r-th power via Frobenius;
  on the F7 function algebra v↦v⁷=v is the identity (Fermat), so no nontrivial Frobenius exists. Ordinary
  powers scale degree and multiplicity together (ERH §2.2: 'trivial way ... leaves their quotient
  unchanged'). No non-Frobenius free-multiplicity object found; Hasse-multiplicity polynomials sealed
  by G33(a) (deg ≥ 4md).
Verdict: [Refuted] as a route; [Proved] the m=1 reduction to the trivial |S|≤7^d/2 rank bound.
```

**Numerical detail (06_bombieri_result.json):** d=2: k=10, rank(A[:,S])=10, max|A[:,S] on S|=0,
rank(A)=49, min|eigenvalue|=0.24698, bound floor(49/2)=24, ϑ²=11.00692. d=3: k=33, rank=33, max on S=0,
rank(A)=343, min|eigenvalue|=0.07606, bound 171, ϑ³=36.51728. The m=1 pair is exactly the elementary
regular-graph bound α≤|V|/2 (bipartite expansion of S vs V\S), given here in rank form.

## 3. Other first tests (H22-017 OA / sunflower; H22-022 Hadamard→OA; 980-code structure)

- **OA profile (07_oa_hadamard_result.json) [Numerical].** Exact orthogonal-array strength is 0 at every d
  (already 7∤k: k mod 7 = 3,5,3,3). chi²/cell (null ≈1 for a random k-subset): t=1: 0.171, 0.165, 0.016,
  0.066; t=2: 0.796, 0.609, 0.219, 0.095; t=3: 0.904, 0.778, 0.293 (d=2..5 where defined). The OA-like
  gap opens with d — a second statistic confirming P3 (Fourier low-weight collapse). No new lead.
- **Hadamard→OA (I8) [Proved, arithmetic].** The 12 new Hadamard orders are 668, 716, 892, 1132, 1244,
  1388, 1436, 1676, 1772, 1916, 1948, 1964; their residues mod 49 are 31,30,10,5,19,16,15,10,8,5,37,4
  — **none divisible by 49**. Any OA(N,m,7,2) needs 49|N, so no direct q=7 OA strength-2 comes from these
  orders. A Hadamard matrix only yields a 2-level OA(N,N,2,2); no Z7-lifting to an independent set in
  C7^d was found. (Rao m≤(N−1)/6 is not the obstruction.)
- **Sunflower / containers — not run.** The Nov-2026 sunflower-annihilator gates on C7^d were already
  probed and sealed (c7_frontier_v2/wave6: P1-W6.6, MS-W6-2; archive hits); no new non-sealed
  sunflower/container mechanism was found. Not redone.
- **980 optimal C7² codes (03, 05, 08) [Numerical].** Independently re-enumerated by a 7-row transfer
  (29 row masks): **980** solutions (matches PROBLEM_ANATOMY §2.2), 20 translation orbits (each 49),
  and **3 orbits under Aut(C7²)=D7≀S2 ⋉ Z7²** (8, 8, 4 translation orbits → 392, 392, 196 codes).
  Class 0: |S+S|=29, |S·S|=35, E₊=470 (392 codes); class 1: 31, 35, 454 (392); class 2: 29, 31, 494
  (196). Sumset distribution {29:588, 31:392}; E₊ distribution {454:392, 470:392, 494:196}.
  **Decomposability:** exactly classes 0 and 2 (588 codes, |S+S|=29) admit S=A+B with |A|,|B|≥2;
  class 1 does not. Example (class 2): A={(0,0),(1,2)}, |B|=6, S=B∪(B+(1,2)) (two translates of a
  6-set). This is a clean correlation but not yet a construction principle for d≥3.
  (Prior: additive energies for d=2..6 are in cycle23; our d=5 value 6,745,647 matches exactly,
  d=4 257,460 vs prior 255,140 and d=3 8,573 vs prior 8,893 are different witnesses of the same size.)
- **Cross-check vs prior:** our d=2 witness has |S+S|=29, E₊=494 (one of the three classes; prior
  cycle23 used the E₊=470 witness). W32.3 window cannot be placed (no spectral functional).

## 4. Calibration summary (W32.3 / G1 / G27 / G0)

| gate | status in this seat |
|---|---|
| W32.3 | **not applicable** — no multiplicative spectral functional produced; no (x,y,c) point. |
| G1 (C5) | no candidate inequality asserted. The only bound (H22-018) evaluates on C5 to 5^d/2=2.5^d ≥ √5^d: valid, no over-kill. |
| G27 | not applicable: the H22-018 pair is built on the Cayley box C7^{⊠d}; G27 is not of that form. |
| G0 | null model used = uniform random k-subset (G0-like flat ghost); the optimum sumset is far from it (z=−596 at d=5). H22-018's bound holds for the ghost too — hence cannot separate. |

## 5. Novelty vs prior (seat register)

1. |S+S| and |S·S| on the exact optima: **new** (archive: no prior product-set computation; prior only
   stage25 §3.1 doubling column and cycle23 additive energies).
2. Additive energies: **re-derived**, matches cycle23 (see above); d=5 identical 6,745,647.
3. 3-orbit Aut classification + decomposability of the 980 codes: **new** (PROBLEM_ANATOMY reports only
   the 20 translation orbits / chirality; no Aut-class or decomposition).
4. Bombieri m=1 reduction to |S|≤7^d/2: **new framing**, elementary.
5. OA chi² profile: re-derivation of P3 by a second statistic; Hadamard mod-49 check: one-line arithmetic.
6. Sum–product vacuity at |S|=N^{0.6}: elementary arithmetic observation.
7. **Refuted:** I5 as a black-box route (vacuous at critical density); I2 as an import (no free multiplicity).

## 6. Reopen conditions / next steps

- H22-016 reopens only if a finite-field sum–product/energy statement at density q^{0.6} with exponent
  >5/3 (or any theorem using B-free structure + |S+S|≤q^{0.9}) is proved. Current data give the
  sign/shape of the answer: additive side structured, multiplicative side pseudorandom.
- H22-018 reopens if a non-Frobenius 'free multiplicity' operator exists: ev_S∘Φ=ev_S∘Ψ, Φ injective,
  ker Ψ≠0, with an image-level degree/support bound D < mϑ^d. No candidate found.
- The 3 Aut classes of 980 C7² optima are a small calibration set for candidate constructions.
- No running jobs.

## 7. Files (seat dir; no commits)

| file | content |
|---|---|
| `sp_common.py` | F_{7^d} arithmetic (irreducibles d=2 x²−3, d=3 x³−2, d=4 x⁴+x³+1, d=5 x⁵+4x+1), witness loader |
| `01_sumproduct.py/.json` | I5 first test: |S+S|, |S·S|, energies, random null |
| `02_structure.py/.json` | multiplicity histograms, Fourier, affine span, greedy-independent baseline |
| `03_optima980.py/.json` | enumeration of 980 optimal C7² codes; translation orbits; invariants |
| `04_extra_probes.py/.json` | 3-fold sumsets/products; S+B coverage |
| `04b_hyperplane.py/.json` | max nonzero affine-hyperplane occupancy |
| `05_optima_class.py/.json` | 3 Aut classes, decomposability, invariants |
| `06_bombieri.py/.json` | I2 multiplicity-1 Bombieri pair |
| `07_oa_hadamard.py/.json` | OA strength; Hadamard mod-49 obstruction |
| `08_summary.py`, `SUMMARY.json` | consolidated headline numbers |

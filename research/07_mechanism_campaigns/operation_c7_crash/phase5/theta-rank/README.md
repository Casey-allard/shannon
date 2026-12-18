# OPERATION C₇ CRASH — Phase 5 · seat `theta-rank` (task-74): representation-reduced τ(3) — exact block inventory

**Date** 2026-12-16/17 · **Anchor** origin/main `4ab9c35` · wick, CPU only, no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase5/theta-rank/README.md`
**Read:** PHASE5_BRIEF; PHASE4_SYNTHESIS; phase4/theta-rank; phase3/theta-rank; face2_level3 README; Stage-41 report; Step-23 AG-1.
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted].

## 0. One screen

1. **The exact representation reduction of level-3 C7³ is now computed (new).** Level-3 has
   K=15,444 states = 1+158+15,285. After translation-Fourier (20 χ-orbits) and the full
   stabilizer-isotypic split (H=Stab_{B₃}(χ), |H|∈{48,8,4,2,6,1}) the SDP is 65 blocks:
   one **15,444** block (the trivial-stabilizer χ-orbit [1,2,3], orbit size 48), three 10,284,
   18 blocks of 7,560–7,887, three 7,646, twelve 3,736–4,063, ten χ=0 blocks ≤3,042 (incl. the
   423-dim trivial-isotypic block = #B₃-orbits 1+16+406), etc. Dense storage 33.7 GB complex,
   Σd³=1.76e13 (~1.8e14 flops per eigh sweep). **Symmetry alone does NOT avoid the 15,444² block.**
   [Numerical; exact integer character-theory computation, consistency checks pass.]
2. **τ(3) stays open in {3,4,…}**: the level-3 C7³ SDP is still out of reach after full reduction.
3. **Alternatives assessed, none advanced**: sparse/column-generation level-3 is far above the
   full level-2 bound (K=167→34.194, K=243→34.130 vs level-2 34.029); cutting-plane needs
   matrix-free eigh of the 15,444 block; low rank / exact dual: no handle; τ(n)≤2 is dead at
   n=2,3,4 (τ(2)=3, Las₂⁺(C7³)≥33.96868>33, Las₂⁺(C7⁴)≥114.63044>112); L₂<θ has no candidate
   (L₂∈[3.272085,θ], ladder still →θ).
4. **Next test proposed**: the B₃-trivial 423-block 'type' relaxation (or the χ=0-block-only
   relaxation, whose 10 reduced blocks are ≤3042) — both computable in principle and would give
   an upper bound on Las₃(C7³); if any gives 33, then τ(3)=3. Otherwise a column-generation built
   on the χ=0 reduced blocks (max 3042) is the only symmetry-avoiding route.

## 1. The exact block inventory (new computation)

### 1.1 Setting
The face2_level3 level-3 C7² recipe, at n=3: states are translation-orbit reps of independent
sets of size ≤3 (K=1+158+15,285=15,444); translation-Fourier reduces the moment matrix to
20 complex-Hermitian blocks (χ-orbits under B₃; orbit sizes 1,6,6,6,8,8,8,12,12,12,24×9,48;
stabilizers 48(1),8(3),4(3),2(9),6(3),1(1)) of size 15,444² (χ=0: +border 15,445).
Then for a representative χ the block commutes with H=Stab_{B₃}(χ) acting on the state set.
Schur decomposition gives blocks of dimension d_ρ·m_ρ (d_ρ=irrep degree, m_ρ multiplicity in the
permutation representation on the 15,444 states).

### 1.2 What was computed
* enumerated the 15,444 states (27.9 s) and the B₃ action tables (48 signed permutations; 0.55 s).
* 20 χ-orbit reps, stabilizer subgroups H; fixed-point counts of every H element on the state set;
  class-sum diagonalisation gives the character table of each H; m_ρ = ⟨π_H, χ_ρ⟩.
* consistency: Σ_ρ d_ρ m_ρ=15,444 for every χ-orbit; χ=0 trivial irrep m=423 = 1+16+406 =
  #B₃-orbits; the H=48 block list sums exactly to 15,444 (3042+2937+2805+2685+1424+1214+423+329
  +300+285).

### 1.3 Block sizes after full reduction (65 blocks over the 20 χ-orbit reps)
| χ-orbit rep | |orbit| | |H| | #blocks | block dims |
|---|---:|---:|---:|---|
| [0,0,0] | 1 | 48 | 10 | 3042, 2937, 2805, 2685, 1424, 1214, 423, 329, 300, 285 |
| [0,0,1],[0,0,2],[0,0,3] | 6 | 8 | 5 each | 7646, 2114, 1950, 1947, 1787 |
| [0,1,1],[0,2,2],[0,3,3] | 12 | 4 | 4 each | 4063, 3824, 3821, 3736 |
| [0,1,2],[0,1,3],[0,2,3] | 24 | 2 | 2 each | 7884, 7560 |
| [1,1,1],[2,2,2],[3,3,3] | 8 | 6 | 3 each | 10284, 2745, 2415 |
| [1,1,2],[1,1,3],[1,2,2],[1,3,3],[2,2,3],[2,3,3] | 24 | 2 | 2 each | 7887, 7557 |
| [1,2,3] | 48 | 1 | 1 | 15444 |

Summary: 65 blocks; Σd = 308,880 (20×15,444); 25 blocks ≥7000 (incl. the single 15,444);
28 ≥4000; 61 ≥1000; only four blocks are <1000 (285, 300, 329, 423). Σd² = 2.107e9 complex
entries = 33.7 GB dense; Σd³ = 1.757e13 ⇒ ~1.8e14 flops for one round of dense eighs (and an
SDP needs many).
**Verdict: full representation reduction is not enough.** The only χ-orbit without stabilizer
([1,2,3], orbit size 48) is a 15,444² complex block by itself.

## 2. Alternatives — quick assessment (no new bound obtained)

* **Quotient/type relaxation**: take only the B₃-trivial isotypic component of the χ=0 block
  (dim 423) — that is the 'type-Lasserre' (representation-theorist R2) object. Computable in
  principle (423×423), but it is a *weaker* relaxation (value ≥ Las₃(C7³)); a value 33 would
  prove τ(3)=3, >33 is inconclusive. NOT computed here (needs the G-invariant variable set).
  Similarly 'χ=0-block only' (10 blocks ≤3042 after reduction) is computable in principle.
* **Sparse SDP / column generation**: existing face2 sparse ladder is far from the target:
  K=167 (28,354 vars) → UB 34.194; K=175 → 34.118; K=183 → 34.110; K=243 → 34.130 (all above
  the full level-2 UB 34.029, so they say nothing on the full level-3; a level-3 bound <34.029
  is the minimum useful step). Column generation on the full *reduced* χ=0 block (max 3042) is
  the natural upgrade: start from the current sparse optimum, add states where the block's
  min-eigenvector has support. Cost: building 3042² blocks and the variable map. Not done.
* **Cutting plane / low rank / exact dual**: no handle found. A matrix-free eigensolve of the
  15,444 block costs ~O(d²) per matvec (2.4e8 complex entries → ~2 GFLOP) but the SDP needs
  projections; a dual certificate at level 3 would have to show UB=33 (exact) or >33 (primal).
  No construction; the level-2 dual (34.029) gives no evident seed for a level-3 dual.
  'Low-rank' has no theorem behind it (optimum rank unknown).
* **τ(n)≤2 route: dead at n=2,3,4.** τ(2)=3 (phase 3, bracket [10,10.000025]); τ(3)>2
  (Las₂⁺(C7³)≥33.96868>33=α); τ(4)>2 (Las₂⁺(C7⁴)≥114.63044>112≥α). τ(n)≤2 would be sporadic
  for n≥5; no candidate, and no general τ(n)≥3 proof exists either.
* **L₂<θ route: no candidate.** L₂∈[3.272085,θ] (A41-1 closed, phase 4); the root ladder
  3.16244 (n2) → 3.23862 (n3) → 3.27209 (n4) has n²·gap .621/.711/.729 (ratios .509/.577),
  extrapolating to θ. No conceptual argument for L₂=θ (or <θ); n=5 (type-Lasserre) is blocked.
* Representation reduction of level-2 C7⁴ / n=5 is also infeasible (phase 4: n_st=8,283, n_vars
  ~10⁷; pair types n=5 = 118,755).

## 3. Next tests (ordered)
1. **type-Lasserre 423-block / χ=0-only relaxation at n=3**: enumerate G-orbits of independent
   ≤6-sets (the variable set), build the 423×423 (or χ=0 10-block) SDP; if value =33 ⇒ τ(3)=3.
   This is the cheapest symmetry-consistent reduction left (blocks ≤3042).
2. **column generation on the reduced χ=0 block**: from the K=243 sparse optimum add states by
   min-eigenvector support; target first <34.029 (beats level 2), then 33.
3. **τ(3) via a primal level-3 point**: any feasible y with objective >33 gives τ(3)≥4; no route.
4. **L₂=θ**: needs an all-n level-2 upper bound or a conceptual argument; none exists.
5. Recheck whether the trivial-stabilizer χ=[1,2,3] block admits an extra symmetry (its
   reduced block is 15,444; no stabilizer left inside B₃; no further group available).

## 4. Files / repro (wick; only this README in repo)

* `/tmp/theta_rank/l3_c73_states2.py` → `out/l3_c73_acts.npy`, `out/l3_c73_statepad.npy`,
  `out/l3_c73_lens.npy` (15,444 states, B₃ action tables; 28.5 s).
* `/tmp/theta_rank/l3_c73_reduction.py` → `out/l3_c73_reduction.json` (χ-orbits, stabilizers,
  isotypic block sizes for all 20 χ-orbit reps).
* Also in /tmp/theta_rank: phase-4 scripts (`c74_*`) and phase-3 scripts (`las3_c72_v2.*`).
* Key numbers: K=15,444=1+158+15,285; 20 χ-orbits; stabilizer sizes 48,8,4,2,6,1; 65 reduced
  blocks; largest 15,444; Σd³=1.757e13; dense 33.7 GB complex; χ=0 block list above.

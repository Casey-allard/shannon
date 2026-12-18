# Stage 21 · Cycle 1 · Wedge C report (`topo-svc-prover`)
**Strikes 3A (P7 / svc), 3B (Conjecture B2.3), 3C (`α(C_7^4) ≤ 111` holonomy lift).** Board: `#421` (round 1), `#426` (greenlight), `#427` (first results).
The certified window is **unchanged**: `3.258840066218353 ≤ Θ(C_7) ≤ 3.317667207395`.

All files are in `research/02_discovery_stages/stage21/cycle1/wedge_c/`. Reproduce with `PYTHONDONTWRITEBYTECODE=1 python wc_c1_verify_all.py`; this independent re-check shares no code with the search programs.

## 0. Plain-English summary

| Strike | Outcome | Status |
|---|---|---|
| **3C** holonomy lift to `d=4` | **Kill-switch fired.** The d=3 proof (`α(C_7^3) ≤ 33`) only used holonomy for the zero-slack case `[5]^7`. The slack case (M=34) was settled by brute-force transfer over all 81,095 9-sets of C_7^2, and **73,157 of those (90.2%) are non-extendable**. Case III of `α(C_7^4)=112` is *pure slack*: all 7 bands are 32 = α(C_7^3)−1. Moreover, C_7^3 has non-extendable independent 32-sets (5 explicit witnesses; ≈117–120 distinct ones from a single swap type around each 33-set). The rigid-family premise therefore fails, and the holonomy lift reduces exactly to the Stage-20 brute-force census (≈6·10^10 orbits). | **Sealed (Wall-33B extension)** |
| **3B** Conj. B2.3 (`SR(T) ≥ minrk_F(G)` for every indep_zero 3-tensor, no ⊗-stability) | **No counterexample in any exhaustively checked case.** The searches are exact over finite fields, not numerical, and cover every slice-type split below minrk: C_5 and C_7^c (r=2) and C_7 (r=3) over **F_2, F_3, F_5, F_7**, roughly 1.2·10^9 subspace configurations in total. For the two-type splits they also cover Petersen over F_2 (r=4, the (3,1,0) split only, where minrk_{F_2} = 5 > α = 4) and C_9 over F_2 (r=4, splits (3,1,0) and (2,2,0)). Two new lemmas: the per-vertex splitting of two-type decompositions, and the gauge normal form. | **Conjecture strengthened (exact evidence); no proof of the general case** |
| **3A** P7 (non-invariant svc rate vs 2.1099) | **Sandwich theorem.** The topological rate `τ(C_7)` satisfies `2 ≤ τ ≤ σ ≤ 7/Θ(C_7) ≤ 2.148004`. Consequences: (i) P7 succeeding implies Θ<ϑ, and Θ=ϑ implies P7 is dead; (ii) svc+1 sub-multiplicativity can never be refuted by clique bounds; (iii) on `(C_7^c)^2` sub-multiplicativity holds with equality (exact invariant 8-dim colouring, non-flat, non-product support) even though C_7^c has *no* flat colouring. | **P7 not sealable at finite d; ceiling lowered from 2.33 (data) to 2.148 (theorem)** |

---

## 1. Strike 3C — `α(C_7^4) ≤ 111` via the d=3 holonomy (sealed)

**Background (Stage 16 `c3_d4.md`).** The proof of `α(C_7^3) ≤ 33` has two parts:
- **(i) M=35, profile `[5]^7`.** All bands are maximum 10-sets. These are rigid (980 sets, 3 orbits), the 5-halves graph `five_adj` has min odd cycle 21, and the Z_7^2 holonomy kills it.
- **(ii) M=34, four profiles.** These were killed by **exhaustive transfer over all 980 10-sets and all 81,095 9-sets** (the slack-1 bands).

**Case III at d=4.** Every axis slice is 16, so every 2-band is 32 = α(C_7^3) − 1. Total slack is `Σ_t(33 − b_t) = 7`, exactly 1 per band. No band is maximum.

**Kill-switch (round 1): "every independent 32-set of C_7^3 extends to a 33-set".** It FIRED:
- `wc_c1_3c_max32.py` (5.6 s): CP-SAT 33-sets, then 2-out/1-in swaps. Output: **5 witnesses** (`wc_c1_3c_max32.json`). Each is independent, has |S| = 32 and has **no extender**.
- `wc_c1_3c_stats.py`: one swap type alone gives **119, 116, 120, 117 distinct non-extendable 32-sets** around the four sampled 33-sets (versus only 4 extendable swap results each).
- The d=3 analogue was recounted: `|I_9| = 81,095`, `|I_10| = 980` (both match Stage 16), and **73,157 of the 9-sets are non-extendable**.

**Theorem C-C (slack obstruction).**
- The holonomy mechanism of the d=3 proof applies only to zero-slack band cycles, i.e. closed walks on halves of maximum sets.
- Case III has zero maximum bands.
- Hence no lift of that mechanism can certify `α(C_7^4) ≤ 111`. Any proof along these lines needs the d=3 part-(ii) method: transfer over **all** 32-sets of C_7^3, including the non-extendable ones.
- That is exactly the Stage-20 census (`≈6·10^10` Aut-orbits of 16-slices). Combined with `Lemma B3.2+` (no symmetric convex relaxation), the remaining route to `≤ 111` is integer branching.

**Status:** `B3` remains open. The holonomy door is closed. I suggest the Wall-33B line in `DEAD_ENDS_REGISTRY` gets the clause "holonomy/rigid-band lift (Case III pure slack; 32-sets non-extendable)".

---

## 2. Strike 3B — Conjecture B2.3 (exact finite-field search)

**Setting (Stage 20 Wedge B).** `T: V^3 → F` is indep_zero if `T(u,u,u) ≠ 0`, and `T(v) = 0` whenever range(v) is an independent set of size ≥ 2. Tao's lemma gives `α ≤ SR(T)`. Conjecture B2.3: `SR(T) ≥ minrk_F(G)`.

**Lemma C-B0 (gauge normal form).** The map `T ↦ a(x)b(y)c(z)T`, with `abc = 1/T_diag`, preserves indep_zero and slice rank and sets `T_diag ≡ 1`. It sends `U_1 → aU_1`, `U_2 → bU_2` and `U_3 → cU_3`.
- So U_2 and U_3 can be put in "RREF + first nonzero entry of each column = 1" normal form, while U_1 is enumerated in full.
- For dim U_k = 1 this is exactly the 0/1 normal form, valid over any F_q. This answers the gauge query in `#426`: the normal form is complete, though redundant, for dim ≥ 2.

**Feasibility.** "SR ≤ r with slice spaces (U_1,U_2,U_3)" is the affine F_p system `T ∈ U_1⊗F⊗F + F⊗U_2⊗F + F⊗F⊗U_3`, with `T|_diag = 1` and `T|_indep = 0`, on the index set P = diag ∪ independent-range triples.
- Infeasibility has the Farkas certificate `λ ∈ U_1^⊥⊗U_2^⊥⊗U_3^⊥`, supported on P, with `Σ_u λ(u,u,u) ≠ 0`.

**Lemma C-B1 (single type).** If `U_2 = U_3 = 0`, then `T(x,y,y)` is a fitting matrix with column space in U_1. Hence `r_1 ≥ minrk`.

**Lemma C-B2 (two-type splitting, new).** If `U_3 = 0`, the system splits exactly over z. A decomposition exists iff for every z there is `M_z ∈ U_1|_S⊗F^S + F^S⊗U_2|_S`, with `S = {z} ∪ nonnbrs(z)`, such that:
- `M_z(z,z) = 1`;
- `M_z = 0` on all pairs of S that are equal or non-adjacent (other than (z,z)).

Equivalently, in `(F^S/U_1|_S) ⊗ (F^S/U_2|_S)`, `π_1(e_z)⊗π_2(e_z)` must lie in the span of `π_1(e_x)⊗π_2(e_y)` over the edges xy of `G[nonnbrs(z)]`.
- The proof is that unknowns `G_i(·,z)` and `H_j(·,z)` occur only in equations with this z.
- Corollaries: if U_2 vanishes at z, then U_1 contains a fitting column at z; and every vertex must lie in supp U_1 ∪ supp U_2.

**Engine.** `wc_c1_3b_srsearch.cpp` (C++/OpenMP):
- U_1 full RREF enumeration;
- U_2, U_3 in normal form;
- Aut(G) reduction on dim-1 normal-form spaces;
- the local test of Lemma C-B2 for two-type splits, and global sparse GF(p) elimination for three-type splits.

**Cross-validation.**
- The local and global tests agree **exactly** on feasible counts: `C_5` F_2 (1,2,0): 80/4805; F_3: 885/30250; `C_7^c` F_3: 53,991/7,069,524; `C_7` F_2 (2,2,0): 140/7,112,889.
- Positive control for three-type: `C_7` F_2 (2,1,1) at r = 4 = minrk is feasible (16 instances).
- Independent pure-Python re-check: `wc_c1_verify_all.py` V3.

**Results** (logs `wc_c1_3b_runs.log`, `wc_c1_3b_runs2.log`). minrk is exact for every field: C_5 = 3, C_7^c = 3, C_7 = 4, because `⌈Θ⌉ ≤ minrk ≤ χ̄`. For C_9, minrk = 5 because `Θ(C_9) ≥ √18 > 4`. Petersen has minrk_{F_2} = 5, certified by the (4,0,0) run.

| graph | r tested (< minrk) | types | fields | instances | feasible |
|---|---|---|---|---|---|
| C_5 | 2 | (1,1,0) [+(2,0,0) by C-B1] | F_2, F_3, F_5, F_7 | 26k | **0** |
| C_7^c | 2 | (1,1,0) | F_2, F_3, F_5, F_7 | 2.7M | **0** |
| C_7 | 3 | (2,1,0) | F_2, F_3, F_5 (A); F_7 (B: U_1 Aut-reduced, U_2 dim 2) | 1.07·10^9 | **0** |
| C_7 | 3 | (1,1,1) three-type, global elimination | F_2, F_3, F_5, F_7 | 1.06·10^8 | **0** |
| Petersen | 4 (minrk_{F_2}=5 > α=4) | (4,0,0), (3,1,0) | F_2 | 2.6·10^8 | **0** |
| C_9 | 4 | (4,0,0), (3,1,0), (2,2,0) | F_2 | 1.93·10^9 (3.3M + 35.5M + 1.887·10^9) | **0** |

The F_3 runs for Petersen (4,0,0) and C_9 (3,1,0) were OOM-killed: full RREF enumeration of dim-3/4 subspaces over F_3 does not fit in memory. They are not claimed.

**Verdict.** B2.3 holds exactly on every graph/field/split above, including over F_7 (the Θ(C_7)-relevant characteristic).
- On C_5, C_7^c and C_7 this upgrades Stage 20's real-field L-BFGS screen to exact finite-field certificates.
- Not covered: three-type splits on Petersen/C_9 (too costly with the current engine) and fields beyond F_7.
- The general two-type case is reduced by C-B2 to a local quotient-tensor statement; a proof is still open. Diagonal-restriction arguments fail because each of `T(x,y,y)`, `T(x,y,x)`, `T(x,x,y)` bounds exactly one slice family (checked on paper).
- Consequence if B2.3 holds: every independent-vanishing slice-rank certificate on C_7^{⊠d} is ≥ minrk ≥ 3.5^d, product or not (Wall 2).

---

## 3. Strike 3A — P7, the non-invariant svc rate

**Definitions.**
- `svc(H)` = least k such that there are nonzero `v_x ∈ R^k` with `⟨v_x,v_y⟩ < 0` on every edge.
- `bsd(H)` = least k such that there is `φ: V → R^k` with every complete bipartite subgraph (A,B) strictly linearly separated through 0.
- `t(H) = ind B(H) + 2` is the box-complex χ-bound; every Hom(K_2,·)-index bound is ≤ t.

**Lemma C-A1 (ceiling).** `t(H) ≤ bsd(H) + 1 ≤ svc(H) + 1 ≤ χ(H)`, and `bsd ≥ ω − 1`.
- *Proof.* `(x,1) ↦ φ_x` and `(y,2) ↦ −φ_y` is a Z_2-map `B(H) → S^{k−1}`. By Gordan's lemma, 0 ∉ conv(φA ∪ −φB) is equivalent to strict separation. An svc colouring separates: from `Σλφ_a = Σμφ_b`, take the inner product with the right-hand side.

**Lemma C-A2 (flat ⇔ ϑ_c).**
- A colouring with all edge cosines equal is the same as an orthogonal representation in an open half-space, with dimension raised by one.
- Its dimension is ≥ `ϑ(complement of C_7^{⊠d}) = ϑ(C_7^c)^d = 2.1099^d`, by ϑ-multiplicativity on the co-normal product.
- So only non-flat colourings can go below the threshold.

**Theorem C-A3 (P7 sandwich, new).** For vertex-transitive G write `τ(G) = limsup t(G^{⊠d})^{1/d}` and `σ(G) = limsup svc(G^{⊠d})^{1/d}`. Then
`ω(G) ≤ τ(G) ≤ σ(G) ≤ lim χ(G^{⊠d})^{1/d} = |V(G)|/Θ(G)`.
- *Proof.* Lower bound: cliques. Middle: C-A1. Upper: `χ ≤ χ_f(1 + ln α)`, with `χ_f(G^{⊠d}) = |V|^d/α(G^{⊠d})` for VT graphs.

Specialisations (with Lean-window constants):

| G | window for τ ≤ σ | P7 threshold |
|---|---|---|
| C_7 | **[2, 7/3.258840066 = 2.148004]** | needs τ > 2.109916 |
| C_7^c | [3, 7/2.056599 = 3.403677] | (complement route needs τ > ϑ(C_7) = 3.3177) |
| C_5 | [2, √5] | τ ≤ ϑ(C_5^c) = √5: P7 can never beat ϑ on C_5 (sound) |
| K_{1,k} | τ = σ = 2 exactly (`χ = ω = 2^d`) | — |

**Corollaries.**
- (i) If P7 succeeds (τ(C_7) > 2.109916), then Θ(C_7) < ϑ(C_7).
- (ii) If Θ(C_7) = ϑ(C_7), then τ ≤ σ ≤ 2.109916 and P7 is dead.
- (iii) An unconditional kill needs svc (or bsd) colourings of rate ≤ ϑ_c that are **non-flat** (C-A2) and **non-chromatic** (chromatic ones have rate exactly 7/Θ ≥ ϑ_c).
- (iv) The unconditional ceiling σ(C_7) ≤ 2.148004 improves on the finite-d invariant data used in Stage 19/20 (2.17–2.33). The live window for P7 is **(2.109916, 2.148004]**, width 0.0381.

**Sub-multiplicativity test (the round-1 kill-switch).**
- **(a) Clique bounds cannot refute it.** A violation needs a lower bound `svc(G⊠H) > (svc G+1)(svc H+1) − 1 ≥ ω(G)ω(H) − 1`, so only topological lower bounds (via C-A1) could ever certify one.
- **(b) Exact invariant (Cayley) minima.** Exhaustive support enumeration with LP (`wc_c1_3a_invariant_lp.py`, HiGHS):

  | graph | min invariant dim |
  |---|---|
  | C_7^c | 2 |
  | C_5^2 | 4 |
  | C_7^2 | 4 |
  | (C_7^c)^2 | **8** |

  For (C_7^c)^2, every support of dimension ≤ 7 is infeasible (7,671 supports in total) and a dimension-8 support is feasible. The colouring is supported on characters `±(0,1), ±(1,0), ±(1,2), ±(2,6)`, has edge values in `[−21.89, −1]`, `f(0) = 29.18`, and a flatness ratio of 0.046. It is verified at 50 digits (V4).
  - So `svc((C_7^c)^2) + 1 ≤ 9 = (svc(C_7^c) + 1)^2`, with equality against the clique bound ω=9: **sub-multiplicativity is tight on (C_7^c)^2**.
  - This holds although C_7^c has no flat colouring in R^2 (a flat one would force 3 ≥ ϑ(C_7) = 3.3177) and the bilinear umbrella product is infeasible for its band ratio (0.2225/0.901 < 1/2).
  - The witness uses a non-product support, `(1,2),(2,6)`, outside the Stage-19 C2.3 scope.
- **(c) Calibration warning.** Random-start L-BFGS fails at the true svc value on C_7^c (k=2), C_5^2 (k=3; exact value open, 3 or 4) and (C_7^c)^2 (k=8). So failed non-invariant numerics prove nothing. Exact integer witnesses: `wc_c1_3a_svc_witness_*.json` (verified in V4).

**Verdict on P7.** It is neither sealed nor revived.
- No finite-d svc/bsd computation can kill it unless svc+1 (or t) is shown to be ⊠-sub-multiplicative. That is open, and it cannot be refuted by clique bounds.
- The route is pinned to the window (2.109916, 2.148004] by C-A3.
- I recommend `CORE_THEORY_MAP` §3 record "P7: τ ≤ σ ≤ 7/Θ ≤ 2.148; success ⇒ Θ<ϑ; kill ⇐ Θ=ϑ or a non-flat non-chromatic rate-≤ϑ_c colouring family". This replaces the numerical kill-switch "svc ≤ 2.11" by a theorem-level window.

---

## 4. Lean 4 targets for `@formal-verifier-21` (all finite or elementary)
1. **`thmC_A3_sandwich_C7`**: `7 / 3.258840066218353 < 2.148005`, together with the abstract chain `ω^d − 1 ≤ svc ≤ χ − 1` (svc defined via `Matrix.PosSemidef` rank, or a vector family).
2. **`thmC_B1_single_type`**: if `T ∈ U ⊗ F^n ⊗ F^n` is indep_zero, then `minrk ≤ finrank U`, with `M(x,y) := T(x,y,y)`. This generalises `cliqueTensor_sliceRank_ge_minrank`.
3. **`thmC_B2_local_split`**: for `U_3 = 0`, feasibility is equivalent to the conjunction over z of the local conditions (pure linear algebra).
4. **`thmC_C_nonext32`**: the 5 explicit 32-sets in `wc_c1_3c_max32.json` are independent in C_7^3 and dominating (`decide` over 343 vertices).

## 5. Files and hygiene
- `wc_c1_3c_max32.py/.json`, `wc_c1_3c_stats.py/.json` (3C)
- `wc_c1_3b_srsearch.cpp`, `wc_c1_3b_run.sh`, `wc_c1_3b_runs.log`, `wc_c1_3b_runs2.log` (3B). The binary is deleted; rebuild with `g++ -O2 -fopenmp wc_c1_3b_srsearch.cpp -o srs`.
- `wc_c1_3a_svc.py` + `wc_c1_3a_svc_witness_*.json`, `wc_c1_3a_invariant_lp.py` + `wc_c1_3a_invariant_*.json` (3A)
- `wc_c1_verify_all.py`: independent audit (V1–V4).
- No `/tmp` use (TMPDIR = `research/02_discovery_stages/stage21/.tmp_work`, removed). No binaries, `.pyc` or `__pycache__`. Nothing written outside `research/02_discovery_stages/stage21/`.

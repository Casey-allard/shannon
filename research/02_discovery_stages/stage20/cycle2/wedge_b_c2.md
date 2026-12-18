# Wedge B — Stage 20 Cycle 2 (`@alg-tensor-inventor`)

CPU only. Probes in `research/02_discovery_stages/stage20/probes/wb_c2_*.py`, `wb_b3_*.py`, `wb_b2_*.py` (+ `.log`), witness in
`engines/witness_wb_c2_c7c_d4_M17.json`. Window `3.258840066218353 ≤ Θ(C_7) ≤ 3.317667207395` unchanged.

## 1. B3 (`α(C_7^4) ≤ 111`) — closed for Stage 20 as a quantified obstruction (coordinator option (b), #394)

| probe | result |
|---|---|
| Split sampler, orbit 0 (`wb_c2_split_sampler.py`) | **83.0%** of all `2^33` splits `S_0 ⊔ S_1 = R` pass both the size window `[13,20]` and the `D_max = 7` inner-axis window filter `Σ_u max(0, 3 − min(a_u,b_u)) ≤ 7` (derived from `α(P_6 ⊠ K_2 ⊠ C_7^2) = 30`). All 300/300 tested also pass the residual test `α(C_7^3 − N[S]) ≥ 13`. That is **≈ 7.1·10^9 splits per orbit**, × 1,016 orbits. |
| Anchored CP-SAT, orbit 0 (C1) | UNKNOWN at 600 s with 8 workers. Throughput gate was 2 min/orbit. |
| Projected integer IP `T: Z_7^3 → {0..3}` (2³-boxes ≤ 3, 2×2×7 ≤ 10, 2×7×7 ≤ 33) | integer optimum **115** (OPTIMAL, 0.5 s). The projection cannot see 114. |
| Profile census at `N = 112` | 133 profiles: 129 have ≥ 2 `33`-bands (pair-anchoring in the style of `n113_solver` applies); max-consecutive-33 histogram `{0:1, 1:31, 2:57, 3:28, 4:12, 5:3, 6:1}`. |
| Residue `R4` (every axis profile ∈ {`[16]^7`, `(15,16,16,16,17,15,17)`, `(15,16,16,16,16,16,17)`, `(15,16,17,15,17,15,17)`}, 43 dihedral images per axis, table-constrained on all 4 axes; contains Case III) | CP-SAT UNKNOWN at 1800 s with 12 workers. |
| Wedge A (#396) | Case-III census ≈ 6·10^10 `Aut`-orbits of 16-slices. `F_1` LP certificates < 112 on the six 108-seed slices. B3.2 extends to every `Z_7^4`-invariant convex relaxation (uniform point ∈ TH, since 112 < ϑ^4). |

**Obstruction statement.** Every proof of `α(C_7^4) ≤ 111` needs integer branching on near-complete 3-D
slices (B3.2+). The `33`-band anchor carries no LP information (B3.1), and at `D_max = 7` the band-window
filters prune ≈ 17% of splits. The remaining route is a pair-anchored `n113_solver` port (129/133 profiles), at
an estimated 10–100× the 2,000 s `N = 113` run, plus the `R4` residue. Deferred beyond Stage 20.

## 2. B-New1 — Conjecture B2.3 (`SR(T) ≥ minrk(G)` for every indep_zero 3-tensor)

**Status: open. Strong numerical support, no counterexample. Partial proof: the ⊗-stable class (Thm B2.1, Cycle 1, Lean `thmB2_1_*`).**

*Numerical screen* (`wb_b2_minsr.py`, `wb_b2_minrk.py`, `wb_b2_conj_screen.py`; real field; "found" means the smallest
`r` with residual < 1e-5 and bounded parameters):

| graph | α | minrk_R | min SR(indep_zero) |
|---|---|---|---|
| C_5, C_7, C_7^c | 2, 3, 2 | 3, 4, 3 | 3, 4, 3 |
| C_9, C_11 | 4, 5 | 5, 6 | 5, 6 |
| C_5^2 | 5 | 8 | 8 |
| C_7^2 | 10 | 15 (r=14 leaves 1 diagonal) | ≥ 14 (r=13: 1.74, r=14: 1.42, r=15: 0.098) |
| C_5 ⊔ C_5, C_5 ∨ C_5 | 4, 2 | 6, 3 | 6, 3 |
| Petersen, Kneser K(7,2) | 4, 6 | 5, 7 | 5, 7 |
| 32 random G(7,.5), G(8,.4), G(8,.6) | — | = SR in 32/32 (3 graphs with minrk > α) | = minrk |

**SR = minrk in all 42 graphs where both values were pinned. On C_7^2, SR ≥ 14 against minrk_R = 15, which is consistent.** 14 of the 43 graphs have minrk > α, so the agreement is not just both equalling α.

*Why the B2.1 proof does not extend.* For general indep_zero `T`, a contraction `N(y,z) = Σ_x w_x T(x,y,z)`
fails to be fitting exactly on pairs `y ≁ z` that have some `x ∈ N(y) ∪ N(z)` with `T(x,y,z) ≠ 0`. The diagonal
restrictions `T(x,y,y)`, `T(y,x,y)`, `T(y,y,x)` are all fitting, but each one makes two of the three slice
families full-rank (`c(y)D(x,y) = D·diag(c)`). Twisted embeddings `e_y ↦ e_y ⊗ g_y` with `g_y ⊥ U_3` give rank
`≤ r_1 + Σ_k rk(D_k G)`, which is not `≤ r` in general. Any proof needs a slice-rank lower-bound technique beyond
diagonal restriction and Tao's contraction; Sawin–Tao antichain bounds do not apply, because the support of
`T` is uncontrolled.

*Consequence if true:* every independent-vanishing slice-rank certificate on `C_7^{⊠d}`, product or not, is
`≥ minrk ≥ 3.5^d`, which would close the family completely. Recommended as a Stage-21 open lemma. It is not
load-bearing for the Θ window.

## 3. B-New2 — exact small-power ceilings for `C_7^c`

Exact CP-SAT (`wb_c2_alpha_exact.py`: clique formulation, `x_0 = 1`, plus clique-product × residual cuts with
exactly known residual α):

| graph | lower | upper | status |
|---|---|---|---|
| `(C_7^c)^2` | 4 | 4 | **exact** (OPTIMAL) |
| `(C_7^c)^3` | 8 | 8 | **exact** (OPTIMAL, 0.6 s) |
| `C_5 ⊠ C_7^c` | 4 | 4 | **exact** |
| `C_5 ⊠ (C_7^c)^2` | 9 | 9 | **exact** (OPTIMAL, 0.3 s) |
| `(C_7^c)^4` | **17** (new witness `engines/witness_wb_c2_c7c_d4_M17.json`, audited #408) | 18 = ⌊7·8/3⌋ (triangle slicing) | `≥ 18` UNKNOWN at 3600 s with 1,694 cuts |
| `C_5 ⊠ (C_7^c)^3` | 19 (Wedge C) | **20** = ⌊5·8/2⌋ | `≥ 20` UNKNOWN (plain run: 1800 s; cut run stopped at 18 min). Exact criterion: 20 ⇔ the 4-half graph of maximum 8-ISs of `(C_7^c)^3` has a 5-cycle (triangles are impossible, since they would give a 12-IS). The Python enumerator was too slow and needs a C++ pass. |
| `C_5 ⊠ (C_7^c)^4` | 40 (Wedge C, twice) | 42 if α_4 = 17, 45 if α_4 = 18 | 41/42 not excluded; Wedge C GPU (seeded with M17) and Wedge D LNS both plateau at 40 |
| `(C_7^c)^5` | 35 | ⌊7·α_4/3⌋ ∈ {39, 42} | **35 vs 36 is not decidable with current tools.** Even α_4 = 17 only gives ≤ 39. |

Upper bounds use fractional clique covers by product cliques, `α(K ⊠ H) ≤ χ̄_f(K) α(H)`, with
`χ̄_f(C_7^c) = 7/3` (7 triangles `{i,i+2,i+4}`, each vertex in 3) and `χ̄_f(C_5) = 5/2`.
The `≤ 20` and `≤ 18` bounds are short Lean targets (finite double counting over translates).

## 4. Red-team of Wedge A post-Wall-33 candidates (#397 → #399, accepted in #400)
- P2 (ring minrank): the kill stands once a unit diagonal is required (nonzero is not enough: `diag(2,2)` over
  `Z/4` has McCoy rank 0). Any commutative ring reduces mod a maximal ideal. Division rings embed in `M_t(K)`
  and give Bukh–Cox block-fitting matrices. Free skew fields are handled by Derksen–Makam blow-ups. All are
  `≥ H_f ≥ 3.5^d`.
- P3 (entanglement-sound ranks): **demoted, not killed.** Soundness for `Θ*` only gives `f ≥ Θ* ≤ ϑ`. A value
  below ϑ would prove the harder `Θ*(C_7) < ϑ(C_7)`. Named members (`ξ_f`, quantum chromatic/orthogonal ranks)
  are killed individually.

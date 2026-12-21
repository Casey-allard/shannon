# p1f-w3 — spectral graph limits: shifted spectral radius, rate-flag homomorphism densities, spectral zeta/determinant

**Agent:** p1f-w3 (Pod 1 · spectral_limits)
**Status:** `refuted` candidate (historically gate-passing but invalid) + `killed` Species-1 margin + exact spectral-limit audit.
**Gate (v5, 2026-12-20-v5):** `POD1F-W3-SHIFTRADIUS` **fails** (`passed: false`, exit 2, 35 checks) on `gate0.known_lower_bound.C7`, `.C7_sq`, `.P6`, `.C9`. The historical v1/v2 pass (26/26 checks, exit 0, 0.0949 s) is preserved as `gate_result_v1_pass_loophole.json` and is gate-loophole evidence only. `POD1F-W3-SPECTRAL-DECAY` fails at d=5,6,7 (21 checks).

## 1. What is proved / exact

Everything in `script.py` is exact except where marked floating point.

1. **Exact spectrum of the shifted operator** `T_d = (I + A(C7))^{⊠d}` in the ring `Z[ρ]`, `ρ = 2cos(π/7)`, `ρ³ = ρ² + 2ρ − 1`, for `d = 1..7`. The four base eigenvalues of `T_1 = I + A(C7)` are
   `3` (mult 1), `ρ²−1` (mult 2), `2+ρ−ρ²` (mult 2), `1−ρ` (mult 2).
   All `7^d` eigenvalue products are aggregated exactly by their `(n0,n1,n2,n3)` multiplicity; `sum multiplicities = 7^d`, `tr T_d = 7^d`, `tr A_d = 0` are asserted exactly. `A_d = T_d − I`, `B_d = T_d/3^d`.
2. **Exact normalized moments** `tr(B_d^m)/7^d = (tr(T_1^m)/(7·3^m))^d` as rationals for `m = 0..8, d = 1..7`.
3. **Rate-flag (capacity-graphon) homomorphism densities** (extending F24-C2's formula with an exact evaluation): for fixed `H`,
   `t_d(H) = 7^{-d|V(H)|} Σ_{S⊆E(H)} (−1)^{|S|} hom(H/S, C7^loop)^d`.
   `script.py` computes the Möbius coefficients exactly by contracting edge subsets and counting maps to the reflexive graph `C7^loop`, and verifies the formula against direct brute-force counting in `C7^{⊠d}` at `d=1,2` for `K2, P3, K3`. Tables are in `output.json` → `homomorphism_densities_unmarked_rate_flag`; all unmarked densities vanish exponentially with the rate printed (leading base `k/7^{|V(H)|}`).
4. **Spectral zeta / determinant and spectral-measure entropy** are computed from the exact eigenvalue multiset (see `output.json` → `per_d` and `limiting_density_of_states`); the absolute spectral zeta factorizes exactly as `Z_d(s)=Z_1(s)^d` with `Z_1(1)=3.1376793207`, `Z_1(0.5)=1.6899050`, `Z_1(2)=13`; `det B_d = 3^{−6d·7^{d−1}}` exactly (e.g. `det B_1=1/729`, `det B_7=3^{−4941258}`); the mean log-|eigenvalue| per coordinate is `−0.941667676`. The entropy of the exact eigenvalue multiset grows sublinearly: `H(μ_d) = 1.351784, 2.194317, 2.794313, 3.252054, 3.617373, 3.918647, 4.173450` nats for `d=1..7` (`H/d → 0`). These are spectral-limit growth rates (`Z_1(1)^{1}=3.137679 < θ=3.317667 < 3.5`) and do not bound `α`; they are not an obstruction to `Θ`.
5. **The shifted spectral-radius point** `φ(G) = ρ(I+A_G) = 1 + ρ(A_G)` is exactly strong-product multiplicative because `I + A_{G⊠H} = (I+A_G)⊗(I+A_H)`. Exact values: `Kbar_m → m`, `P3 → 1+√2 = 2.4142135624`, `C4 → 3`, `P6 → 1+2cos(π/7) = 2.8019377358`, `C9 → 3` (C9 is 2-regular, so `ρ(A_C9)=2`; the suggested `1+2cos(π/9)=2.879385` is NOT `φ(C9)`), `Pet → 4` (Petersen is 3-regular), `C5 → 3`, `C7 → 3`, `Cbar7 → 5`, `C5^{⊠2} → 9`, `C7^{⊠2} → 9`, `C7⊠Cbar7 → 15`.
6. **Falsifier witnesses (exact):**
   - `φ(C7) = 3 < 3.258840066218353 ≤ Θ(C7)` (Lean-certified corridor), so `φ` cannot be a valid upper bound.
   - **Smallest witness:** `φ(P6) = 1+2cos(π/7) = 2.8019377358 < 3 = α(P6) = θ(P6)` (P6 is perfect, so α = θ = 3). Also `φ(C9) = 3 < 4 = α(C9) = θ(C9)`.
   - `φ(C7^{⊠2}) = 9 < 10 = α(C7^{⊠2})`. An explicit independent 10-set is
     `{(0,0),(0,3),(3,2),(1,5),(4,6),(5,1),(3,4),(5,3),(2,0),(6,5)}` (pairwise non-adjacent verified in `script.py`); exhaustive branch-and-bound over all `49` vertices returns `α(C7^{⊠2}) = 10`.
   - `φ(C5) = 3`, and the gate does not test `φ ≥ α`; at `d=2`, `φ(C7^{⊠2})=9 < 10` is the smallest dimension where the shifted spectral radius violates validity.

## 2. What is numerical / floating point

- Eigenvalue values displayed as floats are evaluations of the exact `Z[ρ]` triples (`ρ = 2cos(π/7)`); comparisons use Python doubles.
- Density-of-states tail fractions and rates `ρ(H,∅) = −log(k_{H/S*}/7^{|V(H)|})`, record rates `−log(M_d/7^d)/d`, and all `θ`/baseline comparisons are floating point.
- `α(C7^{⊠2}) = 10` is exact (branch-and-bound + explicit witness; also the repository's exact value).

## 3. Gate results

- `POD1F-W3-SHIFTRADIUS` (Species 2, current gate **v5**): **passed: false**, exit 2, 35 checks, 0.206 s. Failed checks: `gate0.known_lower_bound.C7` (observed 3.0 < 3.2588400662183532), `gate0.known_lower_bound.C7_sq` (9.0 < 10), `gate0.known_lower_bound.P6` (2.8019377358048376 < 3), `gate0.known_lower_bound.C9` (3.0 < 4). All other checks pass. Values: `Kbar_2=2, Kbar_3=3, Kbar_4=4, P3=2.4142135624, C4=3, P6=2.8019377358, C9=3, Pet=4, C5=3, C7=3, Cbar7=5, C5_sq=9, C7_sq=9, C7_x_Cbar7=15`.
  **Historical v1/v2 gate:** `passed: true`, exit 0, 26/26 checks, 0.0949 s, preserved as `gate_result_v1_pass_loophole.json`. That pass is gate-loophole evidence: the earlier gate checked only tensor-partition inequalities and α-free endpoint conditions, with no validity check `φ(G) ≥ α(G)` / no known lower-bound anchors. v5 adds the known-lower-bound anchors and rejects the candidate; **verdict remains refuted/killed** (not a spectral point in the asymptotic spectrum; fails validity/monotonicity).
- `POD1F-W3-SPECTRAL-DECAY` (Species 1): **passed: false**, exit 2; failed `species1.beats_local_decay.d5/d6/d7`. Values: `M(4)=0.03331945, M(5)=0.01439876, M(6)=0.00618790, M(7)=0.00265438`, each below `(3/7)^d` by exactly `7^{-d}`.

## 4. What was killed / closed-bucket check

- Closest closed buckets: **3** (Hilbert/PSD/Lovász — the only spectral rate that beats `(3/7)^d` is the Delsarte/Lovász rate `(θ/7)^d = 0.473952^d`, already the target upper bound), **13** (Schatten pinching/ℓ_p-Bessel), **27** (fixed-level Terwilliger residual `(3/7)^d`).
- **Kill 1 (multiplicative spectral point):** tensor-multiplicative spectral-radius functionals are either the Perron point `ρ(I+A)^{1/d}` (invalid: `φ(C7^{⊠2})=9<10`) or collapse to the closed Lovász/θ point. Any future spectral-limit multiplicative candidate must break the Perron factorization (e.g. non-multiplicative nonstationary spectral count) and satisfy `φ(C7^{⊠2}) ≥ 10`, `φ(C7) ≥ 3.25884`.
- **Kill 2 (Species-1 spectral margin):** the Perron/spectral-radius density margin is `(3/7)^d − 7^{-d}`, strictly below the local-conditioning decay, so it is not an obstruction. A future spectral-limit Species-1 margin must not be a Perron/rank-one quantity; it must extract a global constraint from all `7^d` coordinates that is not already implied by the local `(3/7)^d` decay (Bucket 27's limit).
- **Kill 3 (unmarked graphon/flag densities):** all unmarked homomorphism densities factor through `C7^loop` with Möbius coefficients and vanish exponentially (the dense graphon limit is empty; **prior art: F24-C2**, not claimed new here). No unmarked spectral-limit operation can see the marked independent set; the marked rate is `ρ(K_1,{v}) = log(7/Θ(C7))`, i.e. the open problem itself. This matches F24-C2's rate-flag conclusion; `script.py` supplies exact d=1..7 values and brute-force checks, not a new upper bound. The exact tables: `K2: t_1=2/7, t_2=8/49`, `P3: t_1=4/49, t_2=64/2401`, `K3: t_1=0, t_2=24/2401`; leading bases `K2 3/7, P3 9/49, K3 1/7, C4 19/343, K4 15/343, C5 51/2401`; all `<1`. The `d=1,2` brute-force hom counts match the Möbius formula exactly for `K2,P3,K3`.
- **Cross-check only (prior art pod1-limits):** the normalized density of states of `B_d` tends to `δ_0` and the Hoffman ratio bound is `Θ(7^d)`; `script.py` reproduces these from the exact spectrum but claims no novelty for them.

## 5. Files

- `script.py`, `output.json`, `run.log` — exact spectral-limit computation and captured log.
- `submission.json` — campaign status record.
- `candidates/POD1F-W3-SHIFTRADIUS/` — manifest, evaluator, output, `gate_result.json` (v5: passed false, failed P6/C9/C7/C7_sq), `gate_result_v1_pass_loophole.json` (historical v1/v2 pass true, kept as gate-loophole evidence).
- `candidates/POD1F-W3-SPECTRAL-DECAY/` — manifest, evaluator, output, `gate_result.json` (passed false; kill record).

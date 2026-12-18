# Step 20 — Cross-pollinating theorist session on Θ(C₇): shared brief

**Goal:** decide Θ(C₇) = ϑ(C₇) versus Θ(C₇) < ϑ(C₇) by a new mechanism. No lower-bound inching. No long compute runs: any single computation over ~1 hour needs the lead's approval, and must change what we do next.

**Corridor:** 3.2588407547 (audited d = 700; Lean 3.258840066) ≤ Θ(C₇) ≤ ϑ = 7cos(π/7)/(1+cos π/7) = 3.3176672074. ϑ̄ := ϑ(C̄₇) = 1 + sec(π/7) = 2.10992 = 7/ϑ. t₁ = 1/(2cos π/7) = 0.55496, a root of t³ − 2t² − t + 1. Conjugates of ϑ: 1.2741 and −11.59.

## Rules (binding for every seat)
1. **Never in a silo.** Every claim you call new must name its nearest prior result from §2. If you cannot, run `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/archive_search.py "<terms>"` and `git -C /home/callard/shannon log --format='%h %s' | grep -iE '<terms>'`, and say what you found. **This project has re-derived its own results many times; §2 exists to stop that.**
2. **Calibration** (CLAUDE.md §3): Gate G1 (must not over-kill C₅^{⊠2m}, linear and keyed-flat C₅⁴); G0/A38-3 random ghosts; Haemers G₂₇ positive control; **W32.3 window**: a sound ⊠-submultiplicative Φ with Φ(C₅) = √5 and Φ(C₇) < ϑ must have Φ(C̄₇) ∈ (2.109916, √5].
3. Python as `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error`, CPU only, small checks only. Read-only: `ShannonC7/`, `papers/paper/`, closed stages and steps. Write only in your own seat file under `research/06_socratic_steps/socratic_step20_theorists/`.
4. Each claim is tagged [Proved] / [Numerical] / [Conjecture] / [Idea]. Overclaiming is the worst failure here.

## 1. The decision frame
- **Branch A (Θ = ϑ).** Asymptotic independent sets with α^{1/n} → ϑ. Every record construction is ~1.8% short. Optimal ϑ-dual mass sits on ±3 modes (discovery_v5: 92% at d = 5, 99.3% at d = 10). Codes look like random sets to every 2-point statistic (Stage 29 Ceiling-1/2).
- **Branch B (Θ < ϑ).** Needs either (i) a sound ⊠-submultiplicative Φ inside the W32.3 window, or (ii) a direct asymptotic argument on C₇ⁿ that escapes every wall in §2.
- **Why C₅ closed:** ϑ(C₅) = √5 is attained by a *linear* code ([2,1]₅). For C₇ the best linear rate is 7^{3/5} = 3.2141, below the nonlinear record 3.2588.

## 2. Ledger of closed routes (do not restart; each entry names its seal)
**Conic / SDP / hierarchies:**
- ⊗-closed copositive cones collapse to PSD or NN (Lean `ConicSubmultCollapse`); ϑ′ = ϑ on C₇ⁿ (Lean).
- 3-point SA₃ + cliques + MET = ϑ^d for all d ≥ 4 (Stage 23, Lean-proto); 3-point Las₂ and N₊ limits are ϑ (gen11 S37); sublinear N₊^{o(n)} (S48′).
- Fixed-level Las_k / Las_k⁺ are supermultiplicative and retired as routes (Stage 41, Step 8, gen22 W30.1).
- The full Las₂⁺ limit is still open in [3.2721, ϑ] but expected to equal ϑ.
- Tracial / NPA / operator-system / SEP / DPS / PPT / quaternionic all collapse to ϑ or 3.5 (gen24, MS-W4-6, gen19 W27.2).

**Rank / tensor:**
- Haemers minrank and fractional Haemers ≥ 3.5 over every field (Lean `MinrankLower`); projective rank 3.5.
- All ⊠-closed s-tensor supports, all 9 3-tensor Haemers functionals, Strassen/CVZ, slice/partition/geometric rank ≥ 3.5 (gen18 W26.1, gen23, Stage 41 CS41-All-s-PR).
- Submodular valuations over rings and vN algebras (Stage 38).
- Border minrank on C̄_{2k+1}^{*n} = 2ⁿ (Step 12 Thm A2).

**Fourier / arithmetic:**
- Every 2-point continuous-torus / power-spectrum bound (gen13 W21.3) and every μ_I-linear 2-point inequality (gen20 W28.5).
- 3-body box packing and the B_n-symmetrised bispectrum (gen14 W22.1′/W22.3′).
- Integrality + (1−ζ₇)-adic + Galois norms + Parseval (gen13 S42, A₂ unit lattice).
- Single-copy Galois-orbit / tri-root duals at 99.994% of ϑ (gen20 W28.4); Galois-norm absorption N(1+2α₇) = −7 (Stage 23).
- Phase-multiplicative schemes for d ≤ 4 (Stage 19 Wall 32).
- **The Galois obstruction has been rediscovered at least 8 times:** Seminars 1–2, W29.1, S42, Stage 11 E1*, R7/R8 of Step 19.

**Local / statistical / physics** (all gated and closed):
- Single-neighbourhood statistics (Stage 29 Ceiling-1, G_tree and C_Pois ghosts); Bethe / Kikuchi / TRW / Potts; hypercontractivity; containers / Shearer → 3.5.
- Polymatroids (Shannon = ZY98 = Ingleton); Krein k-loop supertraces (frontier_v2 Wall 7); positive-Gram flatness (Wall 6).
- Hopf / chiral / Kuramoto / E₈ / octonion / Clifford / hyperbolic / Lorentz / twistor (sprint2 spiralcore and noneuclidean, c7_new_math cycle 37, Step 7, Stage 41 Strike 3.3).
- Continuous unpinned torus packing jams at 7/8 (MS-W4-5).

**Step 19 (this week):**
- Galois-twisted F_c family, J/J′, places of ϑ: all inside W28.4 / S42 / G13–G18.
- Box-gluing and routing energy: the tensor-stable bound reaches 0.3574 against 0.3647 needed, and Hypothesis AR reduces to Θ < ϑ (r12).
- Face rotation (r13), parity / orientation / one-±3 concentration (r14 = W19.3, W20.2, R29-1): no separation from random.
- Three-channel idempotence (boolean_3wave S² = B∗σ²).
- Full duplication table: `research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md`.

**Linear subproblem (Θ_lin):**
- Exact Θ_lin(C̄₇) = 7^{1/3} (Lean G13). For C₇, Conjecture L says Θ_lin = 7^{3/5}.
- Θ_lin(C₇) = 7^{1−1/δ} with δ = lim D_±(ℤ₇^r)/r (plus-minus weighted Davenport constant); D_± exact for r = 1,2,3,4,6,8.
- The remaining question is exponential doubling of dissociated Hilbert cubes (= Stage 29 S29-B2-Main); the r = 5 [13,8]₇ case is a ≥10-day search.
- See `research/06_socratic_steps/socratic_step19_blackboard/blackboard/L1_linear_state.md`.

## 3. Doors the record lists as still open (exact statements)
- **D1 (OPEN_PROBLEMS, Dual Front A):** affine, characteristic ≠ 2, pole-excluding lower bounds on H_f^ℂ(C̄₇^{*n}) or ξ_f(C̄₇^{*n}) using det(B₇) = 2, to place their n-th-root limits inside the W32.3 window. This builds on Step 16's division-free certificate 2 ∈ I₆(M_{G_min}) and the OR-power duality Θ(G) ≤ |V| / lim H_f^𝔽(Ḡ^{*n})^{1/n} (Steps 1–6). Char 2 collapses it (C̄₇^{*8} ≤ 365 = 2.0907⁸ < ϑ̄⁸); char 0 border rank collapses it (Thm A2). The affine char-≠2 case is untouched.
- **D2 (Dual Front B):** exponential-degree (k ~ 1.055ⁿ) or truly global (≥ 5ⁿ-support) classical void exclusion, or growing-degree (deg = cn) multivariate SOS. It must escape fixed-degree Thm 2C-1 (Step 18) and the Chebotarev support floor Thm 17.2.
- **D3:** Θ_tr(C₇) versus ϑ (Step 17: zero tracial advantage found; Grassmannian overdetermination 0.7033ⁿ). Is Θ_tr = Θ?
- **D4:** multi-codeword / global gluing axioms (Stage 29 "missing axioms" 1–4). Box-gluing was tried in r12.
- **D5:** (H×) / β-H (round 8); the Θ*(C₇) entanglement-assisted capacity versus ϑ (Stage 20, never pursued); regularity versus permanent oscillation of α(C₇ⁿ)/Θⁿ (C₅ provably oscillates, Lemma P).
- **D6:** Conjecture L / exponential-doubling for dissociated cubes, as a bridge: a mechanism that works for linear codes and survives the nonlinear lift (Stage 32 Thm 32-2.A says oblivious peeling has budget only 0.0092 in rate).

## 4. Seats
Each seat writes `seat_<name>.md`. Round 1 is an independent proposal. Round 2 has each seat attack the other proposals.
- **Seat Ω (algebraic, D1):** the char ≠ 2 affine route. What invariant of C̄₇^{*n} over ℚ, ℤ[ζ₇] or 𝔽_p (p ≠ 2) could be pinned in (2.1099, √5]? Use det(B₇) = 2, the SLP certificate, and the OR-power duality.
- **Seat Σ (global / combinatorial, D2 + D4):** an exponential-degree or global void-exclusion argument, or a multi-codeword invariant. It must state exactly how it escapes Thm 2C-1, Thm 17.2 and Stage 29 Ceiling-1.
- **Seat Λ (linear → nonlinear bridge, D6):** prove or refute Conjecture L, i.e. exponential doubling of dissociated Hilbert cubes in 𝔽₇^r, and find what part would lift to nonlinear codes (Step 16 Thm 16-B1 extends the Core-Sum identity to all sets).
- **Seat Ψ (Branch A advocate):** argue Θ = ϑ. What would an asymptotic ϑ-achieving family have to look like, given ±3 concentration, the flat Dual-Bohr poles, the 7/8 jamming and NonPerronBarrier? Is there a construction principle not yet ruled out, or a proof that none exists?
- **Red team (Ξ):** after round 1, check every claim against §2 and the duplication table, run the calibration quartet on every candidate functional, and rank what survives.

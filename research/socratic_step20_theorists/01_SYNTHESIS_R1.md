# Step 20, round 1 — lead's red-team and synthesis (2026-12-16)

Seats: Ω (`seat_omega.md`, D1) and Σ (`seat_sigma.md`, D2/D4). Both were redirected mid-run to reasoning only. Ω had a partial rank-ladder computation (`seat_omega_ladder.py`, stopped). Σ had one finished check: void indicators are idempotent mod the edge ideal on C₇, C₇², C₅, C₅². Cost was about 0.51M tokens.

## What survives the ledger check
1. **D1 is contained in D3, except at exceptional primes** (Ω) [Proved, modulo citation].
   - Fractional Haemers depends only on the characteristic. This is likely Bukh–Cox; Ω did not confirm the citation.
   - All but finitely many primes are no better than characteristic 0.
   - In char 0, oblique rank ≤ Hermitian rank gives Θ ≤ Θ_tr ≤ Ψ^(0).
   - So the char-≠2 algebraic door is the tracial question D3 plus an extra demand. The only escape is a prime where the rank of C̄₇^{*n} fittings *rises*. The one known exceptional prime, 2, makes it fall.
2. **D2 is Lasserre** (Σ) [Proved].
   - Void indicators satisfy W² ≡ W mod the edge ideal, so every degree-k void-exclusion inequality is implied by vertex Lasserre at level k. This extends Step 18's Thm 2C-1 from fixed degree to every degree.
   - "Exponential-degree void exclusion" is Lasserre at level ~1.055ⁿ.
   - Product rules for certificates are impossible at any level: Las₂(C₇) = 3, yet α(C₇²) = 10. A growing-level family must be non-product.
   - The "≥ 5ⁿ support" criterion fails G1, because C₅'s Lovász dual already sits on the Chebotarev floor.
3. **D4 adds nothing beyond r12's reduction** to regularity of α(C₇ⁿ)/Θⁿ (Σ).

## Already known (credited)
- Ω's narrowed window (2.109916, 2.148011] is **Stage 21 Cycle 1's P7 sandwich** (`audit_c1.md` C4: 7/3.25884 = 2.148004).
- Σ's "restrict to a window, then apply Lovász gives nothing" is **gen21 W2-1(a)** (the universal shift-averaging / Elias–Bassalygo collapse).
- Ω's mixed-power capacity curve g(s) = log Θ(C₇^{s}⊠C̄₇^{1−s}) restates Zuiddam's asymptotic-spectrum duality and the W32.3 complement-product lock. g is a minimum of linear functions, hence concave, and touches the ϑ-line at s = ½ because Θ(C₇⊠C̄₇) = 7.
- Σ's "D2 and D6 share the exponent (ϑ̄/2)ⁿ" is the identity 7/ϑ = ϑ̄, applied to Stage 29 S29-B2-Main.

## Net picture after round 1
The doors in the brief do not stay separate. They collapse onto two objects:
- **(I) The compositional side:** a point of the asymptotic spectrum with f(C₇) < ϑ, necessarily with f(C̄₇) ∈ (2.1099, 2.1480]. By Zuiddam's theorem, Θ(C₇) < ϑ holds **iff** such an f exists. The tracial capacity Θ_tr (D3) is the main concrete candidate. Algebraic ranks add only a char-7-type exception.
- **(II) The certificate side:** a non-product family of growing-level Lasserre certificates. Every certificate the project has built is a tensor product or numeric at fixed n.

Both seats independently reach the same point: **any proof of Θ < ϑ must contain a non-compositional (non-product) certificate, and by duality its existence implies a compositional spectral point inside the 0.038-wide window.** This matches the record's own conclusion ("only two unsealed shapes", OPEN_PROBLEMS) and sharpens it. Both shapes are faces of one object.

## Genuinely open questions left by round 1
- **Q1 (Ω):** for C̄₇^{*n} fittings, is there a characteristic in which the minrank / fractional Haemers rate *rises* above char 0 (p = 7 being the natural suspect, since ℤ₇ⁿ Fourier structure degenerates mod 7)? This is the only way D1 is not D3. Evidence so far is against: Step 16 finds rank 5 in every characteristic at n = 2.
- **Q2 (Σ):** construct any non-product, n-uniform level-3 Lasserre dual for C₇ⁿ, e.g. in the commutant of S_n ≀ D₇ on 6-point configurations. It must reach ≤ 7 on G₂₇ (level 2 is stuck at ≥ 7.31) without collapsing to ϑ the way the 3-point version did.
- **Q3 (both):** where the two faces meet. What would a spectral point in (2.1099, 2.148] look like structurally, given that it must be ⊠-multiplicative, normalised, monotone, and equal to 7 on C₇ ⊠ C̄₇ jointly with its value on C₇?

No new theorem decides Θ(C₇). The round reduced the open shapes and credited four restatements.

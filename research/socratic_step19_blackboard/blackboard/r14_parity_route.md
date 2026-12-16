# r14 — The parity route: one-±3 concentration, Γ-3, and the orientation law (lead, 2026-12-16)

## 1. Why this route (convergence across the programme)

Four independent sources point at frequencies with an odd number of ±3 coordinates, typically exactly one:
- Stage 40 Law M3-D1 (champion codes, d = 4–7);
- r8 §7.7 (Lasserre-2 optimum against all 33-codes);
- Stage 38 Thm D1-1 (the binding level-2 constraint at (0,…,0,3));
- round 7 Γ-3: the Galois-twisted bound F_c is *exactly* the parity-balance statement |S| = F_cᵏ(1 + D_B(S)), with D_B negative on odd-±3-parity frequencies.

Round 7 named the target: prove Γ-3(b) using idempotence Ŝ∗Ŝ = 7ᵏŜ, the only known constraint that couples different directions. Never attempted. Prior parity work: Stage 26 cycles 15–16 (Y₂ Even3/Odd3 channels, arms killed, K16-1); Stage 26 cycle 2 "parity fact" (zero-sum triples in {0,±1,±3}³ have an even number of ±3).

## 2. What explains the concentration, and why that alone is not a mechanism [PROVED; Delsarte-level]

For every t, every independent set satisfies Σ_ξ Π_i(1 + 2t·cos(2πξ_i/7))·|Ĉ(ξ)|² = 7ⁿ|C|, since P_x(t) = 1 on C.
- For t > t₁ = 0.555 the factor at ±3 is negative. Once |C| > (7/(1+2t))ⁿ the identity *forces* spectral mass onto odd-±3-parity frequencies, most strongly where the other coordinates are ±1 (the largest positive factor).
- At t = 1 this is Stage 40's closed-neighbourhood identity (audit A: "−Πc leverage"). It explains M3-D1.
- These identities are linear in |Ĉ|², so Delsarte contains them (Γ-1). They explain the concentration but cannot beat ϑ.

## 3. Measurement: parity amount does not separate codes from the ghost [NUMERICAL, exact FFT]

`verify/v_r14_parity_mass.py`, share of nonzero spectral mass on odd-±3-parity frequencies:

| Object | Odd share |
|---|---|
| uniform baseline n = 2 / n = 3 | 0.4167 / 0.4620 |
| all 980 maximum codes of C₇² | 0.8440 – 0.9021 |
| Γ-2 ghost on C₇² (value ϑ², Delsarte-feasible) | 0.8412 |
| all 1,016 orbits of 33-codes of C₇³ (weighted mean; range) | 0.8122 (0.7551 – 0.8701) |

So the parity **amount** cannot be the mechanism: the ghost sits just below the codes' range. Any separation must come from what the ghost lacks, the {0,1} idempotence coupling.

## 4. The orientation law inside idempotence [PROVED, arithmetic mod 7]

Idempotence convolves Ĉ with itself, combining frequency classes coordinatewise. For classes a, b the result is a+b or a−b, depending on **relative orientation**:

| (a, b) | same orientation | opposite orientation |
|---|---|---|
| (1, 2) | **3** | 1 |
| (1, 3) | **3** | 2 |
| (2, 2) | **3** | 0 |
| (3, 3) | 1 | 0 |
| (2, 3) | 2 | 1 |
| (1, 1) | 2 | 0 |

- **±3 (odd-parity) components are created only by co-oriented pairs.**
- **Two ±3 components always leave the ±3 class.**
- The sign of a ±3 coordinate is a handedness: +3 and −3 are the two ways a 7-hour clock approximates the half-turn. Real codes are measurably chiral (Stage 41: 784 of 980 maximum C₇² codes, against 0 of C₅²'s).
- So the coupling that separates codes from the ghost is **orientation-resolved parity transfer**: how idempotence routes co-oriented versus counter-oriented pairs into the odd-parity mass that Γ-3 needs.

## 5. Cross-links to the owner's pictures (kept as framing, not proof)

| Owner's picture | Exact counterpart |
|---|---|
| clock flip / handedness | sign of a ±3 coordinate; the orientation law |
| sombrero rim | the excess optimal face (r13: codes put 92% of their energy on it) |
| Hopf pair phase | pairwise relative phase; (3,3) → ±1 or 0 |
| mass gap | Θ < ϑ as an exponential gap below the rim |

## 6. Next concrete step

For real codes (n = 2, 3), decompose the idempotence identity at odd-parity frequencies by orientation type, using the table in §4. Ask whether a co- versus counter-orientation imbalance gives an inequality that codes satisfy and the ghost cannot satisfy in any 0/1 realisation. It is exact and takes seconds. It is the first test that uses the constraint the ghost lacks.

## 7. Orientation-resolved idempotence test — result (lead, 2026-12-16) [NUMERICAL, exact; identity checked on every set]

**Script.** `verify/v_r14_orientation.py`. At each odd-±3-parity frequency ξ, idempotence gives 7ⁿ|ĝ(ξ)|² = Σ_η Re[ĝ(η)ĝ(ξ−η)·conj ĝ(ξ)]. Each ±3 coordinate of ξ is either **created** (both inputs non-±3, hence co-oriented by §4) or **carried** (one input ±3). Share of odd-parity mass from pairs with at least one created coordinate:

| | Real codes | Random same-size sets (300) |
|---|---|---|
| n = 2, all 980 maximum codes | 0.2117 (0.2029–0.2253) | 0.2797 (sd 0.0897) |
| n = 3, all 1,016 orbit reps | 0.3144 (0.2579–0.3878) | 0.3643 (sd 0.0328) |

**Verdict.** No separation.
- Codes lean slightly toward **carrying** ±3 components rather than creating them by co-oriented pairs: 0.75 sd at n = 2, 1.5 sd at n = 3.
- The code range overlaps the null.
- At n = 2–3, orientation-resolved parity transfer is a weak tendency, not a signature that a bound could rest on.
- (The ghost has no phases, so it cannot be tested this way. The control is the random-set null, the repo's A38-3 practice.)

**Where the parity route stands.**
- Parity **amount** does not separate codes from the ghost (§3).
- Parity **creation by orientation** does not separate codes from random sets (this section).
- What remains untested is the exponential-scale version: whether the carried/created balance drifts with n. With complete code lists only up to n = 3, that cannot be measured. It would need a theoretical argument.
- The route is not closed, but it has no empirical foothold at small n beyond the Delsarte-level concentration of §2.

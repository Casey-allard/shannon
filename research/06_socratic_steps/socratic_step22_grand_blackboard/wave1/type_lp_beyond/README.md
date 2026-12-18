# Step 22 Wave 1 — seat `type_lp_beyond` (task-17): Q-ψ nonlinear / exact-size strengthenings

**Seat:** type-lp-beyond (II-1) · **Anchor:** `110162c` · **Date:** 2026-12-16 · **Round:** 1 (independent; no other Wave-1 seat read)
**Files:** all in `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond/`; CPU only on wick (`CUDA_VISIBLE_DEVICES=""`, ≤8 threads); no commits, no edits outside this dir.
**Verdict in one line:** both proposed strengthenings of Q-ψ are *valid but toothless at d≤8* — idempotence-CS is satisfied with strict slack at every Q-ψ optimum; Tseng–Yu integrality+capacity cuts leave the integer LP bound at ⌊ϑᵈ⌋ for d=2..8. No drop was found; nothing to escalate.

---

## H22-type_lp_beyond-1 — Type-averaged idempotence Cauchy–Schwarz has no bite on Q-ψ

```
H22-type_lp_beyond-1  Type-averaged idempotence-CS cut           State: tested (negative)
Claim: For every d=2..8 and every feasible Q-ψ cell (d,T), the strongest
  D7≀Sd-symmetrised Cauchy–Schwarz consequence of Fourier idempotence
  Ŝ∗Ŝ=7^d Ŝ is satisfied with strict slack by the type-LP optimum; adding it
  leaves the LP value at ϑ^d (no drop).
Type: exact computation + structural lemma (necessary inequality).
Assumption broken: "Fourier idempotence (quadratic 0/1 constraint) supplies a
  pair-law-level inequality strong enough to cut the Q-ψ optimum".
Nearest prior: qpsi_cert/README.md §1 (Q-ψ strength-blind d≤12); construct_synth/README.md M3
  (proposed adding idempotence CS); r8_coupling.md §6.1 (Fourier-shell idempotence killed);
  r14_parity_route.md §7 (orientation-resolved idempotence, no separation); Stage 11 pos1_e2;
  Stage 26 S26-C1; Stage 13 pos1_e2 (coupled L4-idempotence).
Why not sealed: the exact weight-optimised CS family using all association-scheme
  intersection numbers was never evaluated at the type-LP optimum.
Path to Θ(C₇): (1) a type-level inequality valid for every 0/1 code that the Q-ψ
  optimum violates would make Q-ψ a sharper finite-d relaxation; (2) if it reduced the
  value at growing d it would be a new nonlinear/MR-type mechanism, not a spectral point.
First test: derive the inequality (below), verify on the 10/33/108/367 codes, evaluate
  its RHS/LHS ratio at all 25 Q-ψ optimal cells (d=2..8, T≤Tmax); kill criterion: ratio < 1.
Calibration: G1 pass (q=5: LP=√5^d, min ratio 1.081/1.552/2.157 at d=2/3/4); W32.3 n/a
  (no spectral point); G27 n/a (C7-specific scheme); G0: inequality is necessary for all
  0/1 sets (also true for random sets), so no G0 separation is claimed.
Result: 25/25 cells ratio ≥ 1.2553 (global min d=2,T=0; max 12.394); no drop, no cell killed.
```

### A0. What is true about the Fourier idempotence (verified on actual codes)

On the four exact witnesses (10/33/108/367), unnormalised DFT on Z₇ᵈ:

| d | M | Σ|Ŝ|² (=7ᵈM) | Σ|Ŝ|⁴ | Σ|Ŝ|⁴/(7ᵈΣ|Ŝ|²) | E=Σ|Ŝ|⁴/7ᵈ | M²Σₜaₜ²/Nₜ |
|---|---|---|---|---|---|---|---|
| 2 | 10 | 490 | 24 206 | **1.00816** | 494 | 346.0 |
| 3 | 33 | 11 319 | 2 940 539 | **0.75740** | 8 573 | 5 278.9 |
| 4 | 108 | 259 308 | 618 161 460 | **0.99287** | 257 460 | 73 860.1 |
| 5 | 367 | 6 168 169 | 113 374 089 129 | **1.09362** | 6 745 647 | 1 318 340.0 |

- **Fourier idempotence Ŝ∗Ŝ = 7ᵈŜ is exact** (full group convolution on 7ᵈ frequencies; max
  relative error 5.2e−15; Parseval exact). `a01_identity_check.py` → `results/a01_identity_check.json`.
- **The brief's example identity Σ|Ŝ|⁴ = 7ᵈΣ|Ŝ|² is FALSE for actual codes** [Refuted]: the
  ratio is 0.757–1.094 (table); it holds neither for C7²(10) nor for any of the four.
  (Also E ≠ M²Σaₜ²/Nₜ: only E ≥ M²Σaₜ²/Nₜ, equality iff the difference law is uniform on types.)
- The additive-energy Cauchy–Schwarz bound E ≥ M⁴/7ᵈ is equivalent to
  Σₜaₜ²/Nₜ ≥ M²/7ᵈ, which is already implied by aₜ≥0 alone (Cauchy–Schwarz, ΣNₜ=7ᵈ): no new cut.

### A1. The valid type-averaged idempotence-CS inequality

Let X_m = (1/M)·avg_{ω∈O_m}|Ŝ(ω)|² = Σ_t a_t φ_m(t) (φ=K/N, X₀=1, Σ_m N_m X_m=7ᵈ). Let
p^m_{νλ} be the intersection numbers of the D₇≀S_d association scheme: for fixed ω of type m,
p^m_{νλ}=#{η∈O_ν : ω−η∈O_λ}, computed from the eigenmatrix P[t,m]=K[t,m] by inversion
(integers to 2.6e−9 at d=8; brute-verified at d=2, 0 bad entries). Put (A_λX)_m=Σ_ν p^m_{νλ}X_ν.

For every positive weight f=(f_ν) on types and every m, the idempotence identity
7ᵈŜ(ω)=Σ_η Ŝ(η)Ŝ(ω−η) and Cauchy–Schwarz give

    7^{2d} X_m  ≤  M · (Σ_ν N_ν f_ν X_ν) · (Σ_λ f_λ^{-1} (A_λ X)_m).

Optimising f (f_λ ∝ √((A_λX)_m/(N_λX_λ))) yields the strongest member of the family:

    7^d √X_m  ≤  √M · Σ_λ √( N_λ X_λ (A_λ X)_m )      (all m; equality at m=0).

Validity: checked on 10/33/108/367 — ratio RHS/LHS = 1 exactly at m=0 and ≥1 elsewhere.
The inequality uses only X (the information the type-LP has); it is the sharpest
type-averaged consequence of the *triangle inequality* form of idempotence (`a05`).

### A2. Result on the whole Q-ψ grid (d=2..8)

At each of the 25 feasible cells (T=0..Tmax(d), Tmax from Step 21 `04_grid.json`) we solved
the Q-ψ LP, computed X=φa and took the min ratio RHS/LHS over all m≠0:

| d | min ratio (over T=0..Tmax) |
|---|---|
| 2 | 1.255, 1.350 |
| 3 | 1.607, 2.288 |
| 4 | 2.111, 2.011, 2.278 |
| 5 | 2.931, 2.941, 3.770, 4.352 |
| 6 | 2.706, 3.007, 3.047, 4.211 |
| 7 | 1.270, 1.723, 4.956, 6.845, 9.294 |
| 8 | 2.101, 2.090, 4.709, 9.480, 12.394 |

**Global min ratio 1.2553** (d=2,T=0, type (1,0,0,1)); never <1. The HiGHS optimal vertex
itself satisfies all 25 inequalities, hence adding them leaves the LP maximum at ϑᵈ.
(`a05_grid_idem_cs.py`, `a06_idem_cs_slack.py`; `results/a05_grid_idem_cs.json`, `results/a06_idem_cs_slack.json`,
`results/summary_idem_cs.json`.)

### A3. Calibration for card 1

- **G1 (C5 gate): PASS.** q=5 analogue (correct orbit sizes) at d=2,3,4: LP value = (√5)ᵈ to ≤1e−15;
  min nonzero ratio 1.081 / 1.552 / 2.157 (≥1) → the inequality does not over-kill C5 (`c5_gate_idem.py`).
- **W32.3:** n/a — no new asymptotic spectral point is claimed.
- **G27:** n/a — the scheme is C7's D₇≀S_d; no G27 association scheme was built.
- **G0:** the inequality is a necessary condition for every 0/1 set (random sets satisfy it),
  so it makes no G0 separation claim. Verdict: no nonlinear pair-law lever at d≤8.

### A4. What would be tried next for card 1

The type-LP sees only orbit averages X_m; idempotence controls the within-orbit distribution
and phases. An extension with fourth-moment orbit variables Z_m=avg|Ŝ|⁴ (with Z_m≥M²X_m² and
the idempotence identity 7ᵈ|Ŝ|²≤(|Ŝ|²∗|Ŝ|²) pointwise, averaged) is the natural next object,
but Z_m is not determined by a and needs extra cross-correlation variables — a level-2-style
moment hierarchy (not a type-LP).

---

## H22-type_lp_beyond-2 — Tseng–Yu exact-size cuts leave ⌊ϑᵈ⌋ unchanged for d=2..8

```
H22-type_lp_beyond-2  Tseng–Yu exact-size cuts (Z7 translation)       State: tested (negative)
Claim: the q-ary integrality (coset) and capacity (shortening) inequalities of
  Tseng–Yu, translated to the Z7^d type-LP, do not lower the integer type-LP bound
  below floor(ϑ^d) for d=2..8.
Type: exact computation (finite-d LP + cutting planes).
Assumption broken: "exact-size integrality/capacity information is enough to close the
  finite-d LP-versus-integer gap of the symmetrised Delsarte type-LP".
Nearest prior: qpsi_cert/README.md (Q-ψ d≤12 strength-blind); lit_scout/README.md §4.3;
  Tseng–Yu arXiv:2612.18146 (integrality Thm 7 / capacity Thm 12); Chen–Zhu–Long Zenodo 23599648.
Why not sealed: the q-ary/Z7^d translation and the full subspace family at d≤8 were not
  computed before; only the binary results were known.
Path to Θ(C₇): (1) if the integer LP bound dropped, Q-ψ would become a sharper finite-d
  bound (still not asymptotic); (2) more importantly a *growing-d* integrality/capacity
  mechanism (a linear inequality the LP lacks) would be a new MR-type lever on the type-LP.
First test: at M=floor(ϑ^d) solve the type-LP + cuts: all line-orbit integrality cuts,
  capacity cuts with U=(3,10,33,114,399,1333,4424), all-subspace integrality cuts
  (exhaustive d=3,4; sampled pools d=5..8). Kill criterion: M=floor(ϑ^d) remains feasible.
Calibration: G1: cuts are identities valid for every actual code, so they cannot exclude
  actual C5/C7 witnesses (validity check on 10/33/108/367: lines are satisfied; no overkill).
  W32.3, G27: n/a (finite-d integer bound only). G0: these cuts are exactly the integrality
  information invisible to flat random ghosts — the one family that should break G0 — yet
  they still do not move the LP optimum.
Result: M0=floor(ϑ^d)=(11,36,121,401,1333,4424,14677) stays feasible at d=2..8; no drop.
```

### B1. q=7 translation of the two Tseng–Yu families

Variables a_t (pair-law, a_(d,0,0,0)=1, a_edge=0, M=Σa_t), Delsarte φa≥0. For an F₇-subspace
W≤F₇ᵈ of dimension t (|W|=7ᵗ), let W^⊥={z:⟨w,z⟩=0 ∀w∈W} and
κ_t(W) = (1/N_t)·#{z∈O_t : z∈W^⊥}. Averaging over coordinate permutations gives the
linear **integrality cut** (fixed integer M, r=M mod 7ᵗ, ρ=r(7ᵗ−r)):

    Σ_t a_t κ_t(W)  ≥  (M² + r(7ᵗ−r)) / (M·7ᵗ) .

(equivalently Σ_{w∈W}|Ŝ(w)|² ≥ M²+ρ). For the **capacity cut** (fixing s coordinates):
each cell is a code in C7^{d−s}, so with U_s≥α(C7^{d−s}), M=qU_s+r̃ (0≤r̃<U_s),
Φ_s=qU_s²+r̃²:

    Σ_t a_t · C(t₀,s)/C(d,s)  ≤  Φ_s(M)/M .

`b02_tseng_yu.py` implements both; `b06_d4_allcuts.py` / `b07_sampled_subspaces.py` add the
subspace cuts by cutting planes. (Line κ computed by DP / K-sum; K-sum formula verified
against brute nullspace enumeration: max deviation 4.7e−17.)

### B2. Numbers

| d | floor ϑᵈ | best lower | best upper | line cuts | after lines | after cap | after all tested subspace cuts |
|---|---|---|---|---|---|---|---|
| 2 | 11 | 10 | 10 | 3 | 11 | 11 | 11 (all 8 lines are the 3 κ-types; no t≥2 cut) |
| 3 | 36 | 33 | 33 | 7 | 36 | 36 | 36 (all 115 subspaces: 0 violated at line+cap point) |
| 4 | 121 | 108 | 114 (Lean) | 12 | 121 | 121 | 121 (all 3 651 subspaces; 312 cuts added; converged feasible) |
| 5 | 401 | 367 | 399 (Lean) | 19 | 401 | 401 | 401 (pool 2 141; 16 cuts; converged) |
| 6 | 1 333 | 1 109 | 1 333 (LP) | 29 | 1 333 | 1 333 | 1 333 (pool 4 091; 258 cuts; converged) |
| 7 | 4 424 | 3 686 | 4 424 (LP) | 41 | 4 424 | 4 424 | 4 424 (pool 2 240; 38 cuts; converged) |
| 8 | 14 677 | 12 143 | 14 677 (LP) | 56 | 14 677 | 14 677 | 14 677 (pool 2 686; 30 cuts; converged) |

(d=6..8 upper = the type-LP floor; no better certified upper was found in this sitting. Lower records from
PROBLEM_ANATOMY_PHYSICS.md §1; 108/114 and 367/399 are the Lean bounds.)

Reading: all four cut families (`none`, `lines`, `cap`, `lines+cap`) give max feasible integer
M = floor(ϑᵈ); `b02` output in `results/b02_tseng_yu_lines.json`. The exhaustive d=4 loop:
164→88→48→12→0 violated subspaces, 312 cuts, M=121 feasible (`results/b06_d4_allcuts.json`,
`results/b06_d4_final_a.npy`; final a satisfies all 3 651 brute κ cuts, min slack −3.6e−15).
d=5..8 pools: coordinate + random (t=2,3,4) + low-X type-representative subspaces; cutting
planes converged feasible at M0: 16 / 258 / 38 / 30 cuts added (`results/b07_sampled_subspaces.json`).
Capacity cuts were never violated at any point tested (b02, b06, b07).

### B3. Calibration / honesty

- No cut is allowed to over-kill: all are valid for every actual code; checked lines on the
  witnesses. G1 (C5) is therefore respected by construction (we did not run a separate C5
  integrality gate; the valid-code identities imply it).
- **Sampling caveat:** d≤4 exhaustive over all subspaces; d=5..8 only the sampled pools.
  A violated subspace outside the pools at d≥5 is not excluded.
- **Gap context:** floor(ϑᵈ) is far above known α: 11 vs 10, 36 vs 33, 121 vs 108,
  401 vs 367, 1333 vs ≥1109, 4424 vs ≥3686, 14677 vs ≥12143. Closing these gaps needs
  much stronger (probably nonlinear) constraints than these linear exact-size cuts.

---

## Novelty vs prior (archive queries run before writing)

`archive_search.py`: "idempotence Fourier independent set", "convolution constraint Fourier 0-1
indicator", "fourth moment Fourier independent set additive energy", "idempotence Cauchy-Schwarz
type", "exact-size code bound Tseng", "coset integrality exact size upper bound code",
"orientation-resolved idempotence", "pos1_e2 idempotent convolution". Hits: qpsi_cert; construct_synth
M3; r8 §6.1 (killed Fourier-shell form); r14 (orientation-resolved, no separation); Stage 11
pos1_e2; Stage 26 S26-C1; Stage 13 pos1_e2. **New:** the exact weight-optimised
intersection-number CS family (A1), its evaluation over the full Q-ψ grid, the q=7
Tseng–Yu translation with exhaustive d≤4 subspace enumeration and d≤8 cutting planes.

## Files (all in this seat dir)

- `a01_identity_check.py` → `results/a01_identity_check.json` (Fourier identity checks)
- `a02_lp_probe.py` → `results/a02_lp_opt_identity.json` (LP X/en identity checks)
- `a04_idem_cs.py` (preliminary; its `intersection_numbers` had a transposed eigenmatrix — superseded by a05)
- `a05_grid_idem_cs.py` → `results/a05_grid_idem_cs.json` (CS inequality at all Q-ψ cells; correct)
- `a06_idem_cs_slack.py` → `results/a06_idem_cs_slack.json`, `results/summary_idem_cs.json`
- `b01_d2_probe.py`, `b03_debug.py` (d=2 line-cut discovery/debug)
- `b02_tseng_yu.py` → `results/b02_tseng_yu_lines.json` (line+capacity cuts all d)
- `b04_enum_subspaces.py`, `b05_d4_cutloop.py` (all-subspace brute enumeration d=3,4)
- `b06_d4_allcuts.py` → `results/b06_d4_allcuts.json`, `results/b06_d4_final_a.npy` (d=4 full)
- `b07_sampled_subspaces.py` → `results/b07_sampled_subspaces.json` (d=5..8 sampled)
- `c5_gate_idem.py` (C5 gate for A), `c5gate_recheck.py`, `checkq5.py`, `checkq5lp.py` (q=5 N audit)
- `check_kappa.py` (K-sum κ vs brute), `checkL.py` (K orientation), `qpsi_lib.py`, `qpsi_exact.py` (copied libs)
- `refs/tseng_yu_2612.18146.pdf`, `refs/tseng_yu.txt` (source paper)

## Audit note (collateral, for the lead)

`qpsi_lib.build_K(q=5)` sets orbit sizes N_t = Mult·(q−1)^{#nonzero} = 4^{#nonzero} instead of
the correct 2^{#nonzero}. The `05_c5_gate.py` validation fields are therefore not clean: at d=2
sym=25.89 and v4=24 (`results` of qpsi_cert). We re-ran the C5 T-grid with correct N: LP values
and the T_max boundary are **identical** for d≤5 (all √5ᵈ), so the Step-21 C5-gate conclusion is
unaffected — but the qpsi_lib q=5 branch should be fixed and the "validation V1–V4 pass" line
in qpsi_cert/README.md corrected to say "q=7 only".

## Status / next

- No decisive positive result; no drop; no message-worthy escalation besides this report.
- Task C (degree-4/6 Boolean Positivstellensatz on C7²/C7³) was not attempted (A+B took the sitting).
- Next for Round 2: (i) extend the type-LP with fourth-moment / within-orbit variables;
  (ii) try the exact-size cuts on the *OA-strength* boundary (T cells) or with divisibility-forced
  OA strength; (iii) if a new type-level quadratic inequality is proposed, use this seat's
  intersection-number machinery as the quick validity+slack filter.
# p3-w15 — Round 2, T-4: all-d phase / 3-point correlation route (S3 / bispectrum)

**Agent:** p3-w15 · **Pod:** pod3_globald · **Workstream:** t4_globald (T-4, ORD-8) · **Round:** 2
**Status:** `killed` — the all-d phase/3-point correlation route collapses; **no Θ(C₇) bound, no corridor movement.**
**`is_candidate: false`, `gate_passed: false`.** Finite-level numbers are float64 numerical.
**All-d proof status:** exact all-d identities/bounds below are proved in writing; they carry **no**
independent-set obstruction information, and an explicit all-d counterexample family (eff = 1,
arbitrarily large d) kills every decaying phase-frustration bound.

Deliverables in this directory: `script.py`, `output.json` (exact captured stdout), `submission.json`, `README.md`, `stderr.log` (progress only).

Reproduce (from this directory):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

Result: exit 0, stderr only progress, runtime ≈12 s, pure-JSON stdout, no `__pycache__`/binaries.

## 1. Question and answer

Can triple correlations
`S3 = Σ_{a+b+c=0 mod 7} x̂(a)x̂(b)x̂(c)` or the bispectrum
`B(a,b) = x̂(a)x̂(b) conj(x̂(a+b))` give a genuine **all-d** obstruction on all `7^d`
coordinates (for independent sets `I ⊂ Z₇^d` of size `M`)?

**Answer: no (killed, precisely).**
1. `S3 = 7^{2d} M` is an exact identity for **every** 0/1 indicator, independent or not.
2. The normalized efficiency `eff = S3/S3_abs` obeys the exact all-d two-sided bound
   `1/√M ≤ eff ≤ 1`; no independence enters.
3. `eff` is multiplicative under Cartesian products, and equals **1 exactly** for
   `F₇`-linear subgroup codes. Verified subgroups include `d=5, M=343=7³` (rate
   `343^{1/5} = 3.214096`) and `d=7, M=2401=7⁴`; tensor powers give an explicit
   all-d family in `C₇^{⊠5k}` of size `7^{3k}` with **eff = 1 for every k**.
4. Bispectrum linear/PSD inequalities are triple-correlation inequalities inside the
   fixed-level 3-point Terwilliger/Lasserre-2 hierarchy, which **Bucket 27** proves is
   asymptotically tight at `ϑ(C₇)^d`; they cannot give an all-d obstruction below `ϑ(C₇)`.

## 2. Definitions

`x` is the 0/1 indicator on all `7^d` vertices of `Z₇^d`; `x̂(χ) = Σ_v x(v) e^{-2πi χ·v/7}`
(numpy `fftn`, unnormalised). `f = |x̂|`.

- `S3 = Σ_{a+b+c=0} x̂(a)x̂(b)x̂(c)` (signed cubic contraction; equals `Σ_{a,b} B(a,b)`).
- `S3_abs = Σ_{a+b+c=0} |x̂(a)||x̂(b)||x̂(c)| = Σ_a f(a) conv(-a)`,
  `conv(a) = Σ_b f(b) f(a-b) = ifftn(fftn(f)²)`.
- `eff = S3 / S3_abs ∈ [0,1]`.
- `B(a,b) = x̂(a)x̂(b) conj(x̂(a+b))`; `C(e,f) = #{v ∈ I : v+e ∈ I, v+f ∈ I}`;
  `B` is the 2D DFT of `C`.
- `B₀ = {0,±1,±2}^d`, `B_{≥1}` its complement (`b(χ)` = # coordinates of χ in `{3,4}`).

## 3. All-d theorems (proved) and collapse derivations

### Theorem 1 (exact cubic identity) — proved
For every `d ≥ 1` and every subset `I ⊂ Z₇^d` with indicator `x`, `M = |I|`:

```
S3 = Σ_{a+b+c=0} x̂(a)x̂(b)x̂(c) = 7^{2d} M.
```

*Proof.* Expand `x̂(a) = Σ_u x(u) ω^{a·u}` and sum over `a,b` with `c = -a-b`. The inner
character sum is `7^{2d}` if `u ≡ v ≡ w (mod 7)` and 0 otherwise. Hence
`S3 = 7^{2d} Σ_w x(w)³ = 7^{2d} M` (0/1: `x³ = x`). ∎

Numerical verification: max relative residual `|S3_spec − 7^{2d}M|/(7^{2d}M)` is
**6.00e-16** across all 7 benchmark records and **5.37e-16** across the 6 linear
witnesses (`S3` computed by complex cyclic convolution, compared to the exact integer).
**Consequence:** the signed 3-point correlation has zero independent-set content; any
"cubic Booleanity" built from `S3` is a function of `M` alone.

### Theorem 2 (exact all-d two-sided efficiency bound) — proved
For every subset `I ⊂ Z₇^d` with `M ≥ 1`:

```
1/√M  ≤  eff = S3/S3_abs  ≤  1.
```

*Proof.* Upper: triangle inequality `S3_abs ≥ |S3| = S3`.
Lower: `S3_abs = Σ_a f(a)(f*f)(-a) ≤ ‖f‖₂ ‖f*f‖₂` (Cauchy–Schwarz)
`≤ ‖f‖₁ ‖f‖₂²` (Young) `≤ (7^{d/2}‖f‖₂)‖f‖₂² = 7^{d/2}(7^d M)^{3/2} = 7^{2d} M^{3/2}`
(parseval `‖f‖₂² = 7^d M`, `‖f‖₁ ≤ √(7^d)‖f‖₂`). Divide by `S3 = 7^{2d} M`. ∎

All benchmark codes satisfy `eff ≥ 1/√M` with min slack `0.0496103` (d=4); the bound is
exponentially tiny (`M^{-1/2} = θ^{-d/2} ≈ 0.55^d`), so it cannot obstruct any
`M ~ (θ−ε)^d` set.

### Theorem 3 (multiplicativity; subgroup saturation; all-d counterexample family) — proved + exact witness audit
For independent sets `I ⊂ Z₇^{d1}`, `J ⊂ Z₇^{d2}`, the Cartesian/strong-product set
`I × J ⊂ Z₇^{d1+d2}` is independent, `x̂_{I×J} = x̂_I ⊗ x̂_J`, so
`S3_abs(I×J) = S3_abs(I)S3_abs(J)` and **`eff(I×J) = eff(I)·eff(J)`**.

**Subgroup saturation.** Let `H ≤ Z₇^d` be an additive subgroup of size `M = 7^k` with
`H ∩ ({0,±1}^d \ {0}) = ∅` (so `x = 1_H` is an independent set of `C₇^{⊠d}`). Then
`x̂ = M·1_{H^⊥}` where `H^⊥` is the annihilator of size `7^d/M`, hence
`S3_abs = M³·|H^⊥|² = M³(7^d/M)² = 7^{2d}M = S3` and **`eff(H) = 1` exactly**.

Verified subgroup witnesses (all exact `F₇` row-spans of the stored generator matrices,
0 adjacent pairs, `eff = 1.000000000000`, max `|eff−1| < 1e-12`):

| witness | d | M | rate M^{1/d} | eff | F₇ row-span verified | independent |
|---|---:|---:|---:|---:|---|---|
| `d4_k2_49` | 4 | 49 = 7² | 2.645751 | 1.0 | true | true |
| `d5_k3_343` | 5 | 343 = 7³ | **3.214096** | 1.0 | true | true |
| `d6_k3_343` | 6 | 343 = 7³ | 2.645751 | 1.0 | true | true |
| `d7_k3_343` | 7 | 343 = 7³ | 2.302422 | 1.0 | true | true |
| `d7_k4_2401` | 7 | 2401 = 7⁴ | 3.040277 | 1.0 | true | true |
| `d8_k4_2401` | 8 | 2401 = 7⁴ | 2.645751 | 1.0 | true | true |

**Explicit all-d family.** Taking `H = d5_k3_343` and `H^{×m}`:
for every `m ≥ 1`, `H^{×m} ⊂ Z₇^{5m}` is a zero-conflict independent set of size
`M = 343^m = 7^{3m}`, rate `343^{1/5} = 3.214096`, with **`eff(H^{×m}) = 1`**.
Multiplicativity checks (numeric, independent sets): `eff(d1 M3) = 0.84500360`,
`eff(d5 M324 = d1M3 × d4M108) = 0.29727833` vs product `0.84500360 × 0.35180717`
(rel. diff `1.87e-16`); `eff(d2 M9) = 0.71403109` vs `0.84500360²` (rel. diff `3.11e-16`).

**Consequences (precise kills):**
- **Raw Bucket-22 phase bound `eff ≤ (3/7)^d` is false** already at every corrected
  benchmark d: `eff/(3/7)^d = 10.43 (d4), 16.65 (d5), 12.83 (d6), 35.67 (d7)`.
  It is false for **all** d via `H^{×m}`: `eff = 1 > (3/7)^{5m}`.
- **Every all-d exponential-decay claim `eff(I) ≤ ρ^d` with `ρ < 1` is false** for
  independent sets of size `M` with `M^{1/d} ≥ c` for any `c ≤ 343^{1/5} = 3.214096`
  (use `H^{×m}`; even a fixed `d` code refutes it at multiples of that d).
  A weaker all-d family from the corrected record also exists: `(M1118_d6)^{×m}` has
  `d = 6m`, `M = 1118^m`, `eff^{1/(6m)} = 0.655759`; so `eff ≤ ρ^d` with
  `ρ < 0.655759` fails at every `d = 6m`.
- **No independent-set obstruction can come from `eff` alone**: the admissible
  `eff`-range is `[1/√M, 1]` for all indicators, and explicit large independent sets
  attain the maximal value 1 at every exponential scale `343^{1/5}`.

### Theorem 4 (bispectrum structure; linear triple-correlation collapse) — proved identities + Bucket-27 citation
With `ω = e^{-2πi/7}`, `C(e,f) = Σ_v x(v)x(v+e)x(v+f)` and
`B(α,β) = x̂(α)x̂(β) conj(x̂(α+β))`:

1. `Σ_{e,f} C(e,f) ω^{α·e+β·f} = B(α,β)` (2D Fourier pair);
2. `Σ_{α,β} B(α,β) = 7^{2d} C(0,0) = S3 = 7^{2d} M`, and `B(α,0) = M|x̂(α)|²`;
3. for independent `I`: `C(e,f) = 0` whenever `e ∈ S₀`, `f ∈ S₀`, or `f−e ∈ S₀`,
   where `S₀ = {0,±1}^d \ {0}`; in particular the autocorrelation diagonal `C(e,0) = r(e)`
   vanishes on `S₀`;
4. `B_{I×J}((α,α'),(β,β')) = B_I(α,β) B_J(α',β')` (product multiplicativity);
5. **Linear/PSD collapse:** every linear inequality in the translation-averaged triple
   correlations `C(e,f)` is a constraint in the 3-point Terwilliger/Lasserre-2 moment
   hierarchy. Bucket 27 (`exp129`–`exp130`) proves
   `ϑ₃(C₇^{⊠d})/ϑ(C₇)^d ≥ 1 − O((3/7)^d) → 1`, i.e. for every fixed level `k`
   `lim ϑ_k(C₇^{⊠d})^{1/d} = ϑ(C₇)`. Hence **no all-d obstruction below `ϑ(C₇)` can be
   obtained from linear/PSD inequalities in triple correlations**.
   Nonlinear invariants (`eff`, `‖B‖` ratios) are killed by Theorems 1–3 above.

Also: the principal-only diagonal slice sum is `7^d M²`, whose share of `S3` is
`M/7^d` (0.044981 at d4, 0.021836 at d5, 0.009503 at d6 M1118, 0.004476 at d7 M3686).

## 4. Corrected-benchmark evaluation (d4 108, d5 367, d6 **1118**, d7 3670/3686)

Inputs verified independent (0 adjacent pairs, Parseval residual 0) with pinned sha256
in `output.json`; d6 uses the corrected `M=1118` records (SYNC_01 E3), old `M=1109`
reported only as reference.

| code | d | M | S3 = 7^{2d}M (exact) | S3 rel. res. | S3_abs | surplus S3_abs/S3 | eff |
|---|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | 622,598,508 | 1.91e-16 | 1.769715e9 | 2.8425x | **0.3518071697** |
| M367_d5 | 5 | 367 | 103,668,416,383 | 2.94e-16 | 4.307710e11 | 4.1553x | **0.2406578101** |
| M1118_d6_stage25 | 6 | 1118 | 15,474,559,090,718 | 3.79e-16 | 1.946051e14 | 12.5758x | **0.0795177356** |
| M1118_d6_cycle2 | 6 | 1118 | 15,474,559,090,718 | 5.05e-16 | 1.937917e14 | 12.5232x | **0.0798514860** |
| M1109_d6_old (ref) | 6 | 1109 | 15,349,987,505,909 | 3.82e-16 | 1.386404e14 | 9.0320x | 0.1107180052 |
| M3670_d7 | 7 | 3670 | 2,489,078,677,355,830 | 4.02e-16 | 1.489314e16 | 5.9834x | 0.1671292172 |
| M3686_d7 | 7 | 3686 | 2,499,930,246,521,414 | 6.00e-16 | 2.639455e16 | 10.5581x | **0.0947138843** |

Corrected candidate margin `phase_coherence_eff(d) = min over codes at d of eff`:
**d4 = 0.3518071697, d5 = 0.2406578101, d6 = 0.0795177356, d7 = 0.0947138843**.
Baselines `(3/7)^d` = 0.03373594, 0.01445826, 0.00619640, 0.00265560; ratios
10.43, 16.65, 12.83, 35.67 — all beat the weak Species-1 inequality numerically.
**d6 correction:** old M=1109 eff 0.11071801 → new M=1118 canonical eff 0.07951774
(−28.18%); second M=1118 code gives 0.07985149; surplus rises 9.03x → 12.58x.

**Packaging:** NOT packaged as a candidate (`is_candidate: false`, `gate_passed: false`).
The metric is the closed Round-1 Bucket-22 raw phase-frustration diagnostic; it would
pass the weak Species-1 numeric inequalities vacuously, but it is killed (not a
survivor, not an all-d theorem). Values recorded for the lead's corrected table only.

### Bispectrum signatures on the corrected benchmark (float64 numerical)

| code | eff | ‖B‖₁/‖B‖₂ | effective support ‖B‖₁²/‖B‖₂² | signed B≥1 shares k=0,1,2,3 | abs B≥1 shares k=0,1,2,3 | nonprin-only eff |
|---|---:|---:|---:|---|---|---:|
| M108_d4 | 0.351807 | 246.63 | 6.082663e4 | .011, .008, .285, .696 | .005, .045, .329, .620 | 0.320517 |
| M367_d5 | 0.240658 | 1038.47 | 1.078429e6 | .004, .008, .213, .775 | .002, .026, .259, .714 | 0.228675 |
| M1118_d6 | 0.079518 | 21420.41 | 4.588338e8 | .0014, .0060, .1487, .8439 | .0006, .0159, .2012, .7823 | 0.077440 |
| M3670_d7 | 0.167129 | 13700.06 | 1.876918e8 | .0003, .0006, .0634, .9357 | .0001, .0026, .0948, .9025 | 0.165270 |
| M3686_d7 | 0.094714 | 35827.41 | 1.283603e9 | .0004, .0011, .0713, .9273 | .0001, .0048, .1192, .8758 | 0.093565 |

`k` = number of arguments among `(a,b,c)` in `B_{≥1}` (signed shares sum to 1;
abs shares sum to 1; decomposition residuals ≤6.4e-16). The signed cubic correlation is
dominated by `k=3` (all three modes outside `B₀`, 69.6%→92.7%), mirroring the
Bucket-22 observation that raw phase coherence is carried by high-frequency modes and
does not decay; the bispectrum remains delocalized (`‖B‖₁/‖B‖₂` grows exponentially).

## 5. What is proved vs numerical vs killed

- **Proved (written proof):** Theorems 1–3 (exact identity `S3=7^{2d}M`, bounds
  `1/√M ≤ eff ≤ 1`, product multiplicativity, subgroup saturation `eff=1`), plus the
  bispectrum Fourier-pair identity and independence zero pattern in Theorem 4.
- **Verified exact combinatorics:** each linear witness set is exactly the `F₇` row-span
  of its stored generator matrix (`k=2..4`), size `7^k`, and has 0 adjacent pairs by
  exact rounded autocorrelation; `eff = 1.0` to float64 (deviation <1e-12).
- **Numerical (float64 FFT):** all benchmark `eff`, residuals, bispectrum aggregate
  diagnostics, corrected d6 values. Finite-level only.
- **Killed:** (i) raw Bucket-22 phase-frustration bound `eff ≤ (3/7)^d` (false at
  d=4..7 and for all d by subgroup tensor powers); (ii) any all-d exponential-decay
  bound `eff ≤ ρ^d`, `ρ<1`, for dense/rate-≤3.214096 independent sets; (iii) any
  all-d obstruction from linear/PSD triple-correlation inequalities (Bucket-27
  fixed-level kill).
- **Not claimed:** no Θ(C₇) upper bound, no new spectral point, no corridor movement.

## 6. Prior art / bucket links

- **Bucket 22** (map): naive 3-point `S₃/S_{3,abs}` efficiency closed because
  `S_{3,abs}` outgrows `S₃`. Here the identity `S₃=7^{2d}M` and the explicit subgroup
  family `eff=1` give the exact all-d kill.
- **Bucket 27** (`exp129`–`exp130`): fixed-level Terwilliger/Lasserre-`k` hierarchy
  asymptotically tight at `ϑ(C₇)^d`; closes linear/PSD triple-correlation constraints.
- **Bucket 12**: additive energy/`U²` (4-point `|x̂|⁴`) closed; bispectrum `L₂` is the
  same 4-point spectral invariant.
- **Bucket 18**: Bohr/heavy-mode statistics are finite record diagnostics only.
- **SYNC_01 E3**: corrected d=6 benchmark M=1118 (replaces M=1109); M=1118 canonical
  file `runs/round1/pod4_witness/data/d6_stage25_1118.txt`.
- **APPEND_01 R1** (F₇-linear subspace counterexamples): the linear witness codes
  `d5_k3_343`, `d7_k4_2401`, `d8_k4_2401` are precisely the structures that make
  `eff = 1` here; extended to an all-d tensor-power counterexample family.
- Round-1 `P3-PHASE-KILL` (Bucket 22 diagnostic on the old benchmark) is subsumed by
  the corrected table above.

## 7. Files

- `script.py` — standalone runnable computation (stdlib + NumPy only; ~12 s).
- `output.json` — exact captured stdout (pure JSON; sha256 in submission).
- `submission.json` — machine-readable submission (`all_d_proof_status` honest).
- `README.md` — this file.
- `stderr.log` — progress messages only.

Falsifier (all-d claims): a counterexample to Theorem 1 is any 0/1 set with
`|S3 − 7^{2d}M|/(7^{2d}M) > 1e-6`; to Theorem 2 any indicator with `eff < 1/√M − 1e-12`
or `eff > 1+1e-12`; to the subgroup family any stored linear witness that is not an
`F₇` row-span or has a nonzero adjacent pair; to the kill any verified independent set
of rate `c>3.214096` (or any d with a contradicted bound).


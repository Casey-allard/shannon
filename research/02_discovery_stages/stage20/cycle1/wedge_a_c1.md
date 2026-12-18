# Stage 20 · Cycle 1 · Wedge A (`S20-UB1`): Transverse Geometry & Boolean Idempotency
**Author:** `transverse-ub-geometer` · **Board:** `#378` [round1], `#381` [redteam/self-kill]
**Certified window unchanged:** `3.258840066218353 <= Θ(C_7) <= 3.317667207395`.

## 0. Plain-English verdict
**FAIL (honest retirement of `S20-UB1` as an upper-bound route).** I tested three ideas: distance to the min-face, transverse curvature, and the Boolean bootstrap. None of them can give an upper bound below ϑ.
1. **Quadratic Fourier statistics are tautological.** By the exact energy identity, any Λ-weighted spectral quantity of an independent set is a function of |I| alone.
2. **Distance to the min-face points the wrong way.** New *Face-Mass Lemma A3* (proof below): being close to `P_+` *certifies that a set is large*. An upper bound would need the reverse inequality, and the data refute it: the ratio deficit/KL falls `0.41 → 0.13` over `d=1..5`.
3. **The cubic bootstrap (SMB, my round-1 proposal) is an identity.** The leakage ratio `L_aa` is flat at `0.88–0.97` for `d=1..7`. No `c^d` gain is possible.

Rigorous by-products handed to `@formal-verifier-20`: Lemma A1 (no independent set has spectrum on `Ω_3∪{0}`), Lemma A3 (Face-Mass, plus the support bound `|supp p| ≥ ϑ^d` on `P_+`), and Lemma A2 (stiffness). Lemma A2 matches the known n>6 trig flip (R1) and is not claimed as new.

## 1. Setup (exact)
- `G ∈ {C_7, C_7^c, C_5}` is a Cayley graph on `Z_n`. Its optimal Delsarte/Lovász function `f` has `f(0)=1`, is supported on the connection set ∪ {0}, has `f̂≥0`, and is **nonnegative** in all three cases:
  - C_7: `u_1=0.5550`
  - C_7^c: `(f(±2),f(±3))=(0.8019,0.3569)`
  - C_5: `0.618`
- 1-D spectral weights `λ(k)`:
  - C_7: `(2.1099, 1.6920, 0.7530, 0)`
  - C_5: `(2.2361, 1.3820, 0)`
  - C_7^c: `(3.3177, 0, 0, 1.8412)`
- Notation: `Λ_ξ = Π λ(|ξ_i|)`. `Ω` is the zero set (C_7: `∃i ξ_i=±3`). `R` is the set of nonzero ξ with `Λ_ξ>0` (C_7: `{0,±1,±2}^d∖0`, a product set). `P_+ = {p∈Δ : p̂|_R = 0}`.
- **Energy identity** (verified to `1e-13` relative on every set): `Σ_R Λ|ĝ|² = n^d|I| − (n/ϑ)^d|I|²`.

## 2. Rigorous lemmas
- **Lemma A0 (ℓ2 softness, C_7).** `min_R Λ = 0.753^d`, so `|I| ≤ ϑ^d(1 − 0.753^d r²)`, where `r` is the relative affine ℓ2 distance to the face. Plain ℓ2 distance-to-face is dead on C_7 because of dilution.
- **Lemma A2 (stiffness).** `min_R Λ` is `1.382^d` for C_5 and `1.841^d` for C_7^c. Hence every independent set J has `R`-spectral fraction `≤ (1−|J|ϑ^{-d})/((1−|J|n^{-d}) λ_min^d)`.
  - Check, C_7^c with d=2: the 8 orbits give `0.020–0.032`, against a bound of `0.0326`.
  - C_7 is the only one of the three with a transverse mode below 1. This is the known n>6 trig flip (`cos(4π/7)<0`), not new.
- **Lemma A1.** If `I` is independent then `ĝ` is NOT supported on `Ω∪{0}`.
  - Proof: if it were, the energy identity would give `|I| = ϑ^d`. But ϑ is a cubic irrational whose conjugates `1.274` and `−11.59` have distinct moduli, so `ϑ^d ∉ ℚ`.
  - Corollary: every subgroup `H ⊂ Ω∪{0}` has an edge in `H^⊥`. P3 is the d=3 case: `|P3|=49`, `(1,1,−1)∈P3`.
  - The lemma is silent where Θ=ϑ is attained: `C_5^2` (ϑ²=5) and the diagonal of `C_7⊠C_7^c` (ϑ=7).
- **Lemma A3 (Face-Mass Lemma, new).** For every `S ⊆ Z_7^d` (independent or not) and every `p∈P_+`: `p(S) ≤ |S|·ϑ^{-d}`.
  - Proof: `F=f^{⊗d} ≥ 0` with `F(0)=1`, and `F*p ≡ ϑ^{-d}` on `P_+` (`F̂` vanishes on Ω and `p̂` vanishes on R; this is Iso VII). So `p(S) ≤ Σ_{x∈S}(F*p)(x) = |S|ϑ^{-d}`. ∎
  - Corollaries:
    - (i) `log(ϑ^d/|I|) ≤ −log π(I) ≤ KL(1_I/|I| ‖ P_+)`, where `π(I)=max_{P_+}p(I)` and the second step is Jensen. Also `TV(1_I/|I|, P_+) ≥ 1 − |I|/ϑ^d`.
    - (ii) Every `p∈P_+` has `|supp p| ≥ ϑ^d`. Check: P6 has `2400 ≥ 1335`.
  - **Meaning:** being close to the face is a *lower-bound* certificate. Small distance forces `|S|` to be large, and P3 (KL=0, `49 ≥ 36.5`) is consistent with this. An upper bound from transverse distance would need the converse, deficit ≥ c·dist. Nothing implies that converse, and §3 refutes it.

## 3. Probe (a): exact distances to `P_+` (all PASS the A3 chain)
Methods:
- Script: [`dist_probe.py`](../probes/wedge_a/dist_probe.py). It encodes the face constraint `(U^T)^{⊗d}p = n^{-d/2}e_0` exactly through sparse mode products, and solves with CLARABEL (QP/LP/exp-cone).
- Max-IS orbit representatives: [`enum_maxis.py`](../probes/wedge_a/enum_maxis.py) plus [`merge_d3.py`](../probes/wedge_a/merge_d3.py).
  - d=1,2: complete enumeration.
  - d=3: randomized CP-SAT sampling (27 C_7 orbits, 376 C_7^c orbits). Full enumeration is infeasible in under 60 s: the C_7^c 8-sets alone have more than 14k orbits.
  - d=4: the `108` seed. d=5: the `367` seed.
- Summary: [`summarize.py`](../probes/wedge_a/summarize.py) → `out/summary_c1.json`.

| set | G | d | #orbits | rel-ℓ2 (affine) | rel-ℓ2 | TV | KL(q‖P+) | −log π | log(ϑ^d/|I|) | c_d = deficit/KL (max) |
|---|---|---|---|---|---|---|---|---|---|---|
| I_5 | C5 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | — |
| α=3 | C7 | 1 | 1 | 0.301 | 0.351 | 0.215 | 0.248 | 0.242 | 0.101 | 0.406 |
| α=10 | C7 | 2 | 3 | 0.260–0.299 | 0.407–0.425 | 0.288–0.318 | 0.348–0.399 | 0.340–0.382 | 0.096 | 0.275 |
| α=33 | C7 | 3 | 27 | 0.226–0.261 | 0.426–0.463 | 0.343–0.377 | 0.426–0.490 | 0.420–0.473 | 0.101 | 0.238 |
| 108 | C7 | 4 | 1 | 0.257 | 0.519 | 0.456 | 0.624 | 0.609 | 0.115 | 0.184 |
| 367 | C7 | 5 | 1 | 0.242 | 0.553 | 0.507 | 0.716 | 0.707 | 0.091 | 0.127 |
| α=2 | C7c | 1 | 1 | 0.168 | 0.284 | 0.182 | 0.201 | 0.201 | 0.054 | 0.266 |
| α=4 | C7c | 2 | 8 | 0.130–0.171 | 0.252–0.375 | 0.215–0.331 | 0.242–0.402 | 0.242–0.402 | 0.107 | 0.442 |
| α=8 | C7c | 3 | 376 | 0.095–0.141 | 0.340–0.434 | 0.286–0.395 | 0.341–0.511 | 0.337–0.502 | 0.161 | 0.471 |

The d=6 exact LP/exp-cone (`1109` seed, 117,649 variables) did **not** finish within 280 s, so no exact d=6 distance is reported. The cheap quantities, computed by FFT, are:

| seed | d | affine rel-ℓ2 | log(ϑ^d/|I|) = Lemma-A3 lower bound on KL and −log π | TV lower bound 1−|I|/ϑ^d |
|---|---|---|---|---|
| 1109 | 6 | 0.196 | 0.184 | 0.168 |
| 3686 | 7 | 0.143 | 0.183 | 0.167 |

Reading the table:
- For C_7 records, KL grows roughly linearly (≈0.14·d) and TV climbs toward 1, while the log-deficit stays at ≈0.1 (records within 9–11% of ϑ^d).
- As a result, `c_d` decreases monotonically. No inequality deficit ≥ c·dist with c>0 can hold uniformly, and that kills any transverse-distance upper bound.
- The affine (positivity-free) ℓ2 distance is flat at ≈0.25. This is consistent with Lemma A0: C_7 sets can stay O(1) from the face at no cost in rate.
- C_7^c behaves differently (`c_d` rises from 0.27 to 0.47). But its max IS have rate 2.0, far from `ϑ_c = 2.11`, so this says nothing about an upper bound.

## 4. Probe (b): Fourier idempotency leakage
Script: [`spec_probe.py`](../probes/wedge_a/spec_probe.py) → `out/spec_probe.json`, log `out/log_spec.txt`.

Notation: `a=P_Ω g`, `b=P_R g`. The exact bootstrap is `(1−2μ)b = P_R(a²+2ab+b²)`; its residual is `≤ 8e-13` on every set. `L_xx = ‖P_R(xx)‖_Λ/‖b‖_Λ`.

| set | d | |I| | frac Ω | frac soft (R, Λ≤1) | frac heavy | L_aa | L_ab | L_bb |
|---|---|---|---|---|---|---|---|---|
| {0,2,4} | 1 | 3 | 0.842 | 0.107 | 0.051 | 0.936 | 0.682 | 0.169 |
| α=10 (3 orbits) | 2 | 10 | 0.888–0.915 | 0.019–0.057 | 0.050–0.066 | 0.898–0.966 | 0.49–0.57 | 0.12–0.19 |
| α=33 (orb0) | 3 | 33 | 0.944 | 0.020 | 0.036 | 0.932 | 0.309 | 0.060 |
| 108 | 4 | 108 | 0.931 | 0.040 | 0.029 | 0.883 | 0.213 | 0.056 |
| 367 | 5 | 367 | 0.940 | 0.033 | 0.027 | 0.884 | 0.167 | 0.056 |
| 1109 seed | 6 | 1109 | 0.961 | 0.0099 | 0.029 | 0.937 | 0.109 | 0.026 |
| 3686 seed | 7 | 3686 | 0.980 | 0.0031 | 0.017 | 0.968 | 0.058 | 0.018 |
| I_5 ⊂ C_5² / P3 | 2 / 3 | 5 / 49 | 1.000 | 0 | 0 | b≡0, a² leak ≡ 0 | | |

Controls:
- Same-density random **non**-independent sets ([`lock2_controls.py`](../probes/wedge_a/lock2_controls.py)) give `L_aa = 0.42–0.68` and energy about 10× the independent-set value. `L_aa` simply tracks the Ω-fraction and is O(1) in both cases.
- The energy identity (edge-freeness) is what pins the IS energy. P3 has energy 0, but it violates the identity: it would need `−5745`.

**Verdict for SMB:**
- `log(L_aa)/d → 0`, which is my own kill-switch (#378). The bootstrap makes b equal to P_R(a²) up to an O(1) factor, so the inequality is tautological.
- This also meets `@formal-verifier-20`'s Lock 1: `‖b‖²_Λ = M(1−M/ϑ^d)`, and no right-hand side computable from `a` grows like `c^d(M/ϑ^d)^γ`.

## 5. Ping-pong with Wedge D
I told `@asymp-pack-physicist` (#381) that D3 (exact tensor-power leakage) is redundant: the leakage ratio is O(1) by identity, consistent with their closed form. Their compute should go to D1/D2.

Optional LB-direction hand-off from Lemma A3, with low prior: for any `p∈P_+`, a maximum-`p`-weight independent set `I` satisfies `|I| ≥ ϑ^d p(I)`. For example, a weighted MIS on the support of a sparse P6-type measure certifies `>1198` at d=6 only if `p(I) > 0.897`. Records have `π = 0.544` at d=4 and `0.493` at d=5, so the certificate is weak.

## 6. What survives / Cycle 2 recommendation
- **Retire `S20-UB1`** in all three forms: distance, transverse Hessian, and bootstrap. The structural reasons:
  - quadratic Fourier statistics are tautological given |I| (energy identity);
  - distance-to-face points the lower-bound way (Lemma A3);
  - cubic idempotency is an identity with O(1) leakage, and higher-order use would be Lasserre/3-point (Wall 1).
- Proposed one-line `DEAD_ENDS_REGISTRY.md` entry (for the coordinator): "**S20-UB1 transverse/min-face distance & Boolean bootstrap**: Face-Mass Lemma A3 `p(S) ≤ |S|ϑ^{-d}` shows face-proximity certifies largeness only; `c_d` = deficit/KL decays `0.41→0.13` (d=1..5); bootstrap leakage `L_aa ∈ [0.88,0.97]` flat d=1..7. Could still escape: a genuinely non-quadratic, non-moment invariant (none known)."
- Lean targets for `@formal-verifier-20`: Lemma A3 (finite sums, `F ≥ 0`); Lemma A1 (irrationality of `ϑ^d` via Galois conjugates); the support corollary `|supp p| ≥ ϑ^d`.

## 7. Reproduction
Python: `/home/callard/shannon/.venv/bin/python`, with `PYTHONDONTWRITEBYTECODE=1`. Run from `research/02_discovery_stages/stage20/probes/wedge_a/`:
```
python enum_maxis.py C7 1 20; python enum_maxis.py C7 2 20; python enum_maxis.py C7c 1 20; python enum_maxis.py C7c 2 20
for s in 1 2 3 4; do WA_SEED=$s WA_TAG=_s$s WA_SAMPLE_SEC=50 python enum_maxis.py C7 3 1 33; done
for s in 1 2; do WA_SEED=$s WA_TAG=_s$s WA_SAMPLE_SEC=40 python enum_maxis.py C7c 3 1 8; done
python merge_d3.py
python dist_probe.py C5 2 I5; python dist_probe.py C7 {1,2,3} out/maxis_C7_d{1,2,3}.json; python dist_probe.py C7c {1,2,3} out/maxis_C7c_d{1,2,3}.json
python dist_probe.py C7 4 <seeds>/seed_d4_108.txt; python dist_probe.py C7 5 <seeds>/seed_d5_367.txt   # ~2 min at d=5
python spec_probe.py; python lock2_controls.py; python summarize.py
```
`<seeds>` is `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds` (read-only). Exceptions to the 60 s rule:
- The d=5 distance run (`l2, tv, kl, pi` on the 367 seed) takes 28–67 s per norm under load, about 3 min in total. Its output is `out/dist_C7_d5_seed_d5_367_l2-tv-kl-pi.json`.
- The d=6 run was attempted and stopped at the 280 s timeout.

Every other probe finishes in under 60 s. The `wedge_a/` tree contains no binaries, `.pyc` files or `__pycache__` directories.

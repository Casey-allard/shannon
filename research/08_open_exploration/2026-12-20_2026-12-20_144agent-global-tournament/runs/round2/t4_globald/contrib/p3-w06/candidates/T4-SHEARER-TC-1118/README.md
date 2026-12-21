# p3-w06 — T-4: All-d entropy–Shearer theorem attempt (Shearer–Bregman total-correlation gap)

**Agent:** `p3-w06` · **Pod:** `pod3_globald` · **Workstream:** `t4_globald` · **Round:** 2
**Status:** `numerical` (exact all-d identity and counterexample are proved; finite-level values are float64)
**Candidate:** `T4-SHEARER-TC-1118` · `is_candidate: true` · **gate v7: PASSED, 21/21 checks** (finite-level gate-only, NOT a proof)
**All-d proof status:** exact cube-injection / Shearer total-correlation identity **proved for all d and all independent sets**; desired all-d obstruction **NOT proved**; universal positive lower bound on `TC/d` **refuted exactly** by product codes. **No Θ(C₇) bound or corridor movement is claimed.**

Artifacts: `script.py`, `output.json` (exact captured stdout), `submission.json`, `prior_art_queries.json`, `README.md`, and candidate directory `candidates/T4-SHEARER-TC-1118/{manifest.json,evaluate.py,output.json,gate_result.json,README.md}`.

## 1. Object and exact all-d theorem proved

Let `I ⊂ Z_7^d` be an independent set of `C_7^{⊠d}` (no two distinct points differ by a vector in `{0,±1}^d`), `M=|I|`. Let `X` be uniform on `I`, let `V` be uniform on `{0,1}^d` independent of `X`, and set

`U = X − V  (mod 7)`.

### 1.1 Cube injection (2^d-clique constraint used exactly)

The map `(x,v) ↦ x−v` is **injective** on `I × {0,1}^d`: if `x−v = x'−v'` with `x≠x'` in `I`, then `x−x' = v−v' ∈ {0,±1}^d \ {0}`, which would make `x,x'` adjacent in `C_7^{⊠d}`, a contradiction. Hence `U` is uniform on the set `I − {0,1}^d` of size `2^d M`, and

`H(U) = log M + d log 2`   (natural logs throughout).

This is the entropy form of the `2^d`-clique covering bound `M ≤ (7/2)^d`.

### 1.2 Exact Shearer total-correlation identity (valid for every I and every d)

Shearer subadditivity gives `H(U) ≤ Σ_i H(U_i)`. Define the total correlation (a KL/Bregman divergence)

`TC(U) := Σ_i H(U_i) − H(U) = D_KL(q_U ‖ ⊗_i q_{U_i}) ≥ 0`,   `τ_d(I) := TC(U)/d`.

Then **exactly**

`log M = Σ_i H(U_i) − d log 2 − TC(U)`.

Since each `U_i` lives on 7 points, `H(U_i) ≤ log 7`, so

`log M ≤ d (log(7/2) − τ_d(I))`,     equivalently     `M^{1/d} ≤ (7/2) e^{−τ_d(I)}`.

Moreover `τ_d(I) = [log(7/2) − log(M)/d] + [(1/d)Σ_i H(U_i) − log 7] = clique_deficit(d) − (1/d)Σ_i (log 7 − H(U_i)) ≤ log(7/(2 M^{1/d}))`.

The coordinate marginals are computable from `I` alone: with `n_i(t)=#{x∈I : x_i=t}`, `q_{U_i}(u) = (n_i(u)+n_i(u+1))/(2M)` for `u∈Z_7` (because `V_i∈{0,1}`).

### 1.3 Global Fourier form of the same constraint

With `u = 1_{I−{0,1}^d}` and unnormalised DFTs,
`û(χ) = x̂(χ) ∏_j (1 + e^{2πiχ_j/7})`, so `|û(χ)|² = |x̂(χ)|² ∏_j 4cos²(πχ_j/7)`. Parseval for the 0/1 indicator `u` (support size `2^d M`) gives the exact weighted identity

`Σ_{χ∈Z_7^d} |x̂(χ)|² ∏_{j=1}^d 4 cos²(πχ_j/7) = 7^d · 2^d · M`.

This was checked on all five canonical codes (relative residual `≤3.4e-16`; unweighted Parseval ratio `1.0`). It is an identity automatically satisfied by every independent code; it involves all `7^d` frequencies, while `TC(U)` depends only on the `d` one-coordinate marginals. The identity does not imply a lower bound on `TC`.

### 1.4 What an all-d obstruction would require

If for every independent set `I` with `M^{1/d} ≥ ϑ(C₇)−ε` one had a lower bound

`τ_d(I) ≥ c > c_* := log(7/(2ϑ(C₇))) = 0.05350108091530977`,

then `M^{1/d} ≤ (7/2)e^{−c} < ϑ(C₇)`, giving the all-d upper bound. **This is the missing step.**

## 2. Exact gap and counterexample to the universal strengthening

- Shearer's inequality proves only `τ_d(I) ≥ 0`. There is no quantitative lower bound on `TC(U)/d` from the `2^d`-clique injection, Bregman chain rule, or Fourier identity.
- **Any universal positive lower bound over all nonempty independent sets is false.** Take the product code

  `I = A^d`, `A = {0,2,4} ⊂ Z_7` (independent in `C₇`: differences are `±2,±3`, never `±1`).

  `I` is an independent set of size `M = 3^d` in `C_7^{⊠d}` for every `d` (verified exactly by all `3^d` shift checks for `d=4..7`). Here `X_i` are iid uniform on `A` and `V_i` iid Bernoulli, so `U_i = X_i−V_i` are iid uniform on `A ∪ (A−1) = {0,1,2,3,4,6}` (6 values). Thus `H(U_i)=log 6` for each `i`, `H(U)=d log 6 = d log 2 + log 3^d`, and

  `TC(U)=Σ_i H(U_i)−H(U)=d log 6−d log 6=0`,   `τ_d(I)=0` exactly for every `d`.

  Numerically the product-code residual is `|τ| ≤ 3.0e-16` for `d=4..7`. The singleton `I={0}` likewise has `U=−V` product Bernoulli and `TC=0`.
- Therefore a positive `τ` lower bound can only be a **capacity-regime / size-restricted** statement, not a universal one. The `2^d`-clique injection is already tight for the largest allowed cube shape (`D−D ⊆ {0,±1}^d` forces `|D|≤2^d`), so the elementary clique/Shearer route cannot produce it. Proving a capacity-regime lower bound `τ_d > c_*` is the exact open gap; the records below clear `c_*` only because their `M^{1/d}≈3.22 < ϑ(C₇)≈3.3177`, so their `clique_deficit ≈0.072–0.083` is still above `c_*`.

## 3. Corrected benchmark evaluation (d4=108, d5=367, d6=1118, d7=3670/3686)

All five codes loaded from the stored coordinate files; exact shift-independence verified for each. `d=6` uses the corrected `M=1118` (`runs/round1/pod4_witness/data/d6_stage25_1118.txt`, leading `#` comment skipped; SYNC_01 E3 / p3-w01 benchmark).

| code | d | M | Σᵢ H(Uᵢ) | H(U)=log M+d log2 | TC(U) | **τ_d=TC/d** | clique_deficit/d | τ>c_* | Fourier identity rel. resid. |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| `M108_d4` | 4 | 108 | 7.783232012228398 | 7.4547199493640015 | 0.32851206286439627 | **0.08212801571609907** | 0.08223016171431308 | yes | 0.0 |
| `M367_d5` | 5 | 367 | 9.728778799383447 | 9.371097750854297 | 0.35768104852914995 | **0.07153620970583** | 0.07169059888445384 | yes | −3.0197699661454754e-16 |
| **`M1118_d6`** | 6 | **1118** | 11.671313700847923 | 11.178179737074716 | 0.4931339637732073 | **0.08218899396220121** | 0.08288019287619397 | yes | −3.398688201100095e-16 |
| `M3670_d7` | 7 | 3670 | 13.604188524782453 | 13.059977204968234 | 0.5442113198142184 | **0.07774447425917407** | 0.08019911977413718 | yes | −1.577675737414779e-16 |
| `M3686_d7` | 7 | 3686 | 13.606871494624775 | 13.064327402149384 | 0.5425440924753904 | **0.07750629892505577** | 0.07957766303397262 | yes | −1.5708274433836784e-16 |

`c_* = log(7/(2ϑ(C₇))) = 0.05350108091530977`. All five records have `τ_d > c_*` (ratios 1.34–1.54), but this is a finite-level observation on lower-bound codes, **not** a proof that all capacity-scale independent sets satisfy it. It is also consistent with the identity's upper bound `τ_d ≤ clique_deficit`.

### Gate v7 margin table

Reported margin at dimension `d` = minimum `τ_d(I)` over the canonical codes at that `d` (d=7 uses `M3686_d7`).

| d | margin τ_d | frozen baseline (3/7)^d | excess | ratio | gate v7 |
|---|---:|---:|---:|---:|---|
| 4 | 0.08212801571609907 | 0.033735943356934604 | 0.04839207235916446 | 2.4344 | finite value present (advisory) |
| 5 | 0.07153620970583 | 0.014458261438686257 | 0.05707794826714374 | 4.9478 | **PASS** |
| 6 | 0.08218899396220121 | 0.0061963977594369675 | 0.07599259620276424 | 13.2640 | **PASS** |
| 7 | 0.07750629892505577 | 0.0026555990397587 | 0.07485069988529707 | 29.1860 | **PASS** |

Candidate directory: `candidates/T4-SHEARER-TC-1118/` (manifest, standalone `evaluate.py`, exact `output.json`, `gate_result.json`). Frozen verifier `checks/verify_candidate.py`: `gate_version = 2026-12-20-v7`, `passed = true`, `failed_checks = []`, 21/21 checks pass, evaluator exit 0, runtime `0.227749 s`. **This gate pass is only a finite-level filter.** `τ_d` is an O(1) per-coordinate entropy diagnostic; beating the exponentially decaying `(3/7)^d` baseline is the rescaling artifact flagged in p3-w12's Round-2 audit, not evidence of an all-d obstruction. No Θ(C₇) bound is claimed.

## 4. What is proved, what is numerical, what is not claimed

- **Proved (written, all-d):** cube-injection injectivity (`|I−{0,1}^d|=2^d M`, `H(U)=log M+d log2`); the exact Shearer total-correlation identity `log M = Σ H(U_i)−d log2−TC(U)` and hence `log M ≤ d(log(7/2)−τ_d)`; the equivalence `TC(U)=KL(q_U‖⊗_i q_{U_i})≥0`; the weighted Fourier–Parseval identity; the product-code counterexample `I={0,2,4}^d` with `τ_d=0` for every `d`, refuting any universal positive lower bound on `τ_d`.
- **Finite-level numerical (float64):** coordinate entropies `H(U_i)`, `TC`, `τ_d`, weighted-Parseval residuals on the five canonical codes. Integers/sizes/independence of record codes and product codes were checked exactly.
- **Not claimed:** no all-d obstruction / no Θ(C₇) upper or lower bound / no corridor movement / no proof of a capacity-regime `TC` lower bound / no proof that the records are extremal. The candidate is a gate-only numerical diagnostic; `all_d_proof_status` is explicitly incomplete. The strengthened universal lower bound is false, and the capacity-regime version remains the exact gap.

## 5. Prior art, closed buckets, and T-4 coordination

- **Closest closed buckets:** Bucket 7 (Entropic / Chain-Rule / Non-Shannon; closed because classical-channel and non-Shannon entropy bounds collapse to `7/2`) and Bucket 18 (record-code/Bohr diagnostics). This is not a re-proposal of classical-channel capacity, fixed-level Lasserre, Hilbert/PSD, rank, RLT/Shor, or tensor-functor engines. It is a new exact Shearer total-correlation identity + explicit gap analysis; no bound is claimed.
- **Read-only prior-art queries** (recorded with hits in `prior_art_queries.json`): `Shearer entropy inequality independent sets strong product C7`; `entropy chain rule independent set graph power C7 strong product`; `Bregman divergence total correlation independent set probability`; `entropy bound Shannon capacity strong product odd cycle`; `2^d clique constraints entropy independent set Z_7^d`; `cube injection difference set independent set entropy bound`. `scripts/archive_search.py` was imported with the local `memory/ARCHIVE_INDEX.sqlite` opened `mode=ro&immutable=1` (its hardcoded `/home/callard/shannon` sync path does not exist on this host); no index writes.
- **T-4 inputs read:** `ROUND2_BRIEF.md` T-4, `COMMON_BRIEF.md` gate v7, `SYNC_01.md` §1/§3 (E3 `d6 M=1118`), and T-4 teammate outputs p3-w01 (corrected benchmark), p3-w02 (Fourier/entropy diagnostics), p3-w03 (route triage), p3-w12 (scaling audit). Independent derivation and implementation here; no imports of teammate code.

## 6. Reproduction and artifacts

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
# candidate evaluator (<1 s):
cd candidates/T4-SHEARER-TC-1118
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py > output.json
cd <campaign-root>
python3 -B -W error checks/verify_candidate.py --manifest <...>/candidates/T4-SHEARER-TC-1118/manifest.json --json-out <...>/candidates/T4-SHEARER-TC-1118/gate_result.json
```

`script.py` runtime ≈ 33 s (dominated by exact shift-independence checks of the 3670/3686 codes and product codes); candidate `evaluate.py` runtime ≈ 0.2 s under the verifier; both exit 0, stderr empty under `-W error`; no `__pycache__`/binaries. `submission.json` contains exact values, falsifier, `all_d_proof_status`, and `closed_bucket_check`.

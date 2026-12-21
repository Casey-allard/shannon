# p3-w20 — Round 2 / T-4 independent zero-shared-code adversarial audit

**Agent:** `p3-w20` · **Pod:** `pod3_globald` · **Workstream:** `t4_globald` (T-4, ORD-8) · **Tree:** `c5f2cc0dd3e255de`
**Status:** `computer-assisted (exact arithmetic)` for coordinate/uniqueness/adjacency/autocorrelation-integrality checks; `numerical` for FFT maxima/masses. **Finite-level only; no Θ(C₇) bound.**

Deliverables in this directory: `script.py` (standalone; stdlib + numpy, optional scipy; **no imports** of other agents' code, `seed_io.py`, `gate_harness.py`, or any candidate evaluator), `output.json` (`passed: true`, `failures: []`), `stdout.txt` / `stderr.txt` (exact captured run; stderr empty, exit 0), `submission.json`, plus `candidate_audit/` holding the three fresh gate results produced during the audit.

Reproduce (from any directory):

```bash
cd "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t4_globald/contrib/p3-w20/script.py
```

---

## 1. Corrected d=6 M=1118 records + unchanged records (exact audit)

Inputs read directly from their stored paths (no mod-7 reduction on load; `#` comments stripped from `.txt` lines before tokenising):

| Record | d | M | Stored file (repo-relative) | sha256 |
|---|---:|---:|---|---|
| M108_d4 | 4 | 108 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` |
| M367_d5 | 5 | 367 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` |
| M1109_d6 (pre-correction) | 6 | 1109 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` | `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714` |
| **M1118_d6_chiral_stage25** | 6 | **1118** | `runs/round1/pod4_witness/data/d6_stage25_1118.txt` | `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` |
| **M1118_d6_cycle2** | 6 | **1118** | `runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt` | `e66ea0589dfadf592716546e4eef0456afe2bedc4a800e48ce3e61b84f11d1bb` |
| M1118_d6_sprint25 (extra alias check) | 6 | 1118 | `runs/round1/pod4_witness/data/d6_stage25_sprint25_1118.txt` | `24459b31ee222897caffa018c8c7d4a22eb94d932d0aad0bb7e06292a838a0f6` |
| M3670_d7 | 7 | 3670 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` | `6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806` |
| M3686_d7 | 7 | 3686 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` |

(The first five panel paths are relative to the campaign root `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`; the seeds are relative to the repository root.)

| Record | raw data lines | `#` comment lines | points parsed | wrong arity / non-int / out-of-range | coords range | distinct / duplicates | direct adjacent pairs | autocorr adjacent pairs | max autocorr rounding residual | Parseval Σ\|x̂\|²/(7^d M) |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| M108_d4 | 108 | 0 | 108 | 0 / 0 / 0 | 0..6 | 108 / 0 | **0** | **0** | 2.842e-14 | 1.0000000000000000 |
| M367_d5 | 367 | 0 | 367 | 0 / 0 / 0 | 0..6 | 367 / 0 | **0** | **0** | 1.705e-13 | 1.0000000000000000 |
| M1109_d6 | 1109 | 0 | 1109 | 0 / 0 / 0 | 0..6 | 1109 / 0 | **0** | **0** | 2.274e-13 | 1.0000000000000000 |
| M1118_d6_chiral_stage25 | 1118 | 1 | 1118 | 0 / 0 / 0 | 0..6 | 1118 / 0 | **0** | **0** | 6.821e-13 | 0.9999999999999999 |
| M1118_d6_cycle2 | 1118 | 1 | 1118 | 0 / 0 / 0 | 0..6 | 1118 / 0 | **0** | **0** | 2.274e-13 | 1.0000000000000000 |
| M1118_d6_sprint25 | 1118 | 1 | 1118 | 0 / 0 / 0 | 0..6 | 1118 / 0 | **0** | **0** | 6.821e-13 | 0.9999999999999999 |
| M3670_d7 | 3670 | 0 | 3670 | 0 / 0 / 0 | 0..6 | 3670 / 0 | **0** | **0** | 1.819e-12 | 1.0000000000000000 |
| M3686_d7 | 3686 | 0 | 3686 | 0 / 0 / 0 | 0..6 | 3686 / 0 | **0** | **0** | 2.274e-12 | 1.0000000000000000 |

- `#` comment lines: each M1118 file has one leading comment line (e.g. `# extracted from .../d6_chiral_1118_champion.json: size=1118 rate=3.2216149645731527`); it is stripped and the remaining 1118 rows are parsed. Zero inline comment lines.
- Direct check: pure-Python set membership over **every nonzero offset in `{0,+1,-1}^d` (mod 7)**, for every record (offsets tested 80, 242, 728, 2186, 2186 for d=4,5,6,7,7; 1820 for d=6/1118). Directed adjacency count 0 everywhere.
- FFT autocorrelation: `r(e)=ifftn(|fftn(x)|^2).real`, **all `7^d` entries** rounded; `max |r-round(r)| ≤ 2.274e-12 < 1e-6`; all entries nonnegative integers; `r(0)=M`; `Σ_e r(e)=M²`; `Σ_{e∈{0,±1}^d} r(e)=M`; `(neighborhood_sum-M)/2=0` unordered adjacent pairs, agreeing with the direct check for every record.
- M3670 JSON header: `d=7`, `size=3670`, `len(vertices)=3670` consistent.

**d=6 M=1118 set relations (exact).**

| Relation | Value |
|---|---:|
| `chiral_stage25` set == `sprint25` set | **true** (identical vertex sets; file hashes differ) |
| `chiral_stage25` set == `cycle2` set | **false** (distinct) |
| intersection (chiral, cycle2) | **718** (matches SYNC_01 E3) |
| union (chiral, cycle2) | **1518** (matches SYNC_01 E3) |
| distinct M=1118 sets | **two** |

p3-w02 independently reports M1118-vs-old-M1109 intersection 12 / union 2215, which is consistent with sizes 1118 and 1109 (`1118+1109−12 = 2215`).

---

## 2. Reconstructed Fourier biases and comparisons

`x̂(χ)=Σ_v x(v) exp(−2πi χ·v/7)` (unnormalised numpy `fftn` on the full `7^d` array), `max_{χ≠0}|x̂(χ)|/M`:

| Record | d | M | max_{χ≠0}\|x̂\|/M (own digits) | argmax χ (one of the conjugate pair) | principal mass fraction | L4 all-mode /M⁴ | heavy b=1 count (F₇ rank) |
|---|---:|---:|---:|---|---:|---:|---:|
| M108_d4 | 4 | 108 | **0.6846130347527161** | [0,1,6,3] | 0.044981257809246146 | 4.411663730075399 | 34 (4) |
| M367_d5 | 5 | 367 | **0.6740633834483571** | [0,1,3,6,1] | 0.021836139703694888 | 6.183431007024936 | 52 (5) |
| M1109_d6 (old) | 6 | 1109 | **0.6791843032152293** | [0,0,0,0,0,3] | 0.009426344465316322 | 4.286540301224855 | 70 (6) |
| **M1118_d6_chiral_stage25** | 6 | 1118 | **0.6438110947933214** | [0,3,6,6,0,6] | 0.00950284320308715 | 4.172360460401871 | 64 (6) |
| **M1118_d6_cycle2** | 6 | 1118 | **0.6510902705903292** | [0,3,6,6,0,6] | 0.00950284320308715 | 4.232721548848692 | 64 (6) |
| M1118_d6_sprint25 (alias of chiral) | 6 | 1118 | **0.6438110947933214** | [0,3,6,6,0,6] | 0.00950284320308715 | 4.172360460401871 | 64 (6) |
| M3670_d7 | 7 | 3670 | **0.7405813207414514** | [3,6,0,0,0,0,0] | 0.0044563550415703855 | 14.288909234401403 | 72 (7) |
| M3686_d7 | 7 | 3686 | **0.6924822313683227** | [0,0,0,0,0,1,3] | 0.004475783292432818 | 8.349088025258194 | 70 (7) |

Exact digits for every field (including cycle2) are in `output.json → records[name].fourier`.

**Cross-checks.** Explicit direct complex sums at zero frequency, the top-8 nonprincipal modes and 24 deterministic random frequencies for every record agree with numpy `fftn` to <1e-8 (actual max magnitude diff ≤ ~4.6e-13); d=4 full dense Kronecker DFT matrix product agrees to 2.11e-13; optional scipy `fft.fftn` agrees to ≤ ~9.1e-13. All maxima are conjugate-pair ties (2 maximizers within 1e-9·M).

### 2a. Comparison to Round-1 `canonical_stats.json`

- The Round-1 file still contains the pre-correction record set: its d=6 entry is `M1109_d6`; it has **no M1118 entry** (`canonical_d6_is_stale_after_E3 = true`). The four unchanged records (M108_d4, M367_d5, M3670_d7, M3686_d7) plus the old M1109_d6 mapped entry were compared on all 21 canonical fields (12 float, 9 exact).
- **Exact-field mismatches: none.** **Max absolute float discrepancy: `1.1102230246251565e-16`** (M108_d4 `b1_mass_fraction_nonprincipal`, 1 ulp; same as Round-1 audit). `all_comparable_fields_match: true`.
- Conclusion: `canonical_stats.json` is correct for its (old) benchmark but is stale for Round 2; corrected d=6 numbers must come from the recomputation above (M1118 chiral bias `0.6438110947933214`, cycle2 `0.6510902705903292`).

### 2b. Comparison to `contrib/p3-w01` and `contrib/p3-w02` (and extra p3-w12)

| Contributor | What is comparable | Records matched | Max abs discrepancy | Exact mismatches | Notes |
|---|---|---|---:|---|---|
| p3-w01 | sha256, d, M, unique/duplicate counts, direct+FFT adjacency, Parseval relative error, `M^(1/d)`, `M/θ^d`, FFT max rounding residual, all_checks_passed | 5 canonical | **4.547473508864641e-13** | **none** | Discrepancy is only `fft_max_rounding_residual` at M3670: p3-w01 reports 1.364e-12 (max over `3^d` shift cells) vs my 1.819e-12 (max over all `7^d` cells); both << 1e-6. p3-w01 does not compute Fourier biases. Its E3 audit agrees: canonical d6 M=1118, two distinct sets, intersection 718, union 1518, all checks true. |
| p3-w02 | `max_nonprincipal_abs_xhat_over_M`, argmax freq, M, d, n, M_root, principal/nonprincipal masses, b1 nonprincipal share, b0 fields, L4 (all-mode), heavy b1 count, F₇ rank, Parseval rel. error, autocorrelation residual | 7 (5 canonical + old M1109 + cycle2) | **2.220446049250313e-16** | **none** | All 7 Fourier biases match to ≤ 2.22e-16. **Naming-convention note:** p3-w02's `b0_nonprincipal_mass_fraction` is normalised by the nonprincipal mass, whereas `canonical_stats.json`'s field of the same name is normalised by total mass; aligning definitions (`p3-w02.b0_nonprincipal_mass_fraction` ↔ my nonprincipal-normalised value; `p3-w02.b0_nonprincipal_mass_fraction_over_total` ↔ canonical `b0_nonprincipal_mass_fraction`) gives agreement ≤ 2.22e-16. Raw same-name comparison differs by 0.0031166 at M108 solely due to this naming convention, not an error. |
| p3-w12 (extra) | `margins.bohr_linf`, `margins.l4np`, `margins.b0_leakage`, diagnostics max bias/L4/b1 mass | 7 | **1.7763568394002505e-15** | **none** | p3-w12's `bohr_linf` is exactly my `max_nonprincipal_abs_xhat_over_M`; its `b0_leakage` uses the nonprincipal denominator (matches after convention alignment). |

---

## 3. Gate audit of T-4 candidates

Live shared verifier at audit time: `checks/verify_candidate.py`, sha256 `428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`, **`GATE_VERSION = "2026-12-20-v7"`** (mtime 2026-12-21T00:17:40Z). Note: `ROUND2_BRIEF.md` speaks of "gate v6", but the on-disk verifier is v7; my fresh runs used the live v7 file. (Per p3-w23's README, v7 differs from v6 only in species-2 monotonicity checks; species-1 inequalities are unchanged. I did not re-diff v6 because it is no longer on disk.)

For each candidate directory `contrib/*/candidates/*`, the audit: parsed the manifest and checked the 10 metadata conditions mirroring the gate; re-ran the evaluator in a fresh subprocess (`-B -W error`, cwd = evaluator dir, 60 s timeout); compared fresh stdout JSON against shipped `output.json`; re-ran the shared gate v7 fresh into `candidate_audit/`; and compared the shipped `gate_result.json` against the fresh gate result after normalising inherently run-dependent fields (top-level `evaluated_at_utc`, `manifest`, `run`, and the nested `checks[id='runtime.within_60_seconds'].observed` wall time).

| Candidate (agent) | Manifest metadata | Evaluator fresh | output.json == stdout | Fresh gate v7 | Shipped gate_result | Gate equality (normalised) | Fresh output values d4,d5,d6,d7 | Self-declared proof status |
|---|---|---|---|---|---|---|---|---|
| **T4-SHEARER-TC-1118** (p3-w06) | **all 10 pass** | exit 0, 0.189 s, stderr empty | **true** (semantic and text) | **passed true, 21/21 checks, failed []** | v7, passed true, 21/21, failed [] | **true** (raw diff only `checks[11].observed` runtime 0.158484 vs 0.11511) | `0.08212801571609907, 0.07153620970583, 0.08218899396220121, 0.07750629892505577` (metric `shearer_bregman_tc_per_coord`) | finite-level numerical only; all-d obstruction NOT proved; universal TC/d lower bound refuted by product code |
| **T4-ENTROPY-FOURIER** (p3-w18) | **all 10 pass** | exit 0, 0.081 s, stderr empty | **true** (semantic and text) | **passed true, 21/21 checks, failed []** | v7, passed true, 21/21, failed [] | **true** (raw diff only `checks[11].observed` runtime 0.077952 vs 0.074495) | `0.08223016171431297, 0.07169059888445373, 0.08288019287619386, 0.07957766303397251` (metric `entropy_clique_slack_per_coordinate`) | finite-level numerical only; target all-d inequality NOT proved |
| **T4-BOHR-LINF-1118** (p3-w23) | **all 10 pass** | exit 0, 1.987 s, stderr empty | **true** (semantic and text) | **passed true, 21/21 checks, failed []** | v7, passed true, 21/21, failed [] | **true** (raw diff only `checks[11].observed` runtime 6.149573 vs 2.495474) | `0.6846130347527161, 0.6740633834483571, 0.6438110947933214, 0.6924822313683227` (metric `t4_bohr_linf_bias_corrected_1118`) | finite-level numerical diagnostic only; no all-d theorem |

**Result: 3/3 candidates pass the full artifact + fresh-gate-v7 audit; 0/3 has an all-d proof, so none is a proof-verified survivor.** All three manifests explicitly state finite-level-only/no-all-d-theorem status. The stored-vs-fresh gate_result difference is confined to the measured runtime field; `passed`, `failed_checks`, the complete check list/observed values (apart from runtime), and `raw_output` are identical. Fresh gate results are saved under `candidate_audit/`.

Audit-time observation: `p3-w14`'s independent verifier snapshot at 19:29Z reported `candidate_audits_passed: [false, false, false]`; for p3-w06 that snapshot predates `manifest.json` appearing, and for p3-w18/p3-w23 its `audit_passed=False` is not accompanied by any error in the published summary. My own fresh audit (above) supersedes it for the three current candidate dirs and finds all three clean under live gate v7. Its stale-documentation note on p3-w23's README (two mentions of gate v6 while its gate_result is v7) is accurate and harmless.

---

## 4. Review of all-d proof attempts in T-4 contrib dirs

I read the theorem attempts / status fields / READMEs available at scan time. **No T-4 artifact proves an all-d Θ(C₇) upper bound; the only written all-d proofs are negative no-go/kill results or elementary lower bounds weaker than ϑ.** Concrete gaps/overclaims found:

| Agent / artifact | Declared status | What is actually proved | Concrete gap / overclaim assessment |
|---|---|---|---|
| **p3-w18** — `theorem_attempt.md`, candidate `T4-ENTROPY-FOURIER` | `numerical` (target not proved) | L1: `M ≤ (7/2)^d`, i.e. `m_d(I)=log(7/2)−(1/d)log M ≥ 0` (2^d-clique packing via double counting and clique Parseval). L2: exact window identity `Σ_{e∈{0,±1}^d} r(e)=M`. | The target uniform lower bound `m_d(I) > log(7/(2ϑ)) = 0.053501080915309696` needed for `ρ<ϑ` is **not proved**. The symmetry-reduced LP over the three exact Fourier identities has optimum rate climbing to `7/2 = 3.5` (numerical LP: d=7 `M_LP=6400.17`; `(7/2)^7≈6433.9`), so those identities alone cannot give `<ϑ`. Shortcuts killed with exact witnesses: `H(X) ≤ ½Σ_i H(X_i)` fails at d5 M367 (5.90536 > 4.86295; would give M≤129.64<367); mean pair MI fails at d5 (0.0054764 < 0.0144583). Its finite-level values (~0.072–0.083) reflect record sizes below ϑ^d, not an all-d theorem. Status is honest; no overclaim beyond the "all-d theorem attempt" label. |
| **p3-w06** — `README.md`, candidate `T4-SHEARER-TC-1118` | `numerical` | Exact cube-injection `U=X−V` (injective by independence), `H(U)=log M+d log2`, exact Shearer total-correlation identity `log M = Σ_i H(U_i) − d log2 − TC(U)`, `TC(U)≥0`, hence `M^{1/d} ≤ (7/2)e^{−τ_d}`, `τ_d=TC(U)/d`. | Needs a **uniform** capacity-regime lower bound `τ_d(I) ≥ c > log(7/(2ϑ)) = 0.05350108` for all d and all independent sets; **not proved**. Moreover any universal positive lower bound on TC is **false**: product code `I={0,2,4}^d` (M=3^d, independent since differences avoid ±1) has product law U and `TC=0` for every d. Gate pass is a finite-level diagnostic only. No overclaim. |
| **p3-w08** — `script.py`, `README.md`, `submission.json` | `proved (written proof)` | Exact all-d autocorrelation/Fourier window identity: for every finite nonempty independent set, `μ_d=(3^d M²−7^d M)/(7^d M²) = (3/7)^d − 1/M < (3/7)^d`. | Algebra checked: `r(0)=M`, `r(e)=0` for nonzero `e∈{0,±1}^d`, Fourier inversion, `k(0)=3^d` ⇒ identity valid. Correctly labelled an **all-d impossibility/kill** for the clique-Fourier balance margin, not a Θ(C₇) bound; it can never pass the Species-1 baseline beat. No gap/overclaim. |
| **p3-w17** — `script.py`, `output.json`, `README.md`, `submission.json` | `proved (written proof)` no-go + numerical diagnostics | Theorem: `Q_d(ρ)={x≥0, Σx=ρ^d, x̂(χ)=0 ∀χ∈B_0\{0}, 2^d-clique sums ≤1}` is nonempty **iff** `ρ ≤ 7/2` (uniform vector `x_a=ρ^d/7^d`; converse by averaging clique inequalities; `2^d ρ^d ≤ 7^d`). Exact gap `7/2 − ϑ = 0.18233279260590418`. Weighted-Parseval bound `ρ_unc(d)` gives `ρ_unc(1)=ϑ` and `ρ_unc(d)>ϑ` for d≥2, →7/2. | Proof is elementary and valid; it shows **no** inequality valid on that constraint system (with or without Fourier zeros) can prove `<7/2`, so the route fails. It explicitly states no all-d obstruction was proved (`all_d_obstruction_proved: false`); honest, not a Θ bound. Correct status for a no-go theorem. |
| **p3-w15** — `README.md`, `output.json`, `submission.json` | `killed` | All-d cubic identity `S3=7^{2d}M` for every 0/1 indicator (checked by Fourier substitution: only `v1=v2=v3` survives); `1/√M ≤ eff=S3/S3_abs ≤ 1`; product multiplicativity; F₇-linear subgroup codes `d=5m, M=7^{3m}`, rate `7^{3/5}=3.214096`, with `eff=1` for all m. | Valid proofs; kills universal exponential-decay `eff≤ρ^d` bounds on rate-≤3.214096 codes and the raw Bucket-22 phase-frustration hope. Scope is explicitly limited to rate ≤ 3.214096 / all-d identities; **a hypothetical capacity-regime bound only for rates in `(3.214096, ϑ)` is not falsified by these witnesses**. README states this scope under "Killed"; the summary phrase "no all-d obstruction … possible from this route" should be read only within that scope (minor wording risk, not a false theorem). No Θ bound claimed. |
| **p3-w22** — `script.py` (output now present: precise kill; status in script docstring) | killed (all-d route) | Additive energy/moment algebra: `E_add` only gives `M ≤ 7^d−3^d+1`; moments slack at `M=(7/2)^d`; symmetry-reduced Fourier-cone LP optima rate 3.3177, 3.2988, 3.4214, 3.3838, 3.4959, 3.4968, 3.4981 for d=2..8, above ϑ for d≥4 and →3.5. | This is a numerical/LP deficit report plus elementary algebra; no all-d upper bound. The LP statements are finite-d numerical (not a proof), and the docstring says so ("finite computations are numerical"). Fine as a kill claim only within the modelled Fourier-profile LP. |
| **p3-w03** — `README.md`, `output.json`, `submission.json` | `numerical` route triage | Prior-art/Bucket triage of 9 route families; recommends open R09 theorem statement; cites Stage-36 `Theorem 36-T3.1` (`[PROVED — ALL-n, ZERO RATE LOSS]`) as refuting universal inverse/Bohr-union statements at capacity scale. | I verified the cited file exists (`research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track3/S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md`) and states `Thm 36-T3.1 [PROVED — ALL-n, ZERO RATE LOSS, 60-DIGIT]`. This is an **imported literature/Stage-36 proof**, not re-derived in T-4; the "refuted as universal" classification for R01/R08 is conditional on accepting that ledger. R09's theorem is explicitly a target, not a proof; no new theorem claimed. |
| p3-w01, p3-w02, p3-w12, p3-w14, p3-w21, p3-w23 | exact audit / numerical / validation | Finite-level provenance, Fourier diagnostics, scaling tables, independent re-verification and candidate packaging. | None claims an all-d theorem; p3-w23's README explicitly says "All-d theorem status: absent … killed as a candidate mechanism". p3-w14's p3-w20/p3-w18 "incomplete" snapshot entries were transient (both now have submission/README at time of writing; p3-w18 already had them). |

No artifact attempted to promote a finite-level diagnostic to a proof; all three gate-passing candidates self-declare "no all-d theorem", and the written all-d results are negative or elementary.

**T-4 contrib inventory at final scan:** p3-w01 (6 files), p3-w02 (4), p3-w03 (4), p3-w06 (10), p3-w08 (4), p3-w12 (4), p3-w14 (10+), p3-w15 (5), p3-w17 (4), p3-w18 (13), p3-w19 (empty at scan), p3-w21 (3), p3-w22 (now output present), p3-w23 (16). `t4_contrib_scan` in `output.json` records the exact files/claim lines seen at the audit run; p3-w19 and (briefly) p3-w22's output were incomplete at that instant.

---

## 5. Runtime and hygiene

- Final script run: **28.87 s** wall-clock on this run (earlier identical runs: 33.5 s / 87–106 s under different host load; the pure-Python exact direct check over `{0,±1}^d` for the two d=7 records dominates). Per-record totals in final run: 0.394, 0.075, 1.413, 1.089, 0.914, 1.282, 9.984, 14.203 s.
- Run with `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `python3 -B -W error`; exit 0, `stderr.txt` empty, no `__pycache__` or binaries in this directory.
- All writes in this round are confined to `runs/round2/t4_globald/contrib/p3-w20/` (including `candidate_audit/` fresh gate JSONs). No git operations; no protected paths touched.

## 6. What is exact, what is numerical, and what failed

- **Exact integer arithmetic (computer-assisted):** all 8 parsed records are duplicate-free in `{0..6}^d` with zero adjacent pairs by two independent methods and satisfy `r(0)=M`, `Σr=M²`, neighborhood sum `M`; M1118 set relations intersection 718 / union 1518; SHA-256 matches.
- **Numerical (float64, finite-level):** all Fourier biases/masses, L4, F₇ ranks, Parseval residuals and comparisons.
- **Discrepancies:** none in the record data; canonical_stats max float Δ `1.11e-16` (old benchmark, which is stale for d=6); p3-w01 max Δ `4.55e-13` (residual-domain definition); p3-w02 max Δ `2.22e-16`; p3-w12 max Δ `1.78e-15`. The only semantic naming discrepancy is p3-w02/p3-w12's `b0_nonprincipal_mass_fraction`/`b0_leakage` denominator convention (nonprincipal-normalised vs canonical total-normalised), resolved by definition alignment. `failures: []`.
- **Gate/candidate result:** 3/3 T-4 gate candidates fresh-pass live gate v7 (21/21 each) and have byte-consistent evaluator outputs; **0/3 is a proof-verified survivor** (all finite-level numerical diagnostics; no all-d proof). No Θ(C₇) bound or corridor movement is claimed.

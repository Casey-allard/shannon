# p1d-w1 — Round-2 T-3: signed / alternating partition functions and Möbius inversion on the 14 Species-2 gate graphs

| Field | Value |
|---|---|
| Agent | `p1d-w1` (Pod 1d statistical mechanics / cluster expansions) |
| Workstream | T-3 (ORD-6): fresh all-d statistical-mechanics / entropy mechanism |
| Round | 2 |
| Gate | **GATE_VERSION `2026-12-20-v7`** (all `gate_result.json` below were rerun fresh under v7) |
| Status | **killed** — no v7 pass; no candidate enters the pool; no alarm |
| Write scope | only `runs/round2/t3_statmech/contrib/p1d-w1/` (Round-1 artifacts read-only) |

## Verdict in one paragraph

Five genuinely signed / complex-fugacity Species-2 candidates were built and run through the
shared **v7** verifier; **all five fail, `passed:false`** (6 failed checks each). The alternating
hard-core branch `φ_alt(G;λ)=log|I_G(−λ)|/log(λ−1)`, λ>2, is **killed for every λ>2 by exact
algebra**: `P3(λ)<2`, `C4(λ)>2`, `P6(λ)>3`, `Cbar7(λ)>C5(λ)` (so the v7 anchors force P3=2 and the
monotonicities force P3,C4≤2, P6≤3, which fail). The **entire single-fugacity complex family**
`φ_z(G)=log|I_G(z)|/log|1+z|` is **killed under v7 by exact algebra**: v7 forces `P3=C4=2`, and
eliminating `b²` from those two equations gives the resultant `16a(a−1)²(a+1)=0`, whose only real
solutions are `z=0` and `z=−2`, both on the degenerate circle `|1+z|=1` where the functional is
undefined. Positive-real hard-core was already killed for every λ>0 in Round 1 (`p1d-w3`).
The W32.3 window is not moved. No survivor, no alarm.

## Files written (inside `contrib/p1d-w1/` only)

- `script.py` — deterministic pure-stdlib analysis (independent polynomial recomputation,
  exact obstructions, 60-digit thresholds, complex-plane scan, candidate/gate summary);
  runs in ~2.6 s under `python3 -B -W error`.
- `output.json` — exact captured stdout of `script.py` (26,947 bytes); `run_stderr.txt` is empty.
- `submission.json` — machine-readable submission (`agent p1d-w1`, `pod pod1_transplant`,
  `subteam statistical_mechanics`, `workstream T-3`, `status killed`).
- `README.md` (this file), `ROUND2_REPORT.md`.
- `candidates/<name>/` for each tested candidate: `manifest.json`, `evaluate.py`,
  `output.json` (captured evaluator stdout), `gate_result.json` (fresh shared **v7** verifier
  record), `gate_stdout.txt`.

### Five candidate dirs tested under v7 (all `passed:false`, exit code 2)

| dir | candidate_id | parameter | v7 failed checks |
|---|---|---|---|
| `candidates/alt_hardcore_lambda_500` | `P1D-W1-ALT-HC-LAM500` | z=−500 (φ_alt, λ=500) | `gate0.known_lower_bound.P3`, `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq` |
| `candidates/alt_hardcore_best_min_slack` | `P1D-W1-ALT-HC-BEST` | z=−200.3514596420086 | same, except `gate3.C7_below_vartheta` instead of `gate1.submultiplicative.C7_sq` |
| `candidates/complex_500_e0p05` | `P1D-W1-CX-500-E0P05` | z=500 e^{0.05 i}=499.3751301975+24.9895846353 i | `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq` |
| `candidates/complex_451p7319_e0p1` | `P1D-W1-CX-451P73-E0P1` | z=451.7318910362+45.3243711577 i (inside the C7<ϑ window) | same six as `complex_500_e0p05` |
| `candidates/complex_best_complex` | `P1D-W1-CX-BEST` | z=199.5262314969 e^{2.9932396672 i} | `gate0.known_lower_bound.P3`, `gate0.monotonicity.Cbar7_le_C5`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate1.submultiplicative.C5_sq`, `gate3.C7_below_vartheta` |

All five `gate_result.json` record `"gate_version": "2026-12-20-v7"`, `"passed": false`.
Key values at the two representative points:

| key | alt λ=500 | alt λ=200.351 | cx 500 e^{0.05i} | cx 451.73 e^{0.1i} |
|---|---|---|---|---|
| C5 | 2.2593824060 | 2.3048962206 | 2.258572573 | 2.262610191 |
| C7 | 3.3135418729 | 3.3684397148 | 3.312697215 | 3.317586586 |
| Cbar7 | 2.3135419652 | 2.3684403936 | 2.312697306 | 2.317586697 |
| C5_sq | 5.3526214937 | 5.3760907608 | 5.386313957 | 5.393877723 |
| C7_sq | 11.0830136483 | 11.2123704198 | 11.129524584 | 11.149272044 |
| C7_x_Cbar7 | 7.3546142977 | 7.7162015262 | 7.579134520 | 7.597933399 |
| P3 | 1.9996764574 | 1.9990454931 | 2.000319723 | 2.000356161 |
| C4 | 2.1115707582 | 2.1309018914 | 2.111499018 | 2.113253655 |
| P6 | 3.2233030445 | 3.2622792392 | 3.222837936 | 3.226328941 |
| C9 / Pet | 4.3538862175 / 4.2584096903 | 4.4155824609 / 4.3020171343 | 4.353230 / 4.259530 | 4.358768 / 4.263676 |

(Float rounding; full doubles are in `output.json` → `candidates[*].gate_values` and the
candidate `output.json` files.)

## 1. Family definition and exact independence polynomials

`φ_z(G) = log|I_G(z)| / log|1+z|`, `z ∈ C`, `|1+z| ≠ 1`, `I_G(z) ≠ 0`.
Because `I_{K̄_m}(x)=(1+x)^m`, `φ_z(K̄_m)=m` exactly for `z ≠ 0,−2` (these two points are
excluded by `|1+z|=1`). Special cases: `z=−λ, λ>2` is alternating hard-core
`φ_alt(G;λ)=log|I_G(−λ)|/log(λ−1)`; positive real `z=λ` is the already-killed hard-core free
energy; general `z=r e^{iθ}` is the complex fugacity.

All 14 integer polynomials were **recomputed from the graph definitions** in `script.py`
(K̄_m by binomials; P3,C4,P6,C9,Pet,C5,C7,C̄7 by direct enumeration over all `2^n` subsets;
C5²,C7²,C7⊠C̄7 by the exact strong-product transfer matrix `I_{C_n⊠H}=tr(A^n)`,
`A[S,S']=x^{|S'|}` iff `S' ∩ N_H[S]=∅`). They equal the frozen Round-1 `p1d-w3` vectors
**14/14** (`output.json → polynomial_verification.all_match = true`):

| graph | low-to-high coefficients |
|---|---|
| Kbar_2/3/4 | (1+x)^m |
| P3 | [1,3,1] |
| C4 | [1,4,2] |
| P6 | [1,6,10,4] |
| C9 | [1,9,27,30,9] |
| Pet | [1,10,30,30,5] |
| C5 | [1,5,5] |
| C7 | [1,7,14,7] |
| Cbar7 | [1,7,7] |
| C5_sq | [1,25,200,600,575,10] |
| C7_sq | [1,49,980,10388,63553,229908,486668,576856,346381,81095,980] |
| C7_x_Cbar7 | [1,49,833,6027,19257,25823,11515,14] |

## 2. Exact obstructions for the alternating branch (λ>2)

All four are **written proofs with exact integer polynomial identities** (checked at 11
deterministic samples in `script.py → alternating_hardcore.exact_obstructions`,
`all_checks_pass: true`):

1. **P3(λ) < 2.** `|λ²−3λ+1| < (λ−1)²` for all λ>2:
   on `(2, τ)` (τ=(3+√5)/2) the difference is `−(2λ−1)(λ−2)<0`; on `(τ,∞)` it is `−λ<0`.
   Since `log(λ−1)>0`, `P3 = log|…|/log(λ−1) < log((λ−1)²)/log(λ−1) = 2`.
   → v7 `gate0.known_lower_bound.P3` (≥2) fails for every λ>2.
2. **C4(λ) > 2.** `(2λ²−4λ+1)−(λ−1)² = λ(λ−2) > 0` for λ>2, so `C4>2`.
   → v7 `gate0.monotonicity.C4_le_Kbar_2` (C4 ≤ 2) fails for every λ>2.
3. **P6(λ) > 3.** `|1−6λ+10λ²−4λ³| − (λ−1)³ = λ(3λ²−7λ+3) > 0` for λ>2
   (roots of `3x²−7x+3` are `(7±√13)/6 ≈ 0.5657, 1.7676`), so `P6>3`.
   → v7 `gate0.monotonicity.P6_le_Kbar_3` (P6 ≤ 3) fails for every λ>2.
4. **Cbar7(λ) > C5(λ).** `I_{Cbar7}(−λ)−I_{C5}(−λ)=2λ(λ−1)>0` and
   `I_{C5}(−λ)=5λ²−5λ+1>0` for λ>2, so `Cbar7>C5`.
   → v7 `gate0.monotonicity.Cbar7_le_C5` fails for every λ>2.
5. **λ∈(1,2):** `C5(λ)=log I_{C5}(−λ)/log(λ−1)<0<√5` because `I_{C5}(−λ)>1` but
   `log(λ−1)<0`; Gate 2 fails.
6. λ∈(0,1): numerically scanned (no pass); λ>2 is the family requested in the assignment.

So the alternating branch is killed **independently of the thresholds**; the thresholds below
are for the interval picture only.

### High-precision threshold table for λ>2 (60-digit Decimal; `script.py`)

| condition | threshold(s) | holds for λ>2 on |
|---|---|---|
| Gate 2: `C5 ≥ √5` | λ_C5 = 919.09500021466863425282725314986417… | λ ≤ λ_C5 |
| Gate 3: `C7 < ϑ(C7)` | λ_C7 = 461.56428639231286805340233994001035… | λ > λ_C7 |
| `C7 ≥ 3.258840066218353` | λ_LB = 1845.3883568277955265780229891697525… | λ > λ_LB |
| `Cbar7 > 1+sec(π/7)` | 4.8816017441796774675503623603892371×10^7 | λ below that |
| `C5_sq ≤ C5²` | λ_D5 = 161.62424530994766877926179641146991… | λ ≤ λ_D5 |
| `C7_sq ≤ C7²` | λ_D7 = 312.09504929783572172593733376692221… | λ ≤ λ_D7 |
| `C7⊠Cbar7 ≤ C7·Cbar7` | λ_Dcross = 2757.6839403232870465149270722956823… | λ ≤ λ_Dcross |
| `C7·Cbar7 ≥ 7` | λ_prod = 24454.072317746978254683479062973831… | λ ≤ λ_prod |
| `C5_sq ≥ 5` | 51.660974138…, 62.286277804… | outside the small dip |
| `C7_sq ≥ 10` | 78.258416704…, 78.407217463… | outside the small dip |
| `C7⊠Cbar7 ≥ 7` | 765.885929797…, 882.984869753… | outside the dip (766,883) |
| `P3 ≥ 2` | — | **never** (exact P3<2) |
| `Cbar7 ≤ C5` | — | **never** (exact Cbar7>C5) |

**Empty feasible interval (v6 picture):** Gate 2 + Gate 3 + C7 lower anchor would require
`(461.564286…, 919.095000…]`, which lies entirely above the C5² ceiling `161.624245…` and the
C7² ceiling `312.095049…`; plus the exact monotonicity/anchor failures above. Already under
v6 there was no λ>2. (Note the v7 upper monotonicities also fail for all λ>2.)

## 3. Exact algebraic kill of the whole complex-fugacity family under v7

v7 adds `P3≤Kbar_2`, `C4≤Kbar_2`, `P6≤Kbar_3`, `P6≤C7`. Together with the anchors
`P3,C4≥2`, `P6≥3` and `Kbar_2=2`, `Kbar_3=3`, **every v7 passer must satisfy exactly**

`P3 = C4 = 2`, `P6 = 3`.

For the single-fugacity family `φ_z`, set `w = 1+z = a+ib`. Then
`I_{P3}(z)=1+3z+z²=w²+w−1`, `I_{C4}(z)=1+4z+2z²=2w²−1`, and `P3=2` (respectively `C4=2`)
is the equation `|I(z)| = |1+z|² = |w|²`, i.e.

- E1(a,b) = `2a³ + 2ab² − a² + 3b² − 2a + 1 = 0`  (equivalently `(2a+3)b² + (2a³−a²−2a+1)=0`),
- E2(a,b) = `3a⁴ + 6a²b² + 3b⁴ − 4a² + 4b² + 1 = 0`.

E1 is linear in `b²`; substituting `b² = −(2a³−a²−2a+1)/(2a+3)` (no solution at `a=−3/2`)
into E2 gives the resultant (low-to-high `[0,16,−16,−16,16]`)

`16 a (a−1)² (a+1) = 0`.

Real possibilities: `a=1` → `b=0` → `w=1` → **`z=0`**; `a=−1` → `b=0` → `w=−1` → **`z=−2`**;
`a=0` gives `b²=−1/3`, not real. At both `z=0` and `z=−2`, `|1+z|=1`, so
`log|1+z|=0` and `φ_z` is undefined (`0/0` for Kbar_m and division by zero otherwise).
**Therefore no admissible complex fugacity z has P3=C4=2, and no single-fugacity complex
partition function passes v7.** `script.py → complex_fugacity.v7_algebraic_kill` verifies the
two polynomial identities at 7 deterministic samples and the resultant coefficients
(`all_identity_samples_pass: true`, `resultant_claimed_equals_recomputed: true`).

*Numerical corroboration (v7):* deterministic pure-stdlib scan on
`log10 r ∈ [−4,6]` (181 values) × `θ ∈ [0,π]` (181 values), 32,761 grid points, then 4 rounds of
deterministic local refinement, finds **no point with all v7 slacks positive**; the best
min-slack is **−0.23071** at `r=408.424, θ=2.0517` (117.55°), failing 7 checks
(`P3`, `Cbar7≤C5`, `C4≤Kbar_2`, `P6≤Kbar_3`, `C5_sq`, `C7_sq`, `C7<ϑ`). A supplementary SciPy
differential-evolution run (not in `script.py`) gave max min-slack −0.22795 near `r≈440.9,
θ≈π`; consistent. The exact algebraic kill above is the proof; the scan is the numerical map.

## 4. Möbius-inverted independence-polynomial functionals

- **Reciprocal / formal Möbius inversion:** `1/I_G(z)` has `log|1/I_G(z)|=−log|I_G(z)|`;
  normalizing Kbar_m gives `−log|1/I_G(z)| / (−log|1+z|) = log|I_G(z)|/log|1+z| = φ_z`.
  So the reciprocal (Möbius-inverted) generating function is **gauge-equivalent** and adds no
  new values: the exact kill of §3 applies verbatim.
- **Log / Mayer–Ursell cumulants:** `log I_G` is the cluster (cumulant) generating function;
  truncations (`cluster_trunc3`, `mayer_virial1`) were tested and killed in Round 1
  (`p1d-w3/candidates/`).
- **Free-cumulant (NC-partition Möbius) transform:** prior art
  `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_OPALG.md`
  (W1-OPALG-03) records the free-cumulant transform of the independence polynomial and a
  **refuted positivity hope**; cited, not re-tested here.

## 5. Gate v6 → v7 status

The mid-run v7 gate added `gate0.monotonicity.P3_le_Kbar_2`, `C4_le_Kbar_2`,
`P6_le_Kbar_3`, `P6_le_C7`. Under v6 the same five candidates failed fewer checks
(e.g. `complex_500_e0p05` failed only `Cbar7_le_C5`, `C5_sq`, `C7_sq`; `alt λ=500` failed
`Cbar7_le_C5`, `P3≥2`, `C5_sq`, `C7_sq`). All candidate records and all results above are
**fresh under v7** (`gate_version: "2026-12-20-v7"` in every `gate_result.json`,
`GATE_VERSION` read at `script.py` run time). No v7 pass; `gate_alarm: false`.

## 6. Status vocabulary

- **proved (written proof):** normalization `φ_z(Kbar_m)=m`; the four exact alternating
  obstructions P3<2, C4>2, P6>3, Cbar7>C5 for λ>2; λ∈(1,2) ⇒ C5<0<√5; the v7 algebraic
  non-existence of an admissible `z` with P3=C4=2; reciprocal/Möbius gauge equivalence.
- **computer-assisted (exact arithmetic):** all 14 integer independence polynomials
  (direct enumeration + exact transfer matrix; cross-checked 14/14 against Round-1 vectors);
  resultant polynomial and polynomial-identity samples.
- **numerical (high-precision / deterministic scan):** alternating thresholds (70-digit
  Decimal bisection of transcendental equations); v7 complex-plane scan; candidate margins.
- **killed:** all five candidates (`passed:false` under v7, retained as kill records);
  alternating branch for every λ>2; single-fugacity complex family under v7; positive-real
  hard-core for every λ>0 (Round-1 p1d-w3 thresholds, reproduced here only in summary).
- **survivor:** none.

## 7. Prior art / Bucket check

Closest Buckets: **28** (Lee–Yang zeros / independence polynomial), **7** (entropic/chain-rule),
**1** (volume/nonnegative packing). None of the candidates is a fixed-level
Lasserre/Terwilliger SDP, an ℓ₂/Hilbert/PSD relaxation, a field/submodular Haemers rank, a
degree-2 RLT/Shor LP, or a scalar 3-tensor functor: they use the exact signed/complex
hard-core partition function over all independent sets. The specific closed assumption broken
is positivity of the hard-core fugacity (signed cancellation). Prior art searched with
`archive_search.py` on wick: "signed independence polynomial alternating fugacity hard-core",
"complex fugacity independence polynomial Lee-Yang", "Mobius inversion independence polynomial
graph", "alternating hard-core partition function graph capacity" — hits include Round-1
`p1d-w3` hard-core kill, `cycle29` complex-fugacity/Pirogov–Sinai plan, and
`W1-OPALG-03` free-cumulant Möbius inversion (refuted positivity). No closed bucket is
re-proposed; none of these prior hits states the exact v7 algebraic kill above.

## 8. Falsifier / smallest runnable checks

```bash
cd <this directory>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
# main checks: polynomial_verification.all_match == true;
# alternating_hardcore.exact_obstructions.all_checks_pass == true;
# complex_fugacity.v7_algebraic_kill.all_identity_samples_pass == true;
# candidate_pass_count == 0; gate_alarm == false.

cd <campaign root>
for d in runs/round2/t3_statmech/contrib/p1d-w1/candidates/*/; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
    --manifest "$d/manifest.json" --json-out "$d/gate_result.json" > /dev/null
done   # expected: exit code 2 for every candidate; gate_version 2026-12-20-v7; passed false
```

**Falsifier of the alternating kill:** a λ>2 with `P3(λ)≥2`, `C4(λ)≤2`, `P6(λ)≤3`, or
`Cbar7(λ)≤C5(λ)` would refute one of the exact identities; none exists (integer-polynomial
factorizations above).
**Falsifier of the v7 complex kill:** an admissible `z` (`|1+z|≠1`) solving both P3=C4=2,
equivalently a real root pair `(a,b)` of E1=E2=0 other than `w=±1`; the resultant
`16a(a−1)²(a+1)` rules this out. **Falsifier of any kill:** a candidate whose fresh v7
`gate_result.json` has `passed:true`; alarm would be raised — none found.

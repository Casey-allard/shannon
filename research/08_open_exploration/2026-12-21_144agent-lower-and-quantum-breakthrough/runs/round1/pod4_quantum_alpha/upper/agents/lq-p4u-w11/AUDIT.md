# Seat 11 audit — upper-half reproducibility and certificate red team

**Agent:** `lq-p4u-w11` (Pod 4 Upper, seat 11)
**Audit cutoff:** initial scan 2026-12-20 22:04:12 EST; **final refresh 2026-12-20 22:13 EST** (7/11 worker submissions present, still 0 degree-4 receipts). Latest file observed 22:13 EST.
**Checker:** `receipt_checker.py` v1.0.0 — see `README.md` for rerun commands.
**Evidence files:** `outputs/audit.json`, `outputs/baseline_receipt.json`,
`outputs/baseline_clarabel_fresh.json`, `outputs/selftest_receipt_checker.json`.

Executed under the locked interpreter
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
(Python 3.15.0, numpy 2.5.4, cvxpy 1.9.4, clarabel 0.11.1, scs 3.4.0).

---

## 1. Bottom line

1. **No certified upper exclusion exists in the upper half at final refresh.**
   `alpha*(C7⊠²) ∈ {10,11}` remains open. **7 / 11 workers had written
   `submission.json` + `README.md` at the final refresh** (w02, w05, w06, w07,
   w09, w10, w11; w01, w03, w04, w08 still missing at cutoff). **No worker
   produced an `npa_degree4` manifest, an explicit SDP receipt
   (`sdp_receipt_v1`), a CLARABEL primal/dual vector pair, or a dual-eigenvalue
   certificate.** The final audit scan (44 `.py`, 28 `.json` present) found
   **0 evaluated SDP receipts, 0 manifest passes, 0 accepted by the Pod-6
   shared verifier, and 0 SCS-only claim flags**; the only SCS witness JSON is
   w08's baseline copy.
2. **The only saved m=11 SDP point is SCS-only and is rejected for
   certificates.** I recomputed the old campaign degree-3 witness from its
   stored 392-vector exactly (all 9 scalar residuals, all 12 block minima and
   the 540×540 full M/L eigenvalues reproduce the stored numbers). Its worst
   block eigenvalue is **−1.92035e−9** and its full-L minimum is
   **−1.92035e−9**: a numerical pseudo-moment, not feasible, not a code, not a
   certificate. Solver tag `SCS` → `rejected_scs_only_diagnostic`.
3. **The m=10 baseline CLARABEL record reproduces bit-for-bit** under the old
   campaign's warning-catching wrapper: status `optimal_inaccurate`,
   `p = 0.02040816326787014`, `S−p = 7.5512e−11`, equality residual
   `6.3443e−13`, worst block eigenvalue `−4.29567e−13`. Every block eigenvalue
   and scalar residual equals the stored value to 0.0 absolute difference.
   However, under raw `-W error` without warning capture, the same run raises
   `UserWarning: Solution may be inaccurate` and leaves no usable status/x;
   CLARABEL at this problem size is fragile on this machine (~139 s vs the old
   ~10 s).
4. **m=11 CLARABEL is not an infeasibility certificate.** Fresh rerun:
   unscaled `max p` ends in `SolverError` (status None, no x, 146 s); scaled
   fixed `p=0.001` ends `optimal_inaccurate` with `S=0.0003694 < p=0.001`
   (`S−p = −6.306e−4`), equality residual `1.17e−13`, worst block
   eigenvalue **−1.08955e−6** (`B2_triv`), i.e. PSD violated at 1e−6. Both
   match the old stored residuals to 0.0 abs diff. This is neither a code nor
   a proof of m=11 infeasibility.
5. **Available non-baseline artifacts are useful structural/numerical
   diagnostics but do not decide alpha*.** They are listed per seat in §3.
   No overclaim of a proof was written by any worker; the red-team findings
   are missing deliverables, one misleading summary key in w10, and several
   incomplete/empty logs. Details in §4.
6. **Scope:** all observed files are under the allowed upper agent directories
   (or the lead's `agents/lq-pod4-upper` / top-level `ROSTER*`,
   `COORDINATION.md`). No `__pycache__`/`.pyc`, no unexpected top-level files,
   no old-campaign modifications in the last hour. Lower half and other pods
   were not read.

---

## 2. Baseline degree-3 receipt recomputation (old campaign) — certified numbers

Source: old campaign `results/npa2_sdp.json` (read-only), reconstructed with
the old `checks/npa2_sdp.py` imported read-only. Full detail in
`outputs/baseline_receipt.json`; fresh CLARABEL runs in
`outputs/baseline_clarabel_fresh.json`.

| Check | Recomputed | Stored | Match |
| :--- | :--- | :--- | :--- |
| 10 localizing block sizes | `[21,10,6,3,12,6,12,6,24,12]`, sum 112 | same | exact |
| 2 level-2 block sizes | `[50,49]`; full 540×540 | same | exact |
| sum-identity rows / rank | 50 / 24; +3 closed-orbit b zeros +1 S_a=S_b → rank 27 | 50 / 24 | exact |
| m=11 SCS p=0.0005 worst block eig | **−1.920352989609255e−9** (E_triv) | −1.920352989609250e−9 | yes |
| m=11 SCS max equality residual | 3.823800034474887e−13 | same | exact |
| m=11 SCS max inequality violation | 1.488785721495739e−13 | (max_abs_b_closed) | exact |
| m=11 full M min eig (540×540) | −1.6619323781374184e−12 | same | 0.0 abs diff |
| m=11 full L min eig (540×540) | **−1.920352989609279e−9** | same | 0.0 abs diff |
| m=11 full M/L dims | 540 / 540 | 540 / 540 | exact |
| m=10 CLARABEL status/objective | `optimal_inaccurate`, p=0.02040816326787014 | same | exact |
| m=10 worst block eig | −4.295672620045006e−13 | same | 0.0 abs diff |
| m=10 max equality residual | 6.344298001580368e−13 | same | 0.0 abs diff |
| m=11 CLARABEL unscaled max p | status None / `SolverError`, no x (146.5 s) | NumericalError recorded | consistent |
| m=11 CLARABEL scaled fixed p=0.001 | `optimal_inaccurate`, S−p=−6.3056e−4, worst eig **−1.0895516223624263e−6** | same | 0.0 abs diff |

Baseline verdicts:
- m=11 SCS witness → **`rejected_scs_only_diagnostic`**; requires no correction
  to the old README (it already labels it numerical-only, not a code).
- m=10 CLARABEL calibration → numerical feasibility at `optimal_inaccurate`
  with worst eig −4.3e−13 (not a proof; classical Hales 10-code is the actual
  lower benchmark).
- m=11 CLARABEL → no certificate; status failure is not infeasibility.
- Old README/JSON internal consistency: **all recomputed quantities match**.
- Note: the old m=10 JSON saved no `x_vector`; recomputation above is from a
  fresh CLARABEL solve, not from saved data.

---

## 3. Per-seat audit ledger (final refresh 22:13 EST)

At the final refresh, **7 / 11 workers had written `submission.json` and
`README.md`**: w02, w05, w06, w07, w09, w10, w11. Missing at cutoff: **w01,
w03, w04, w08**. The table lists what actually exists and how it is classified
by this red team. **Certified** means independently recomputed by this checker
(or exact arithmetic reproduced from stored inputs); **numerical-only** means
float diagnostics without a CLARABEL dual receipt; **absent** means the
contracted deliverable is missing.

| Seat | Submission / files present | Evidence / recomputed facts | Classification |
| ---: | :--- | :--- | :--- |
| w01 | **no submission/README**; scripts + 2 logs | m=2 k=4 orbit space: states 119024, slots 20564, row rank 1035 (mod 1e9+7), quotient dim 19529; m=3 states 208292, slots 32049, rows 293264/nnz 21671570 (incomplete, no final rank) | numerical/exploratory counts only; no SDP receipt; **submission missing** |
| w02 | **submission + README**, status `computer-assisted (exact arithmetic)`; `outputs/block_structure.json`, `orbit_counts.json` | Independently recomputed from `block_structure.json`: 20 irreps with Σdim²=392; cyclic orbit counts k=1..4 = 1, 17, 371, 33784 (npair 0,0,144,15729); degree-4 M2 reduction = **80 blocks, max 148, Σsize²=226483** at m=10,11, reconstructed dim 240591 (m=10) / 291061 (m=11). Message-sum relation rank 2340 (w01 mod-1e9+7 run; quotient dim 31444). No SDP solved; submission says no CLARABEL run | exact structural counts certified by independent recomputation from JSON; **no certificate / no SDP solution** |
| w03 | **no submission/README**; 4+ scripts, `orbit_counts_k4_m11.json`, 0-byte `.time.txt` | k=4 m=11 cyclic orbits: nonzero 33784, zero 22878, by shape (1,1,1,1):1735, (2,1,1):11485, (2,2):6858, (3,1):9856, (4,):3850; sums 33784 | structural counts only; no final verify output; **submission missing** |
| w04 | **no submission/README**; `explicit_sdp.py`, `npa2_explicit.py` | no output JSON/log; dual extraction / exact dual receipt not produced | absent outputs; no CLARABEL receipt; **submission missing** |
| w05 | **submission + README**, status `numerical`; `outputs/conditioning.json`; `deg4_X_m11.log` (73 bytes, aborted/no solver output) | Direct CLARABEL API (no SCS, no CVXPY canonicalisation) self-tested on small SDPs; degree-3 m=10 positive control AlmostSolved p=0.020408163407913, eq residual 4.29e−13, ineq 6.99e−9, min primal eig −1.22e−12, dual objective 0.02040817141554, **dual min eig −1.20e−6**, dual stationarity 1.00e−4, iterations ~18. Degree-4 mode X (412 vars/22 blocks) and full w06 K (4957 vars/10 doubled blocks) built but **no m=11/degree-4 outcome**; aborted at root wrap-up. No certificate claimed | numerical positive control corroborates old m=10; dual margin negative, not a certificate; **no m=11 claim** |
| w06 | **submission + README**, status `numerical`; `notes/DEFINITIONS.md`, `clique_localizers.py`, outputs JSON | Exact degree-4 clique-localizer audit for Q0={(0,0),(0,1),(1,0),(1,1)} and message 0: K0(Q0)=[[L_{H²},L_{H B0}],[L_{B0 H},L_{B0²}]]⪰0, equivalently L_{(cH+dB0)²}≥0; new functionals X[b,c]=τ(A_b H² A_c), T[b,c]=τ(A_b H B0 A_c), E[b,c]=τ(A_b B0² A_c); exact orbit counts 20/1463/3082; m=3 full-vs-reduced validation only. CVXPY/CLARABEL m=3 attempt killed after ~6m26s with no status; m=10/m=11 not solved. Submission explicitly: “No upper bound, no certificate, no code.” | exact structural formulation + m=3 validation, numerical only; **no certificate** |
| w07 | **submission + README**, status `proved (written proof)`; `gap_operator.py`, `outputs/gap_operator.json/log` | Claims proved local lemmas L3 (ψ ≥ ‖R‖₁²/(1+√t)² ≥ (1−√t)²) and L4 (u=Tr(B²)≤s=Tr(HB)≤(ρ+u)/2≤ρ≤1; t≤F≤√t; F≥Σ‖A_i‖₂≥√u) plus exact global sum rules Σ_Q V_Q=4mH, Σ_Q R_Q=DH; refuted 8 candidate local inequalities with explicit matrices. Machine evidence: 5000 valid local samples, 0 violations, 3011 indefinite R; candidates false — `‖R‖_1≤2d` (44 violations, max excess 0.121), `F²≥Tr(HB)` (685), `ψ≤2d−‖R‖₁` (67), `p≥2q` (18), etc. Global calibrations Hales n=5 D=5/Σψ=5 (W1/W2 False), n=7/n=9 D=9. Strip exact trace 3.0. **No global D≥9 proof; no m=11 exclusion**; written lemmas not independently proof-checked by this seat (self-verified only) | scoped `proved (written proof)` for local lemmas/identities + sample numerical checks; **not a certificate for alpha*** |
| w08 | **no submission/README**; 9+ scripts/logs, `outputs/baseline_m11_x_p0.0005.json` | baseline file is a copy of the old SCS x_vector (392 floats, p=0.0005, source cited); strip logs: C7 d=4 ranks (1,2,2,2,2,2,2) sum 13 loss 0.3527; (2,...,2) sum 14 loss 0.6983; C5 d=4 rank (2,2,1,2,1) sum 8 loss 9.5e−21 | **SCS-only** baseline copy → rejected for certificates; strip search numerical only; **submission missing** |
| w09 | **submission + README**, status `computer-assisted (exact arithmetic)`; `baseline_audit.py`, `outputs/baseline_audit.json/.log` | Independent baseline audit **52/52** consistency checks. Exact graph counts: 49 vertices, 196 edges, closed neighborhood 9, 49 maximal 4-cliques = all 2×2 squares, each vertex in 4 squares. Reproduced 392 params (21 level-1 + 371 third), 389 free, localizing blocks sum 112, equality rank 27 = 3 b-closed + 1 level-2 + 23 third sums. D4 multiplicities (10,3,6,6,12). Full reconstruction m3/m10/m11 residual ≤1.21e−13. Fresh CLARABEL m10/m11 all status None (SolverError/no x); SCS p=0.0005 gave min eig **−1.70985e−9** (new SCS point), full M min −2.17e−12. Self-declared no proof of α*≤10 or ≥11 | strong **exact structural + numerical reproducibility**; fresh CLARABEL gives no feasible point; SCS-only diagnostic; **no certificate** |
| w10 | **submission + README**, status `numerical`; `alt_bounds.py`, `outputs/alt_bounds.json` | θ(C7²)=11.006915699018139 (closed form), Fourier LP 11.006915699018135, θ′ SDP via CLARABEL `optimal` value 11.006915829155902, θ SDP CLARABEL `optimal_inaccurate`; θ(strip)=3.3176672080; pairwise strip LP 3.5; scalar trace LP m_max 12.25; D≡1 mod 4, D=9 at m=10, D=5 at m=11. Degree-4 invariant dims: word space 242551, dual X 174277, localizer Y 1666 | **numerical + exact-arithmetic analysis**; `proved_new_theorem_here: False`; θ-bound gives only the known floor α*≤11. No m=11 exclusion. Key `best_proven_upper_bound_from_this_seat` is misleading wording — flag only |
| w11 (this seat) | **submission + README**, status `numerical`; checker + selftest + baseline rerun + audit outputs | selftest 7/7 pass; baseline m11 SCS recomputation all-match; fresh CLARABEL reproduces m10/m11 legacy status/residuals bit-for-bit; final audit of 11 seats: 7 submissions, 0 receipts, 0 SCS-only flags, 0 overclaim flags | audit tooling + evidence ledger; no mathematical exclusion claim |

Lead directory `agents/lq-pod4-upper/`: strip-defect exact arithmetic
(`D=n²−4m`, `S_a=D/7=7−2Tr V_{P_a}`, `S_a≥1 iff m≤10`) and strip projection
probes (`strip_projection_probe*.json`). These are consistent with w10's
`D≡1 mod 4` arithmetic and w07's strip tests. They are not an SDP certificate
for m=11 exclusion (the lead README itself labels the projection probe a
numerical observation only).

### What would count as a certified upper claim here

For a degree-4 NPA exclusion `alpha*(C7⊠²) ≤ 10`, the upper half would need at
minimum: an `npa_degree4` manifest with `claim_type="upper"`, **level 4**,
**CLARABEL-only** solver record, primal and dual objectives agreeing to
≤1e−6, residuals ≤1e−6, PSD block minima ≥−1e−7, and a `dual_receipt` whose
SHA-256-pinned matrix eigenvalues recompute to PSD with
`margin = threshold − dual_objective ≥ 1e−6`. None exists. Moreover, for my
checker to call residuals/objective *independently recomputed* (rather than
manifest-claimed), the raw affine SDP data (blocks, equalities, multipliers
and x) must be stored; the shared verifier's `npa_degree4` schema only
validates the declared dual PSD matrices and declared objectives/residuals.
Any future manifest without raw vectors will be flagged as
`numerical_manifest_only`, never as an exact certificate.

---

## 4. Overclaims, solver discipline, inconsistencies, blockers

**Certified claims:** exact structural counts independently recomputed here
(w02's 80-block/20-irrep degree-4 counts, w09's 52/52 old-campaign counts,
w10's D≡1 mod 4 strip arithmetic, w01/w03 orbit counts) plus bit-for-bit
numerical reproduction of the old degree-3 records. **No `alpha*(C7⊠²) ≤ 10`
certificate; no m=11 POVM code; no global Gap-Lemma proof.**

**Numerical-only claims / artifacts:** all SDP points (old m=10 CLARABEL
calibration; w05 direct-CLARABEL m=10 control; old/w08/w09 m=11 SCS
near-feasible points; w10 θ/θ′ values), w06 degree-4 localizer formulation
and m=3 validation, w07 local sample checks/refutations and strip tests,
w01/w02/w03/w08 orbit/strip diagnostics. These are labeled numerical or
exploratory by their authors (w07's written-proof status is scoped to local
lemmas only); no agent claimed a degree-4 exclusion or global Gap proof.

**Solver-discipline findings:**
- No CLARABEL degree-4 solution or dual receipt exists anywhere in the upper
  half. Every m=11 positive-p point found is **SCS-only** (old p=0.0005;
  w09 fresh p=0.0005/p=0.001), therefore rejected for certificate status.
- CLARABEL is used only for baseline m=10 calibration and w10 θ/θ′ SDPs.
  Both w10 values are known analytic θ bounds; neither excludes m=11.
- CLARABEL m=11 unscaled: `SolverError`; scaled fixed-p: `optimal_inaccurate`
  with PSD slack −1.09e−6. Solver success/status is not infeasibility.
- Running CLARABEL under raw `-W error` without a warning-capturing wrapper
  aborts before returning a usable status/x (`UserWarning` becomes an
  exception; my strict rerun recorded status None and no x). The old
  campaign's own `_solve_sdp` captures warnings, which reproduces the legacy
  record. This is a reproducibility fragility, not a new numerical result.

**Overclaim / wording flags (no false theorem found):**
- w10 `summary.best_proven_upper_bound_from_this_seat` says “proven … via
  theta′ = 11.0069 < 12, numerical SDP + exact theta closed form”. The bound
  `alpha*(C7⊠²) ≤ 11` is the known Beigi/θ floor, not a new proven theorem
  from this seat; the same summary already sets
  `proved_new_theorem_here: False`. Treat the key as a misleading label only.
- w07 `strip_search.log` is an incomplete rank-pattern scan (40 of 91 and 40
  of 239 shapes for d=5/6); its “no feasible >3d” line must not be read as a
  proof.
- w03 `orbit_counts_k4_m11.time.txt` and w05 `deg4_X_m11.log` are 0-byte
  files; they are placeholders/empty logs, not evidence.
- At the final refresh **4 / 11 workers still lacked `submission.json` /
  `README.md`** (w01, w03, w04, w08). The 7 submitted files have all required
  fields, valid statuses, and no missing file references; no `npa_degree4`
  manifest or `sdp_receipt_v1` receipt was submitted. This is an
  evidence-contract blocker for the four missing seats, not a solver issue.
- w05's direct-CLARABEL m=10 control has dual min eig ≈ −1.20e−6 and
  stationarity ≈1.0e−4: useful numerical corroboration, not a dual
  certificate. w06 is formulation-only (CVXPY m=3 attempt killed, no status).
- w07's `proved (written proof)` status is properly scoped to local lemmas
  L3/L4 and exact global sum identities; it does **not** claim the global
  Gap Lemma `D≥9`. Its refuted candidates are backed by explicit local
  matrices in `outputs/gap_operator.json`; the written proofs themselves are
  self-verified only and not independently kernel/Lean-checked.

**Blockers at cutoff:**
1. No finished degree-4 NPA primal/dual solve or manifest; no raw blocks or
   dual multiplier data for an independent residual check.
2. Four workers (w01, w03, w04, w08) had no `submission.json` / `README.md`;
   w01/w03 have exploratory counts only, w04 scripts only, w08 has an SCS-only
   baseline copy plus strip diagnostics.
3. m=11 SCS near-feasibility (min eig ≈ −1.7e−9 to −1.9e−9) remains below
   zero; no exact/rational or interval dual certificate. Direct CLARABEL m=11
   either fails (`SolverError`) or yields negative PSD margins (w05 dual
   min eig −1.20e−6; baseline scaled fixed-p worst block −1.09e−6).
4. Global Gap Lemma `Σ_Q d(Q) ≥ 9` remains unproved: w07 proves only local
   summand lemmas and refutes 8 candidate inequalities; the classical Hales
   n=7 attainment D=9 is a calibration, not a proof for general POVMs.

---

## 5. Scope / out-of-scope write check (observable)

- All observed files lie under `upper/agents/lq-p4u-w01` … `w11`, the lead's
  `upper/agents/lq-pod4-upper` (listed as the lead's directory in
  `ROSTER.json`), or top-level `upper/{COORDINATION.md,ROSTER.json,ROSTER.md}`
  (lead-owned). `files_outside_agent_dirs: []`.
- `unexpected_agent_dirs: ["lq-pod4-upper"]` is only the lead's own directory
  under `agents/`; it is expected from the roster and contains lead analysis.
- No `__pycache__` or `.pyc` anywhere under `upper/`; all 36 Python files
  present at the final scan parse/compile under the locked interpreter.
- Old campaign files modified within the last hour: **none**
  (`old_campaign_files_modified_last_hour: []`).
- I did not read `lower/` or other pods' outputs. This is an observational
  check of locations/mtimes only; it cannot attribute who wrote each file.

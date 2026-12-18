# Step 22 · Round 3 deep dive — spectral_architect: H22-015 mixed Lovász–Motzkin affineness

Seat: spectral_architect (task-15) · anchor 110162c · 2026-12-16 · wrote only this seat dir.
New files: w3_*.py, results/w3_best_*.json (22 cells). README.md and ROUND2_CROSS.md untouched.
No commits; CPU only (OMP/OPENBLAS/MKL threads=8); **no running jobs** (all searches finished).

## 0. Bottom line

- **Affineness of θ ↦ log Θ_mix(θ): NOT settled; no deviation found.** Best (6,3) point is
  **Ψ_{6,3}=1227.873077 (root 3.272344)** vs chord threshold 1263.827721 (root 3.288122):
  ratio 0.97155, **2.8% short in Ψ**. The "cheapest possible refutation" did NOT fire.
- New d=4,5,6 values computed with multistart (table §2): d=4 improved the record at k=1
  (116.162 vs 115.915); d=5 k=1,2 and all d=6 cells are new; (5,3),(5,4),(3,1),(4,3) reproduce
  the record exactly; (4,2) fell 0.015% short of the record's empirical 111.725257.
- Affineness consistency: let b = logΘ_mix(1) − logθ (≤0 since f≤logθ). Affine ⇔ f(θ)=logθ+θb.
  Each value gives b ≥ b_obs(θ)=(logΨ^{1/d}−logθ)/θ. **max b_obs = −0.020723** ((6,5));
  allowed from Θ_mix(1)≥Θ≥Θ_lo is b ≥ log(Θ_lo/θ)=−0.017890. max b_obs is below the allowed
  floor ⇒ **all data remain consistent with affine** (no contradiction).
- Caveat on the (6,3) criterion: root>3.288122 would only force Θ_mix(1)>Θ_lo (the affine endpoint
  f(1) is not pinned to logΘ_lo); a true refutation needs a value above the affine line at the
  true endpoint (or b_obs>0, impossible since Ψ≤θ^d). See §3.
- Controls: **G0 flat null passes** analytically (uniform measure gives Ψ=θ^{d−k}(7/3)^k ≥θ^d,
  no spurious gain; e.g. (2,1) uniform = 7.741 = rep_tracial's uniform-start value). **G27 analogue
  NOT run** (w3_g27_control.py written, not executed before wrap-up; flagged open control).
- Corrected small cell: exact subset enumeration gives Ψ_{1,0}=θ and Ψ_{1,1}=3 (support {0,2,4});
  the r2 value 7/3 came from a uniform-start local min. (2,1)=7+θ exact anchor.
- Remaining job: none. The last search (alt codes wa-1109 and 33×33 product, 20 blur seeds each)
  finished at 17:13 with no improvement over 1227.873077.

## 1. Setup and method

Definitions (Stage-26 cycle 21): L = I + u1 A(C7), u1=1/(2cos(pi/7))=0.5549581321;
Q = I + A(C7); M_{d,k} = L^{⊗(d−k)} ⊗ Q^{⊗k}; Ψ_{d,k} = 1 / min_{p∈Δ} pᵀ M_{d,k} p;
Θ_mix(θ)=lim_{k/d→θ} Ψ_{d,k}^{1/d}; f(θ)=log Θ_mix(θ). Chord threshold (θ=k/d):
C_{d,k}=θ^{d−k} Θ_lo^k, Θ_lo=3.2588407547461085; root(C_{d,k}) is the number to beat.

- Fast apply_mixed via banded rolls: (Lv)_i = v_i + u1(v_{i−1}+v_{i+1}) etc., O(d·7^d);
  validated against tensordot (3e−18) and against the cycle21 witnesses: rebuilt p from the
  recorded KKT supports gives Ψ_{3,1}=34.7248708858, Ψ_{5,4}=368.2077509432 exactly.
- Local solver: record-style multiplicative polish (max_iter 2500) + support KKT solve
  M_SS w=1 (accept if w>0). KKT check: E−g_min < 1e-8 (usually ~1e−18); local stationarity
  only — the QP is nonconvex (lambda_min(M_{2,1})=−1.692), so all values are "best found
  local KKT points", not global certificates.
- Multistart: (a) blurred independent-set seeds from the stage12 code seeds (d4=108,d5=367,
  d6=1109), all C(d,k) axis choices (record build_blurred_IS, blur .04); (b) tensor products of
  lower-d best cells (all splits); (c) random Dirichlet/sparse starts; (d) multiplicative
  perturbations and β-continuation. Initialisations that fail are logged in the scripts.
- Reproduced anchors: Ψ_{2,1}=7+θ=10.3176672074; Ψ_{3,1}=34.7248708858; Ψ_{3,2}=30+θ=33.3176672074;
  Ψ_{4,3}=33θ=109.483017844; Ψ_{5,3}=370.101339386; Ψ_{5,4}=368.207750943; Ψ_{2,2}=10; Ψ_{3,3}=33.
  (w3_validate.py, w3_record_allpidx.py.)

## 2. Values (best found; d=4,5,6 highlighted)

| d | k | θ | Ψ_{d,k} | root | chord root | ratio |
|---|---|---:|---:|---:|---:|---:|
| 4 | 1 | .250 | 116.162210 | 3.282965 | 3.302862 | 0.97612 |
| 4 | 2 | .500 | 111.708451 | 3.251034 | 3.288122 | 0.95564 |
| 4 | 3 | .750 | 109.483018 | 3.234720 | 3.273449 | 0.95351 |
| 5 | 1 | .200 | 381.788780 | 3.283709 | 3.305818 | 0.96701 |
| 5 | 2 | .400 | 372.949180 | 3.268360 | 3.294010 | 0.96167 |
| 5 | 3 | .600 | 370.101339 | 3.263354 | 3.282245 | 0.97155 |
| 5 | 4 | .800 | 368.207751 | 3.260007 | 3.270522 | 0.98403 |
| 6 | 1 | .167 | 1266.663651 | 3.289351 | 3.307790 | 0.96702 |
| 6 | 2 | .333 | 1237.321265 | 3.276527 | 3.297941 | 0.96167 |
| 6 | 3 | .500 | 1227.873077 | 3.272344 | 3.288122 | 0.97155 |
| 6 | 4 | .667 | 1221.590781 | 3.269547 | 3.278333 | 0.98403 |
| 6 | 5 | .833 | 1202.260124 | 3.260867 | 3.268572 | 0.98594 |

- k=0 cells: Ψ_{d,0}=θ^d exactly (ratio 1; equality at θ=0; e.g. Ψ_{6,0}=1333.511977=θ^6).
  Small cells: (1,0)=θ, (1,1)=3, (2,1)=7+θ, (2,2)=10, (3,1)=34.724871, (3,2)=30+θ, (3,3)=33.
- Record comparison: (4,1): 116.162210 vs record draft 115.915 (+0.21%); (4,2): 111.708451 vs
  record 111.725257 (record not reproduced, −0.015%); (4,3),(5,3),(5,4): exact match.
  (5,1),(5,2), all d=6 values are new (no record).
- **No value exceeds its chord root** (all ratios ≤ 0.98403). So no affineness refutation.
- (6,3) provenance: tensor (5,3)⊗(1,0) = 370.101339·θ = 1227.873077 (exact KKT, g_min=E to
  3e−19); 20 seed-code blurs give at most 1213.74; tensor splits (4,3)+(2,0)=1198.9,
  (4,2)+(2,1)=1152.6, (3,2)+(3,1)=1157.0, (4,1)+(2,2)=1161.6, (3,3)+(3,0)=1205.1; all local
  solves stay at their init value. 12 multiplicative perturbations (σ up to 1.28) and β
  continuation return 1227.873077. Alt-code blurs (wa-1109 6-dim code, 33×33 product) no gain.
- Reproduce the "anchor" (2,1): quick local search from Dirichlet gives 10.317667207394 exactly;
  the saved blur file has 10.317666205 (1e−6 low) — use the anchor value.
- (4,1) improved vs record via seed-code blur (w3_run_cell after seed patch). (4,2),(4,3) were
  only reached via the stage12 seed_d4_108 blur; (4,3) also via tensor (3,3)⊗(1,0).

## 3. Affineness analysis (what the data say and do not say)

Let b := logΘ_mix(1) − logθ. Since f(θ)≤logθ (Θ_mix≤θ) one has b≤0. Affine ⇒ f(θ)=logθ+θb.
For every observed lower bound f(θ) ≥ logΨ^{1/d}/d = r:
  b ≥ b_obs(θ) := (r − logθ)/θ.
Computed b_obs (all 22 cells; w3_affine_analysis.py): runs from −0.0647 ((2,1)) up to
**−0.020723 ((6,5))**; next best −0.02192 ((5,4),(6,4)), −0.02751 ((5,3),(6,3)), −0.03743 (5,2,6,2).
The theorem Θ_mix(1) ≥ Θ ≥ Θ_lo gives the allowed floor b ≥ log(Θ_lo/θ) = −0.017890.
Since max b_obs = −0.020723 < −0.017890, **no contradiction**: affine remains consistent, with
b ∈ [−0.017890, 0] (i.e. Θ_mix(1) ∈ [Θ_lo, θ]).
Equivalently: all finite-d roots lie below chord_lo; the largest ratios are .98594 (6,5),
.98403 (5,4 / 6,4), .97612 (4,1). To beat the chord_lo at some θ one would need a value with
b_obs > −0.017890 (at (6,3): root > 3.288122, i.e. Ψ>1263.8277); we are 2.8% short there.
CAVEAT: because the true endpoint f(1)=logΘ_mix(1) is not pinned to logΘ_lo (Θ is unknown in
[Θ_lo,θ]), even a value above chord_lo would only imply Θ_mix(1)>Θ_lo; it would not by itself
contradict affinity. A genuine refutation needs a value above the affine line at the true endpoint,
or b_obs>0 — impossible since Ψ_{d,k}≤θ^d. Affineness therefore cannot be settled by finite-d
lower bounds alone; it needs the all-d limit / an upper-bound argument.
Status: **OPEN**. No deviation found.

## 4. Controls

- **G0 (flat null) — analytic, PASS.** Uniform p: pᵀM_{d,k}p = θ^{−(d−k)}(3/7)^k, so
  Ψ_flat = θ^{d−k}(7/3)^k ≥ θ^d: the flat ghost only gives the trivial bound (no spurious
  improvement). Same number as rep_tracial's uniform-start local value for (2,1): 7.741.
  The bound also uses exact zero conflict (M=0 on non-edges), so conflict-bearing soft sets
  cannot satisfy the witness inequality.
- **G27 (≤7) — NOT RUN (flagged).** w3_g27_control.py is written: L27=I+0.2A27 (uniform gives
  θ(G27)=9), Q27=I+A27, mixed family analog on SRG(27,10,1,5), Ψ_{1,1}, Ψ_{2,1} to be computed.
  It was not executed before the wrap-up call. The mixed-LM family is C7-specific; the '≤7'
  calibration is a spectral-point test, so its exact reading for this all-d family needed care.
- **G1 (C5)** (record, not re-run this round): Ψ_{d,k}(C5)=5^{d/2}; W32.3 N/A (Θ_mix is an
  all-d bound family, not a multiplicative spectral point).
- All values reproduce the recorded anchors (see §1), and no value violates the corridor
  (Ψ_{d,k}≥α_d? e.g. Ψ_{4,3}=109.483 ≥ α₄≥108; Ψ_{5,4}=368.208 ≥367).

## 5. Disposition and next steps

- H22-015: **tested, affineness still OPEN**. (6,3) did not refute; no deviation. The most
  defensible statement: all 22 computed values are consistent with the affine hypothesis with
  b∈[−0.01789,0]; observed b_obs are just short of the allowed floor (gap 0.0028 in b).
- Highest-value next steps: (i) push (6,3) by ≥2.8% in Ψ (a genuinely better multi-start /
  structured ansatz, e.g. non-tensor support) — the only cheap possible refutation; (ii) pin
  Θ_mix(1) (compute Ψ_{d,d}, d=4,5,6; if Ψ_{d,d}=α_d, then endpoint f(1)=logΘ and the test
  becomes sharp); (iii) prove affineness (upper bound f≤chord) or strict concavity.
- What would refute: b_obs>0 (impossible) or a value above the true affine endpoint line.
- Remaining job: none. (Alt-code search finished 17:13, no change. No background jobs.)

## 6. Files (this round)

w3_mixed.py (fast apply/energy), w3_search.py (polish, KKT, inits), w3_run_cell.py (cell search),
w3_validate.py, w3_record_allpidx.py (anchor reproduction), w3_fillsmall.py, w3_fill6.py,
w3_set60.py, w3_tensor63*.py, w3_pert63.py, w3_exp54.py, w3_altcode63.py, w3_d1exact.py,
w3_affine_analysis.py, w3_table*.py, w3_g27_control.py (written, NOT run);
results/w3_best_<d>_<k>.json/.npy for 22 cells, results/w3_best_6_3.* = 1227.873077.
Caveat: some candidate files (w3_smallcells.py, w3_smallsearch for 1,1) are superseded by w3_d1exact.py;
the value 1,1 was corrected to 3.0.

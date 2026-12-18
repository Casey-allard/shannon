# Digest 08 — research/02_discovery_stages/stage7 … stage16 and charter_p1 … charter_p4

Reader digest for the full-program review (brief: `00_REVIEW_BRIEF.md`). Written incrementally, stage by stage.
Section numbering of the brief (1 Coverage … 8 Objects on disk) is assembled at the END of this file
("CONSOLIDATED SECTIONS"); the per-stage notes that come first are the chronological account (brief §2) with
the per-stage results / mechanisms / open threads recorded where they were read.

Status vocabulary used below is the source's own: "Lean" = pure-kernel Lean 4 in `ShannonC7/`; "exact" = integer /
CP-SAT OPTIMAL / exact rational; "numerical" = floating solver or Monte-Carlo; "GPU-negative" = a search that
found nothing (never a proof of impossibility).

---

## PER-STAGE NOTES (chronological account)

### Stage 7 (4 reports; `research/02_discovery_stages/stage7/`) — four "priorities" after Stage 6

Context taken from the files: the lower-bound machinery is the BPZ / layered-substitution tower built on a
5-dimensional 7-letter "realisation" `baseR5` with letter counts `B=359, N=322, A=19, D=26, O=8, H=8, V=8`
(705-vertex hull `H_705 = I0 ∪ I1 ∪ X ∪ O` inside C7^5), whose exact tower rate is `3.2588201828`; the Lean
record at that time was Wave 25, `3.258839180620259`.

**7-P1 `lb_refined_bpz/REPORT.md` — can the 7-letter alphabet be refined?**
Split frontier letters {A,D,H,V,O} into separation-signature classes or singletons.
- weighted Lovász ceiling of the letter graph: `ϑ_w(Γ_ns) = 367.817755` (m=7) → `368.430322` (m=63, losslessly
  twin-merged to m=40); fractional clique-cover `χ̄_fw(G_63,w) = 371.000000`; clique-LP at q=2 = `137,641`. (numerical/LP)
- exact q=2 (d=10) optimum for base7, sig-partitioned (m=13), sig-noO (m=9): `134,753` (CP-SAT OPTIMAL).
  For m=63 singleton alphabet: warm CP-SAT `best = 134,753`, **solver upper bound `135,080 < 135,092`** (the
  d=10 count needed to beat Wave 25). Status FEASIBLE with proven ub (exact solver bound, not Lean).
- compact merges m=14 / m=11: q2 = `134,721` OPTIMAL; q3 best `49,436,314` / `49,456,244` vs target `49,652,823`
  (q3 only FEASIBLE; ub `50,789,331` / `50,285,700` — so q3 is NOT closed by bound, only by search).
- **`α(H_705) = 367` (CP-SAT OPTIMAL)**; fast-SCS `ϑ(H_705) ≈ 367.5744` (status `optimal_inaccurate`).
- Conclusion in source: sub-partitioning baseR5's fixed 705 vertices cannot beat Wave 25 at q=2; any gain must
  change the cores (B,N) or the triple (I0,I1,X) jointly. Ended: closed at q=2 by exact bound; q=3 not proved.

**7-P2 `lb_asymmetric_bpz/REPORT.md` — joint asymmetric 3-phase (I0,I1,X) GPU search.**
1.28e9 moves, 512 replicas, 300 s on RTX 4090, 74 seed basins (baseR5, 16 automorphs, 48 asymmetric q=2 port
triples, shifted 367-crystals). Best returned to exact baseR5 `3.2588201828`. GPU-negative (not a proof).
Two pre-launch bugs fixed (overflow at d=660; reconstruction). GPU vs Python rate diff `6.13e-14`.

**7-P3 `lb_he0_e8/REPORT.md` — "HE0_2541" coupled 10-D search.**
HE0 is a 2541-vertex structured subgraph (`HE0 = C_7 × K_4` per the report; `bar_chi_f = 428.1667` in the log;
10-D cap `θ² = 143,003`). FFT scan over 3,840 symmetries: 0 complete embeddings of baseR5's I0 (max overlap
365/367); 7 exact translates of `ref367` lie in HE0. 7.65e9 GPU moves: best stays `134,689 = 367²` (0 edges,
CPU-verified). GPU-negative.

**7-P4 `ub_pisot_meandef/REPORT.md` — "pure-math UB-1/UB-2 moonshot". THE GALOIS MATERIAL OF THIS PARTITION.**
- *Galois triple-channel identities* (numerical to 1e-15, algebraically obvious): adjacency polynomial
  `x³ − 2x² − x + 1` has three real unit roots `r1 = γ = 0.5549581321 = 1/(2cos(π/7))`,
  `r2 = β = 2.2469796037`, `r3 = −0.8019377358`, `r1 r2 r3 = −1`, `(1+2r1)(1+2r2)(1+2r3) = −7`.
  Kernels `f_r = (1,r,0,0,0,0,r)` with Fourier values `φ_r(t) = (1+2r cos(2πt/7))/(1+2r)`:
  r1 kills frequency ±3 (the Lovász/Delsarte kernel, `ϑ/7·(1+2r1) = 1`); r2 kills ±2, `φ_{r2}(±3) = −r1`;
  r3 kills ±1, `φ_{r3}(±3) = −r2/r1 = −4.0489`.
- *Norm exclusion* (exact in principle; verified numerically d=1..5): for an independent set I ⊂ Z_7^d and
  y ∉ I, with `P_y(r) = Σ_{x∈I} K_r(y−x)`, `P_y(r1) − 1 ∈ Z[r1]∖{0}` hence
  `|Nm_{Q(γ)/Q}(P_y(r1) − 1)| ≥ 1`. Observed `min|Nm| = 1.000000` for d=1..5; `min|P_y(r1)−1|` decays
  0.1099 → 0.002065 at d=5. `E_off[P_y(r1)] = 1` always; `E_off[P_y(r2)]` grows like `(ϑ(1+2β)/7)^d = 2.6039^d`.
- *C5² falsifier*: I_5 = {(x,2x)} has η=0 and D₂=0 but puts 0 Fourier mass on {0,±2}²; so any theorem demanding
  concentration on the pure `{0,±3}^d` face (rather than the full Lovász zero-face {ξ: some ξ_i = ±3}) is false.
- *"Theorem: Poisson-Integer Collapse"* (paper argument + Monte-Carlo, 50,000 samples per d ∈ {5,8,12,16,20}):
  independent `n_k ~ Poisson((ϑ/7)^d C(d,k) 2^k)` satisfy every pointwise constraint used by the Stage-6 §6.2
  target (integrality, P_y(r1) ≠ 1, |Nm| ≥ 1, P_y(β) ≥ β, Σn_k ≤ 2^d w.h.p.) while
  `Var(P_y(r1)) ≤ (ϑ(1+2r1²)/7)^d = 0.76588682^d → 0`, so D_KL/d, D₂/d → 0 with η = 0.
  **Exact reason the route stopped: every inequality written only in single-point neighbour-multiplicities
  n_k(y) and the three conjugate values P_y(r_i) is satisfied by a product (Poisson) ghost at density (ϑ/7)^d.**
  Source labels this "rigorous closure"; the proof is a one-line variance bound plus Monte-Carlo — tier: proved on
  paper (short), numerically illustrated; not Lean.
- local-shell LP in `probe.log`: exact local-shell LP gives 3.5 per coordinate at d=1,2 (the χ̄_f wall).
- UB-2 audit: the "Euclidean geometry in the asymptotic spectrum of tensors" paper (path under `/mnt/nvme2tb/`)
  gives spectral points for tensors over a field; by "Bukh–Cox Theorem R1" (`minrk_F(C7^d) ≥ 3.5^d`) any
  linear-tensor spectral point is ≥ 3.5. Statement of what is needed: "multi-vertex spatial coupling" or a
  "genuinely non-linear asymptotic-spectrum point satisfying W32.3".
- Data inconsistency inside the source: REPORT §1 lists optimal sizes "3, 10, 33, 99, 367" and the logs use
  |I| = 100 and 99 at d=4, while the docstring and Stage 8 use α(C7^4) = 108. The d=4 rows of the Stage-7 tables
  were therefore computed on a NON-optimal 99/100-point set, not on a 108-point set.

### Stage 8 (3 reports; `research/02_discovery_stages/stage8/`) — three "doors"

**8-D1 `ub1_spatial_fiber/REPORT.md` — multi-vertex spatial coupling.**
- Dirichlet energy `E_dir/(2Var(P_1))` on optimal sets d=1..5: 0.624, 0.552, 0.495, 0.440, 0.427; adjacent-slice
  autocorrelation ≈ −0.78…−0.83; C5² has Var = E_dir = 0. (numerical; d=4 uses a 108-set here.)
- shared-vertex Bernoulli((ϑ/7)^d) field: analytic ratio `1 − 2r1/(1+2r1²) = 0.313152`, measured 0.3206…0.3139
  d=4..7; `Var(P_1) = ρ(1−ρ)(1+2r1²)^d` still → 0. **Reason for stop: two-point statistics across overlapping
  neighbourhoods cannot tell a Bernoulli ghost from a packing unless hard-core non-adjacency is imposed.**
- adjacent-slice transfer LP at d=2 (29 slice states, 127 transitions; HiGHS): max cycle-average weight
  `1.5` per slice = 10.5 per 7-cycle (vs α = 10, ϑ² = 11.0069) = the bipartite-cylinder bound `3.5·α(C7^{d−1})`.
  The report text at this point contains an unedited "Wait:" self-correction.
- Left open by source: "hard-core local independence constraints … with an obstruction across non-bipartite odd
  7-cycles in d coordinates simultaneously".

**8-D2 `ub2_degree3_tensor/REPORT.md` — degree-3/4 clique copositive tensors.**
`T_c(x,x,x) = Σx_u³ + 3cΣ(x_u²x_{u+1} + x_u x_{u+1}²)`, candidate bound `Θ ≤ μ_d(T_c^{⊗d})^{−1/(2d)}`.
- Waring identity `T_c = (1−2c)Σx_u³ + cΣ(x_u+x_{u+1})³` (exact) → fast Kronecker evaluator.
- `c_Hess = 1/(2(2cos(π/7) − 1)) = 0.623489801859` (uniform Hessian threshold; numerical ±1e-9).
- `c_ϑ = 2r1(1+r1)/3 = 0.575291106972` reproduces ϑ(C7); identity `T_{c_ϑ} = Q_1` on Δ_7 (max dev 2.8e-16) with
  `Q_1^{⊗d}(x,x,x) ≥ (xᵀM_1^{⊗d}x)² ≥ ϑ^{−2d}`, `M_1 = I + r1·A ⪰ 0` — i.e. at c_ϑ the cubic form is the Lovász bound.
- **C5 calibration kills it**: at c = 0.70, 0.75 the d=1 degree-6 SOS certificate passes (2.1926, 2.1320 < √5) but
  the d=2 optimum is √5 (the set I_5). So d=1 SOS certificates of T_c do not tensorize. (numerical, decisive.)
- C7: threshold where non-uniform minimisers appear drifts down with d: d=1 ≈ 0.615, d=2 ≈ 0.601, d=3 ≤ 0.595,
  d=5 broken at 0.6000 (Frank–Wolfe/mirror descent; numerical, local optimisation — a found violation is real,
  an unfound one is not a proof).
- degree-4 variants: same vulnerability; on C7^c the tensorizing weight window gives values > √5 → fails W32.3.
- Ended: closed by counterexample on C5 (for c above the Lovász value) — proved-impossible in the sense that the
  only tensorizing value found is the one equal to ϑ.

**8-D3 `lb_d6_and_cold_cores/REPORT.md` — two GPU lower-bound strikes.**
- 3A: start from the Lean `α(C7^6) ≥ 1109` witness (`Pow6Lower.lean`, 7 slices) + 20 derived seeds; 2.13e9
  multi-blocker moves; nothing reached 1110 (needs ≥ 1198 to beat Wave 25 at d=6). GPU-negative.
- 3B: cold triples outside H_705: best `367^{1/5} = 3.2578659668` (B=367, N=255, A=D=0) — random pairs of
  367-crystals lose all shared ports. GPU-negative.
- Open per source: "explicit algebraic or group-theoretic construction for d ≥ 6 (≥ 1,198 at d=6, ≥ 3,904 at
  d=7), OR a deliberately co-designed d=5 triple (B,N,A) outside H_705".

### Stage 9 (1 report + 1 script; `research/02_discovery_stages/stage9/wave26_lower/`) — Wave 26 Lean lower bound

- **Lean (pure kernel, axioms ⊆ {propext, Classical.choice, Quot.sound})**:
  `Θ(C7) ≥ 3258840066218353/10^15` (`ShannonC7.shannon_capacity_c7_lower_w26`, d = 340, 175-digit set size
  `m340Card_w26`), sharpness `10^(15·340)·m340Card_w26 < 3258840066218354^340`;
  `α(C7^20) ≥ 18,184,849,857` (`alpha_c7_pow20_ge_18184849857`, rate 3.2582581180).
- Construction: no new tables; a 4-state signature `sigR` (in-neighbourhood of N; of A∪D) with commutative
  `Vec4.conv`; `s2aProd` chains R20→…→R45; independent-set lists J20…J45 (exact cardinalities listed in the
  report); three pumping towers of dimensions 40, 75, 55 combined by `multiSubst [40,75,55] … S3b` into d=170,
  then `C2List_s3b` → d=340.
- `verify_w26_exact.py`: exact-integer Python re-derivation (exit 0). Lean build 2800 jobs.
- This is the number in CLAUDE.md §2 line 1 (3.258840066218353). It is superseded numerically by the later
  d=700 C23 checkpoint 3.2588407547 (not in this partition).

### Stage 10 (6 md, 5 py, 5 json, 5 log; `research/02_discovery_stages/stage10/`) — "Wave 4" 31-agent campaign, dated 2026-12-06

Three doors (UB-1 = packing obstruction on C7^d; UB-2 = submultiplicative functional Φ; LB) plus a diagnosis
track R1 ("why is C7 harder than C5; is there a shift past 6?"). In-repo: the four Stage-2 red-team syntheses,
the FINAL_REPORT, a MECHANISM_BLUEPRINT_AUDIT, and five "metadata probes" M1–M5.
**NOT in the repo:** all Stage-1 position papers (r1_*, ub1_*, ub2_*, lb_*, recon_*) and all six Stage-3
experiment reports (`stage3_ub1_exp1..3`, `stage3_lb_cpu_gates`, `stage3_lb_rank1b_gpu`, `stage3_lb_rank2_gpu`)
and their scripts (`audit_checks.py`, `test_h4_d2.py`, `audit_ub2_all.py`, …). They still exist on this machine
under `/home/callard/.gemini/antigravity-cli/brain/<uuid>/scratch/.agents/teamwork/<name>/` (e.g.
`…/6b2c62ce-…/stage3_ub1_exp1/report.md`, `…/a63e900b-…/stage3_ub1_exp2/report.md`,
`…/5b8b85a4-…/stage3_ub1_exp3/report.md`). I did not read them (outside the partition); every Stage-3 number
below is therefore as *quoted by* FINAL_REPORT, not as read in the primary report.

**R1 diagnosis (`syntheses/redteam_r1.md`, `FINAL_REPORT.md` §3)** — the "Four-Fold Structural Lock":
1. C5 ≅ C5^c (−1 is a square mod 5) vs C7 ≇ C7^c; the map f=(0,1,2,3,4,3,4) is a homomorphism C7→C5 so
   C7^c ≤_cohom C5; with Θ(C7⊠C7^c)=7 this gives the W32.3 corridor Φ(C7^c) ∈ (2.109916264, √5].
   (Precise quantifier, from r1 §1.1: the lower end holds for any submultiplicative sound bound beating ϑ(C7);
   the upper end √5 is forced only for Φ in the asymptotic spectrum, i.e. cohomomorphism-monotone.)
2. **Cubic Galois structure — an early form of the Step-19 Galois obstruction.** `λ_k = 7/(1+2r_k)`:
   `r = [0.55495813, 2.24697960, −0.80193774]` ↔ `λ = [3.31766721, 1.27412668, −11.59179389]`, roots of
   `X³ + 7X² − 49X + 49 = 0` (checked to 1e-13). Stated consequences: (a) since r2 > 1, every y ∉ I with a
   neighbour in I has P_y(r2) ≥ r2 > 1 ⇒ P_y(r1) ≠ 1 ("86.80% MeanDef"); (b) since |λ3| > ϑ, **ϑ(C7)^d is never
   rational and never the Perron eigenvalue of a finite non-negative integer transfer matrix**, cited to
   `ShannonC7/NonPerronBarrier.lean`, `CubicBounds.lean` (Lean, outside this partition). So α(C7^d) < ϑ^d for
   every finite d — a much weaker statement than "Θ < ϑ".
   For general odd n (r1 §2.2 Axis A): `r2(C_n) = 1/(2cos(3π/n)) > 0 ⇔ n > 6`;
   `|λ_{⌊n/2⌋}(C_n)| = n cos(2π/n)/(1 − cos(2π/n)) > n ⇔ cos(2π/n) > 1/2 ⇔ n > 6`; "for every odd n ≥ 7,
   ϑ(C_n)^d is strictly non-Perron and unattainable at all finite d".
   **This contradicts / needs reconciling with the Step-19 frontier statement "among odd cycles only C3, C5, C9
   lack such a conjugate": Stage 10 asserts the bad conjugate for EVERY odd n ≥ 7, including n = 9.** (The two
   statements are about different conjugates: Stage 10's is the *negative* root λ3 with |λ3| > ϑ; the Step-19
   one is a second *positive* root. For n=9, cos(2π/9) > 1/2 so Stage 10's λ3-criterion applies to C9 too.)
3. Fourier: Z_5 has one live shell after killing ±2; Z_7 has two live shells V1⊕V2 of opposite cosine sign.
   Lovász dual weights `q0 = 0.301417, q1 = 0.241717, q2 = 0.107574` (q1+q2 = 0.349292 > q0).
   Ranks (corrected in r1 §1.1): primal X_{C7} rank 3 (support V0⊕V3, an orthonormal rep of C7^c);
   dual Z_{C7} = I + r1·A rank 5 (V0⊕V1⊕V2). One position paper had these wrong (rank 4; umbrella mis-attributed).
4. Two non-edge scales {±2,±3} (gap sequence (2,2,3)); "Rauzy tile", 32 polymorphs, 5-D "B5(φ) phason torus".
   (Descriptive; no theorem.)
- "Past 6" in the dimension d: an operational crossover, not a theorem. LB: d=5 has the Korobov coincidence
  `7^5+1 = 44·382` giving 367; lost at d=6 (1109^{1/6} = 3.217278). UB: under Bernoulli((ϑ/7)^d),
  `D_KL/d` = 0.02498 (d=5) → 0.01658 (d=6) < η_max = ln(ϑ/W26) = 0.01789056. (M3's own table gives 0.0229/0.0152
  for the same quantity — two normalisations; both cross at d=6.)
- Pruned analogies (explicitly non-causal): Barker sequences, 9-D Borsuk, Ricci flow, spin-glass d_uc=6,
  Keller, Fano lines (contain C7 edges), Cl(0,6)/Cl(0,7) Bott split.
- New exact check in r1: 2-arc non-backtracking slice walks still give cycle mean 1.5/step (10.5) via even
  cycles of length 4 and 6 — so any fibre mechanism must enforce odd-7 parity.
- Table of corrected arithmetic slips in the position papers (1109^{1/6} = 3.21727801; 3686^{1/7} = 3.23227203;
  12127^{1/8} = 3.23943427; 134753^{1/10} = 3.25802074).

**UB-1 (`syntheses/redteam_ub1.md`)**
Proved-on-blackboard items (source's wording; numerically verified, not Lean):
- *(σ,S) bijection*: I independent in C7^d ⇔ σ = 1_I ∈ {0,1} and `S = B_d σ ∈ {0,1}` where `B_d = (I+T_1)^{⊗d}`
  (sum over the 2^d box); B_d invertible because n is odd (`min|1+ω^ξ| = 2cos(3π/7) = 0.445042`); singular on C6.
- *HBCU identity (Eq. 4)*: `û_A(ξ) = ρ(û_Z * û_Z)(ξ) + rest(ξ)` on the active set, machine-precision on d=1..5.
- `H1+H2+H4` at d=2 gives 10.025624 (beats H1+H2 = 10.50 and "B3(2)" = 10.2596); with the marginal constraint,
  M = 10.010 infeasible, M = 10.000 feasible (i.e. the 3-point clique SDP is tight at d=2).
- `α(C7^5)/α(C7^4) = 367/108 = 3.3981 > ϑ`: no universal one-axis slice ratio bound below ϑ.
- transfer-matrix trace identities `Tr(T_H(λ)^7) = Z(C7^d; λ)`.
Killed with one-line counterexamples: H1–H3 LP (collapses to ϑ^d exactly at d=4 for k≤2 (121.152193) and d=5 for
k=3 (401.942659), because `(2ϑ/7)^d = 0.9479^d < 1` makes every 2^d-box constraint slack on the flat profile);
HBCU linear theorems 2–4; second-moment gap (wrong direction: E[P²] ≤ E[P]); stationary 3-arc slice LP
(10.5); independent 2^s-row bounds (lose (7/2)^s); softened Boltzmann / Shearer (3.5^d or Bernoulli).
Three Stage-3 experiments with pre-registered kill switches, and (per FINAL_REPORT §4) their outcomes:
- EXP1 (`H4 + marginal`, 2^d-clique 3-point SDP): d=2: 10.000000; d=3: [34.7268, 34.7280]; **d=4:
  118.880000 ≤ Φ ≤ 118.900156, i.e. 3.302001 ≤ Φ^{1/4} ≤ 3.302141 > 3.295 (kill switch)**; gap to ϑ shrinks
  0.15538955 → 0.055115 → 0.015596 (ratios 2.82×, 3.53×). Note: this is a *genuine finite improvement over ϑ^4 =
  121.152* at d=4 (118.9 vs α(C7^4) = 108); it was killed for decaying too fast, not for collapsing to ϑ.
- EXP2 (bispectral phase-locking / H(X|Y)): hard-core Glauber/SA packings d=4..7 show the same cancellation as
  Bernoulli (`R_constr ~ 0.35^d`; no phase locking); Eq. (4) reduces to `Σ_ZZ = e^{dη_d} − 1 + o(1)` and
  `H(X|Y)/d = C_ent(C7) + D_KL/d − η_d` with `C_ent(C7) = 0.309770` — a tautology in η_d. Killed.
  But Part 2: continuous spectral optimisation from the LP optimum p* "cannot spoof exact {0,1} (σ,S)
  idempotence at density ≥ 3.29^d" (defect grows 0.211 → 0.462, d=4→5) — this is the one positive signal.
- EXP3 (2-D rectangle (Σ, S = B_sΣB_mᵀ), Möbius encounters, period-7 orbit LP): singular-value bulk matches
  Marchenko–Pastur/Bernoulli within 1.3%; period-7 orbit-reduced LP gives 35.000000 at d=3 (a self-compatible
  rotated orbit of size 5) and cannot scale to d=4 (> 10^18 orbits); "H1 + B_s/B_m + full 2-D plaquette
  STAB(C7²) + WH-2" equals ϑ^4 = 121.15219321 at d=4. Killed.
Exact reason UB-1 stopped: every fixed-arity moment relaxation is satisfied either by the flat-on-zero-face LP
profile p* (no integrality) or by a Bernoulli field (no hard core); quotienting slices by D_7^{d−1}⋊S_{d−1}
destroys the period-7 holonomy. What the source leaves open: a mechanism coupling *non-quotiented* odd-7
holonomy with *exact {0,1} idempotence of both σ and S*.

**UB-2 (`syntheses/redteam_ub2.md`)** — "ZERO concrete candidates pass both ⊠-submultiplicativity and W32.3".
- 32 blackboard no-go items (table in the file) for: non-clique symmetric m-forms; RKHS / Clifford /
  quaternionic / polynomial lifts (→ ϑ); associative zeroing, exterior subspaces (→ ≥ 3.5); Krein super inner
  products (explicit R^{2|1} counterexample); ℓ_p handles (Walsh–Hadamard counterexample); permanent/determinant
  fittings; CVZ 3-tensors; L∞-bounded reps; hypercontractive norms; cone-restricted L4→L2 (I_2 counterexample);
  cq-channel Rényi/Holevo/Sibson on a single copy (≥ ϑ; on C5 e^{S} ≥ 2.604 > √5); CP/COP bilinear pairs;
  degree-4 Veronese SOS; Gromov width (≡ 4); line-graph functor lifts; complex non-Hermitian forms; entropy- or
  purity-penalised primal states; Hadamard-power objectives. Each is "sound" per the auditor; tier: paper +
  numerical spot checks.
- Audit 1 (theorem, short proof in file): the bounded-k copositive functional equals `α(G^{⊠k})^{1/k}` exactly
  (Motzkin–Straus), so it is not a bound on Θ; the inner cone PSD+NN gives ≥ ϑ′(G^{⊠k})^{1/k} = ϑ(G) for all k
  (uses Lean `c7_pow_schrijverTheta_eq`). α values used: C5: 2,5,10; C7: 3,10,33; C7^c: 2,4,8.
- Audit 2: the "dual convex corner" candidates Φ_OL, Φ_A are either COP in disguise or not ⊗-closed
  (explicit: a = 0.305·1, b = ϑ(C7^c)^{-1}·1 on the diagonal of C7⊠C7^c gives 1.011888 > 1). **Left open as
  `[GAP-UB2]`: by Strassen–Zuiddam, a ⊗-closed convex corner B(G) ⊆ STAB(G)° strictly containing TH(Ḡ) exists
  iff Θ(C7) < ϑ(C7); no generator is known.** Lean seals quoted: any Aut-invariant corner optimises at the
  uniform vector `a = μ·1` with `μ ∈ (0.30141661, 0.30685765]` (= (1/ϑ, 1/W26]).
- Audit 3 (paper proof: Schur–Weyl + Kempf–Ness/Brion + Lean `HigherOrderPartitionRank` + Bukh–Cox): every
  clique m-tensor CVZ functional has Φ(C5) ≥ 2.5, Φ(C7) ≥ 3.5, for all m, r, θ. Numerics: min F_θ ≈ 4.9948 on
  5×5×5, 6.994995 on 7×7×7.
- Audit 4: the "9/4" paper's price-extension theorem is circular on graphs (needs a base price that already
  separates); Fano and C7^c associator 3-tensors have F = 7.000000.

**LB (`syntheses/redteam_lb.md`)**
- Killed with proof: wreath-cocycle family W_{7,1} at d=8 — over F_7, λ⁷−1 = (λ−1)⁷ collapses all 49,152 (t,ε)
  operators to one Aut-orbit P_π with 7 fixed points; greedy 828/900, need 1,818 per block.
- Killed: `TCAP_6` Bragg windows (greedy 664–720 ≪ 1109).
- Exact ceilings: "4+2" fibration `108·ϑ² = 1,188.75 < 1,198`; "3+3" `33·ϑ³ = 1,205.07` (would need 99.4%
  saturation); linear F_7^6 subspaces give 3·343 = 1,029; `Cl(0,6)` (3+3) template-bank LP/CP-SAT bounds 1,089.00
  (M=64), 1,104.36 (M=128), 1,195.40 (M=256) — all < 1,198.
- Algebra error caught: the proposed `Vec16` histogram "monoid" is neither commutative (88/256 pairs) nor
  associative (1,108/4,096 triples); it is exact only along fixed bracketings. Run along Wave-26 trees:
  F-loss 2.21%–7.37%, rate 3.25843563 < W26.
- Exact identity for the 10-D product: `s2aProd(R,R).w.B = B² + 2HD + 2VA`,
  `s2aProd(σ(R),R).w.B = B² + 2HA + 2VD`; with H=V=b: `B² + 2bc`, `H′ = V′ = 2bN` (c = N+A+D).
- Rank-1B GPU/CP-SAT (per FINAL_REPORT): 166 non-H_705 crystal pairs, 182e9 FFT placements, 1.02e10 moves, 100
  CP-SAT solves: cap `|X| ≤ 364`, `B² + 2bc ≤ 134,698 < 134,753`, best rate 3.2579107775
  (B=358, N=335, A=21, D=7, H=V=9).
- Rank-2 GPU: balanced 7-slice ±3 Cl(0,6) search plateaus at 1,037 (d=6) and 3,362 (d=7).
- Source's surviving LB doors: (i) constructive non-lattice codes at prime d ≥ 7; (ii) higher-order catalytic
  alphabets inside H_705.

**Metadata probes M1–M5 (`metadata/`, read logs + audit)**
- M1 idempotence scaling: at target c = ϑ, a relaxed "witness-warm" field has defect/M 0.0225 (d=3) → 0.156
  (d=4) → 0.189 (d=5), 98.7–99.7% of it in `S² − S`. Numerical (local optimiser).
- M2 blocking statistics d=1..7 on champion sets; min-separation share (+2: 58%, +3: 42%) for d=5,6,7.
- M3: closed-form scaling table to d = 10,000; **iterating the S3b substitution beyond d=340 converges DOWN to
  3.258826789541799 (pure {B,A,D}); Wave 26's edge +0.00001328 comes from its top-level composition.**
- M4 (Clarabel, flagged "may be inaccurate"): vertices of the antiblocker STAB(G)° for C5, C7, C7^c: all {0,1}
  vertices lie ON ∂TH(Ḡ); only the uniform ray protrudes (`μ_TH = 1.118034` C5; `1.105889 = 3.5/ϑ` C7;
  `1.054958 = 3.5/ϑ(C7^c)` C7^c). On C7⊠C7^c the uniform ray has μ_TH = 1 but the Kronecker ray
  (1/3)·1 ⊗ 1_{triangle} protrudes by 1.10589018.
- M5: W(3,3): srg(40,12,2,4), ϑ = 10, α = 7 (CP-SAT), F_3-rank of A+I = 11; no homomorphism to C7 or C7^c.
  Outcome: irrelevant to C7 except as an analogy.

**Blueprint (`MECHANISM_BLUEPRINT_AUDIT.md`)**: lists six "non-negotiable" properties of a proof of Θ < ϑ
(non-conic; respects W32.3; vanishes on smooth p* but fires on {0,1}; non-quotiented; survives Bernoulli
concentration; survives |λ3/ϑ|^d growth) and five analogies E1–E5 with kill switches (Pirogov–Sinai contours;
(σ,S) idempotence uncertainty; Rauzy cut-and-project; containers/contextuality; prime-d codes). These are
programme statements, not results. Note the whole of Stage 10 presumes the target is Θ < ϑ.

### Stage 11 (13 md + seminar driver + 5 Stage-3 experiments; `research/02_discovery_stages/stage11/`) — "E1–E5 seminar"

Format: `run_stage11_seminar.py` drives five LLM "theorists" E1..E5, one per analogy from the Stage-10 blueprint
(E1 stat-phys contours, E2 gauge/(σ,S) idempotence, E3 Rauzy/Pisot, E4 containers/[GAP-UB2], E5 algebraic
coding LB), each writing a round-1 paper (`seminar/pos1_eK.md`), then a red-team (`redteam_round1.md`), then
round-2 papers (`pos2_eK.md`), a convergence memo, and a Stage-3 execution report. Blackboard-only until Stage 3.
All "theorems" below are paper arguments by a single model, numerically spot-checked at best — none is Lean.

**pos1_e1 (stat-phys).** Refutes five classical routes on `Z_d(λ) = Σ_I λ^{|I|}`:
O1 Dobrushin/Kotecký–Preiss need λ < ~3^{-d} (degree 3^d−1; the neighbourhood contains a 2^d-claw so even
Fernandez–Procacci needs λ = O(2^{-d})); at that fugacity sets have size ~(7/3)^d. O2 Lee–Yang zeros pinch
(`Z_1(λ) = 1 + 7λ(1+λ)²`; for d ≥ 2 the graph is not claw-free). O3 Pirogov–Sinai has no known ground state
(ϑ^d non-Perron), no Peierls gap (four inequivalent 367-crystals, zero-energy swaps), and nothing is dilute.
O4 reflection positivity fails (coupling matrix [[1,1],[1,0]] has det −1); transfer-matrix top eigenvalues come
in ± pairs whose 7th powers cancel — every norm bound gives 3.5·α_{d−1}. O5 soft-core Hubbard–Stratonovich is
satisfied by the flat saddle. Exact remarks worth keeping:
 - for a true independent set the Lovász "reveal potential" `P̃(x) = Σ_{y∈I∩N[x]} r1^{|x−y|}` equals 1 at every
   x ∈ I, whereas Bernoulli conditioned on x ∈ I gives ≈ 2 — an O(1) separation invisible to torus averages
   because I has measure 0.474^d;
 - bridge dichotomy: two points at axis-distance 2 share `3^m 2^{d−1−m}` common neighbours, at distance 3 share 0;
 - the d=6 "b_1 rebound" is an artefact of the particular 1109 slab witness, not a law (self-critique).
 Proposal E1*: an occupied-measure / box-conditioned defect functional + Ω(d)-block odd-7 holonomy. Not built.

**pos1_e2 (gauge / idempotence).** Exact identities (elementary, verified in M1 conventions):
 - `β_d(ξ) = Π_j (1+ω^{ξ_j})/2`, `|B̂_1(k)|² = 2+2cos(2πk/7)`: 4, 3.24697960 (= r1^{-2}), 1.55495813,
   0.19806226 (= r2^{-2}); `det B_d = 2^{d·7^{d−1}}`; `(1/7)Σ_k|B̂_1(k)|^{-2} = 7/4` (uses Σ sec²(πj/7) = 24).
 - "spectral sandwich": `Φ_7(ξ) ≤ |β_d(ξ)|²` everywhere and `|β_d|² ≤ 1.0892238^d Φ_7` on the active cone.
 - **Theorem 1 (seam inverse):** with `s_1 = (+1,+1,−1,+1,−1,+1,−1)`, `P_d(z) = Π s_1(z_j)`:
   `2^d σ(y) = Σ_u P_d(y−u) S(u)`. Over F_2, `rank(B_d) = 6^d` (x⁷−1 = (x−1)(x³+x+1)(x³+x²+1)), and S ≡ B_dσ mod 2
   iff every axis 7-line has even S-sum. `W(x) := (−1)^{S(x)} = Π_{e∈{0,1}^d}(1−2σ(x+e)) ≥ 1 − 2S(x)` with
   equality everywhere iff the set is independent.
 - **Theorem 2 (conservation law):** `1 + act_E(σ) = ϑ^d/M + (ϑ^d/M²)(R_bin(σ) + 2E_edge(σ))`, where
   `act_E = Σ_{ξ active} Φ_7(ξ)|û(ξ)|²`; and `(act_E = 0 and M = ϑ^d) ⇔ (K_d*σ)(y) = 1 for all y`.
   So for an independent set of rate c: `act_E = (ϑ/c)^d − 1` exactly.
 - Explains M1 completely: the "defect jump" is the trivial DC-shift formula `L_box ≈ (4/7)^d (ΔM)²` (fits the M1
   table to 0.08–3.7%). **So Stage 10's M1 "structural signature" is an artefact** (this corrects the blueprint).
 - Three traps: (1) continuous-slab field `2^{-k}1_{Z_7^k} ⊗ 1_{I_b}^{⊗m}` has S ∈ {0,1} exactly, mass ≥ ϑ^d, and
   quartic binary defect → 0; it is killed only by the Lovász lock because `2ϑ/7 = 0.947905 < 1` vs
   `K_1*(1/2) = 3.5/ϑ = 1.054958`; (2) a high-shell zero-face band of ~7^{0.92d} modes allows incoherent
   cancellation; (3) any O(1) lower bound on act_E moves the rate only by O(1/d).
 - Prop. 2: projecting a true set onto the zero face costs `(0.622414·ϑ)^d ≈ 2.065^d` in the box norm.

**pos1_e3 (Pisot / Rauzy).** Number-theoretic facts about K = Q(cos 2π/7) (disc 49), elementary:
 - `r2 = 1+2cos(2π/7)`, `r1 = 1+2cos(4π/7)`, `r3 = 1+2cos(6π/7)` are the eigenvalues of I + A_{C7}; r2 is a cubic
   Pisot unit, O_K = Z[r2]; the substitution matrix [[1,1,1],[1,1,0],[1,0,0]] has the same polynomial.
 - **`π_7 = 3 − r2 = 4sin²(π/7)` satisfies the Eisenstein polynomial π³ − 7π² + 14π − 7; p_7 = (π_7), p_7³ = (7).
   `ϑ(C7^c) = 1 + 2r1` satisfies u³ − 7u² + 7u + 7 = 0 and generates p_7; `(ϑ(C7)) = p_7²`,
   `Nm(ϑ(C7)) = −49`.** (An earlier statement of the "arithmetic at the prime above 7" that Step 19 R8 closed.)
 - norm-1 law across the three box scales: `Π_{k=1}^{3}|1 + ζ^{kξ}| = 1` for ξ ≠ 0.
 - exact characterisation (not a bound): with the seam checkerboard χ_x and void V = 1 − S,
   I independent ⇔ V ∈ {0,1} and `H_V(x) = 1 − 2^d` for x ∈ I, `+1` for x ∉ I.
 - four naive routes refuted (Voronoi volume → 3.5^d; Meyer-set assumption; quadratic Plancherel; O(1) act_E);
   a local "void hole" claim falsified on C7² at y = (1,2).
 - covered-volume facts: C7 packings cover more box volume than C5's at every d (6/7 > 4/5, 40/49 > 20/25, …).
 - LB proposals: prime-d skeletons using `7^7+1 = 8·113·911`; ≥3-port phason defects in H_705.

**pos1_e4 (containers / [GAP-UB2]).**
 - Lemma 1 (complement-sacrifice, convex-corner form; short proof): no sound ⊗-closed corner family with
   Φ_B(C7) < ϑ(C7) can contain TH(Ḡ) for all G; it must exclude `ϑ(C7^c)^{-1}·1` from B(C7^c). So any improvement
   is *incomparable* with ϑ.
 - "Blackboard Theorem 1": geometric rank of any clique m-tensor of H is ≥ H_f(H) (fractional Haemers), by
   induction on m with a generic-fibre argument; hence ≥ 3.5^d on C7^d. Analytic rank and G-stable rank likewise.
   (Paper proof; I did not check it. Not Lean.)
 - entropic minimax over an Aut-invariant corner collapses by Sion to ln Φ_B; channel-capacity bounds give 3.5.
 - single-vertex branching recurrences cannot distinguish C5 from K2 ⊔ K2; induced-subgraph covers give 3.5
   (every proper induced subgraph of C7 is a forest); Lozanovskii interpolation corners violate C5².
 - explicit optimal dual matrices: `W*_{C7} = ϑI + ((7−ϑ)/2)A` (edge weight 1.841166, rank 4);
   `W*_{C7^c}(i,j) = 1 + cos(6π(i−j)/7)/cos(π/7)` (rank 2, distance-3 slack −0.246980).
 - **Stated sole unclosed UB-2 residual: the asymptotic subrank `Q̃(T)` of non-tight clique 3-tensors of C7
   (`Θ(G) ≤ inf_T Q̃(T) ≤ inf_T s̃r(T) = 3.5`), i.e. a non-quantum spectral point of tensors below 3.5; nothing
   computable is known.**

**pos1_e5 (algebraic coding LB).** Diagnoses of the Lean tower (read from `LayeredSubstLower.lean` rule tables):
 - beat thresholds vs Wave 26: d=6 ≥ 1,198; d=7 ≥ 3,904 (or ≥ 3,896 as an inner core); d=8 ≥ 12,721;
   d=10 ≥ 135,093; d=11 ≥ 440,245; d=13 ≥ 4,675,410. Records quoted: 1109, 3686, 12127 ("12,119 Lean"), 134,753.
 - **S3b extinction (paper analysis of the rule table):** under the arity-3 substitution S3b, O′ = 0,
   `H′ = H(3N²+V²)`, `V′ = V(3N²+V²)`, N′ has no B²N term → catalytic letters die doubly exponentially; iterating
   S3b converges down to 3.2588267895417995. Wave 26 wins by ONE terminal `C2_s3b` harvest at d=170→340
   (factor 1.12524 on B²; `m340Card = 1.10708 × 367^{68}`).
 - `K4a` (the q=4 code `C4aList`) equals `(C2_s3b)²` identically when H = V (49-word enumeration).
 - `hetGao` keeps H/B alive iff N/B > 1/2 (baseR5 0.897, R40 0.567, R55 0.514; R170 0.203 decays).
 - mod-256 "fingerprints" of the four 367-crystals are just `Σ_j 2p_j(367−p_j) mod 256` — no content.
 - d=6 record 1109 is literally 3×367 + 8 (three 5-D crystals at x_0 ∈ {0,2,4}).
 - self-killed: linear F_7 codes (`α_lin(C7^7) ≤ 7^4 = 2401` — corrected in round 2 from an earlier "343"),
   coset unions, single-coset subspaces, multiplicative subgroups of F_{7^7}.
 - explicit 2×7 matrix H* over F_7 = [[1,1,2,2,3,3,1],[0,1,0,2,1,3,4]] whose every nonzero row-combination
   contains all three classes ±1, ±2, ±3 (so both Lovász primal and dual spectra vanish on its row space).
   Proposal `GLC_d` (non-linear variety `H*x = φ(x)`) and `MAQ_d` (odd-parity monomial automorphism).

**redteam_round1.** One-line kills of everything that survived round 1:
 - E1's norm gap `|Nm(P̃(y) − 1)| ≥ 1` is vacuous for c < ϑ since `E_y P̃ = (c/ϑ)^d → 0` (and its Lee–Yang zero
   location was wrong: zeros of (1+λ)^{2^d}+λ sit near 0, not −1).
 - E2 Prop. 2 "2.065^d blow-up" is a normalisation error (`‖B_dσ_0‖² = 2^d M`, not M).
 - E3's r2-amplification cancels identically on S = B_dσ; `H_S ∈ {0, 2^d}` holds for any {0,1} σ, Bernoulli too.
 - **E4's F_2/Tseitin parity bridge dies to `S_Ts(u) = 1 − 1[Σu_j ≡ 0 mod 7]`: {0,1}-valued, even on every axis
   7-line, "density" (6/7)·3.5^d.** (Its real preimage B_d^{-1}S_Ts has entries ~±(1/7)r2^d — so what kills it is
   real-valued positivity of σ, not parity.)
 - E5: `GLC_d` has Weil-equidistributed degree ≈ 3^d/7^r = 44.6 / 73.8 / 94.9 (d = 7/11/13) → random-graph α ≈
   2,862 / 96,019 / 553,311, far below target; `MAQ_d` is still an automorphism orbifold with 3^7 = 2,187
   self-conflicting vertices; `hetGao_P_O_eq` preserves only the O,H,V parts, so the 19-letter split of
   baseR5.N does not lift; letter O is dominated by H and V.
 - "Isomorphism I": E1's alternating sum, E2's seam inverse, E3's Green function w(t) = ½(−1)^t and E4's parity
   are one object in different gauges. Three-leg bottleneck: (A) active-cone Lovász conservation, (B) zero-face
   mode lock, (C) exact {0,1}² integrality; dropping any one leg gives p*, Bernoulli, S_Ts, the slab, or Trap 2.

**Round 2 (pos2_e1..e5) — concessions and what was actually proved.**
 - E1 concedes real-space contours ("KS-4": the ±2/±3 bridge shell is an O(d(3/5)^d) fraction of overlaps;
   validity detectors vanish on every valid set). New: **7-letter fractional clique-cover ceiling**: the letter
   conflict graph (¬sep) has 6 maximal cliques {B,N},{B,A},{B,D},{A,O,V},{D,O,H},{O,H,V}; in the balanced regime
   `χ̄_{f,w} = ½(W − w_O)`; any 7-letter code of any arity on R170_w26 has rate ≤ 3.259174.
 - E2 withdraws Prop. 2, KS1, KS2. Proves: every axis 7-line product of W(x) = (−1)^{S(x)} is +1 for ALL σ ∈
   {0,1} (each spin squared); fixed-length Wilson loops reduce to fixed-k moments (dead by Wall 20/M3); the full
   2^d plaquette identity is equivalent to the exact problem. Re-opening gate: a computable F_d(σ,S) ≥ τ_d that
   is sound, zero on C5^d, and fails on all five spoilers {p*, Bernoulli, Trap 2, Hoffman 0.2109·7^d, S_Ts}.
 - E3 concedes UB and LB1. Useful: explicit `σ = B_d^{-1}S_Ts`, `σ(x) = 2^{-d} − (1/7)Σ_k ω^{kΣx_j}/(1+ω^k)^d`;
   the +2-bridge boundary functional is quadratic (inside H1–H3); proof that O ↦ H maps any 7-letter code to a
   6-letter code of ≥ weight; trichotomy killing `GLC_d` (linear / Weil / factored).
 - E4 concedes parity bridge; parks UB-2. Useful: `Var_y(P̃) ≤ (M/ϑ^d)(1 − M/ϑ^d)`; summing the occupied-site
   identity gives exactly `M ≥ M²/ϑ^d` i.e. the Lovász bound again; containers need a supersaturation lemma that
   is equivalent to the target; Maassen–Uffink needs only 2.11^d Fourier support. 5-way adversary matrix.
 - E5: "pincer" against prime-d varieties — (1) any M-partition F has
   `7^{-d}Σ_{x,e≠0,F(x+e)=F(x)} r1^{|e|} ≥ (7/ϑ)^d/M − 1` ((7/ϑ)^d = 186.15, 3689.1, 16422.8 at d=7,11,13);
   (2) integer-modulus cuts avoiding non-wrapping collisions have wrap degree ≈ ((23/7)^d − 3^d)/m ≥ 9.74 / 74.3 /
   200.4. **Exact identity: the 6-letter conflict graph is C5 (B–A–V–H–D–B) plus a pendant edge B–N, and
   `ϑ(G_conf, w) = N + ϑ(C5, (B−N, A, V, H, D))` (B ≥ N).** Ceiling for any 6/7-letter code on (R40,R75,R55)² at
   d=340: `1.1265 × 367^{68}` = rate 3.258897 (+1.75% in cardinality over W26). "Perron-vs-cubic dichotomy":
   linear hetGao chains are capped at 367^{1/5}; iterated S3b at 3.2588267895; so only one terminal extraction.

**STAGE11_CONVERGENCE_MEMO.md**: unanimous: park UB-1 and UB-2 compute; put all Stage-3 compute on LB
(S1-A1 asymmetric 6-letter codes; S1-A2 "Sep10+" re-split; S1-B* two-sided hetGao; GPU Rank 1B; GPU Rank 2).
Proposes "Wall 23" (the UB closures) for the registries.

**STAGE11_STAGE3_REPORT.md (2026-12-06) — all five LB experiments negative ("Wall 24").**
 - Exp1: 6-letter codes, CP-SAT. q=3 (D=170) OPTIMAL 21 words rate 3.258831988222408; q=4,5 FEASIBLE and below;
   q=6 (D=340) 449 words reproduces `M340_W26` bit-for-bit (diff 0); dual ub 3.264900 (so NOT proved optimal).
   Clique-LP ceilings 3.260705003225 (mixed) / 3.260235852192 (R75^q).
 - Exp2: 18-block exact decomposition of the hetGao realisations (29 conflict edges of 153; 21 maximal cliques):
   clique-LP 3.260705003225; **Lovász ceiling (CLARABEL) `1.119244 × 367^{68}` → 3.258945587290**; exact
   codes q=2 OPTIMAL ≤ 3.258816632553953; multi-label `Subst(18³→6)` Frank–Wolfe stays at W26 exactly.
 - Exp3: C21List is already the max-weight 3-letter code on J20..J45 (216 codes); all 4,096 per-node variants and
   13,824 S3b→C2 triples ≤ W26.
 - Exp4: 1.2e9 GPU moves + 19 CP-SAT masks: best 3.258819792881694 (baseR5 σ-dual). Note inside: `base_{I0,I1,X}.txt`
   on disk is an OLDER triple (364,349,3,15,3,3) rate 3.2581841; the true baseR5 is in `baseR5.npz`.
 - Exp5: d=6: 6.0e8 moves → 1109; d=7: 1.56e8 moves → 3686. **These ran 1–2 orders of magnitude fewer moves than
   the pre-registered kill switch (5e9–1e10) and are nevertheless recorded as "pruned".**
 - The 175-digit integer `M340_W26` is printed in full in this file.
Net of Stage 11: no new bound. The LB letter machinery has a quantified ceiling: with the existing Wave-26
blocks, 3.258945587 (Lovász on 18 blocks) — i.e. the whole BPZ/letter family as instantiated is within 1.06e-4
of its own ceiling, far below ϑ. To go higher one needs new 5-D (or higher) base realisations, not new codes.

### Stage 12 (13 md, 45 py, 14 cpp, 1 cu, 34 json, 113 txt, 320 group/orbit data files; `research/02_discovery_stages/stage12/`)

Four "experts" with a shared board (`board/*.md`), two-three rounds, a synthesizer:
A1 = continuous torus molecular dynamics on GPU (`plan_a1_cont_md/`); A2 = non-abelian orbit and multi-coset
exact search (`plan_a2_orbits/`); B = asymptotic-spectrum / information-theory theorist (`plan_b_spectrum/`);
C = exact d=4 SAT forensics (`plan_c_d4_forensics/`).

**Ground truth restated in `board/c_01.md` — NOTE: α(C7^4) is NOT known.** "Pure Lean 4 kernel:
108 ≤ α(C7^4) ≤ 114 (`SmallPowers.lean`, `AlphaC7Quad.lean`)"; an unformalised C++ solver
(`/mnt/nvme2tb/shannon_research/track_c_finite/n113/n113_solver.cpp`) exhaustively excludes N = 113, giving
computational α(C7^4) ≤ 112. Stage 10's FINAL_REPORT writes "α(C7^d) = 3, 10, 33, 108, 367, 1109, 3686, 12127
(d = 1..8)" with equality signs; only d ≤ 3 are exact values — the rest are lower bounds. (See §6.)

**Round 1**
- `a1_01` (A1): soft-L_p→L_∞ Langevin/FIRE packing of M points with pairwise torus L_∞ distance ≥ 2 on
  (R/7Z)^d, then snapping. Calibration: warm starts recover 108 (d=4) and 367 (d=5) with 0 edges; cold starts jam at
  1 edge with min-distance 1.9592–1.9611 ≈ 49/25 (d=4) and at 1.741 with a 7/4 layer stacking (d=5).
  d=5, M=368: best `min_d = 1.922907` (≈ 25/13), one snapped edge. No 368. (GPU-negative.)
  Fourier remark: the 108 witness spreads amplitude over 4 mixed-"3" modes (|F|/M ≈ 0.65–0.68, e.g. k=(0,1,−1,3)).
- `a2_01` (A2): Track 1, independent sets invariant under subgroups H ≤ D_7 ≀ S_d (exact orbit-graph MWIS):
  d=5 calibration tops at 333 (C5 with negation) < 367; "sign-cocycle twists" help (e.g. 299 vs 274). The Tandon
  367 set has stabiliser of order exactly 5, generated by (cyclic shift of 5 coords, signs (−,−,−,−,+),
  shifts (2,2,2,2,0)). d=6 best 965 (`S3wrC2_s2`, |H|=72); d=7 best 3,027 (`F21_s0_neg`); PSL(2,7) twisted 2,775.
  **Proved obstruction:** F_7[x]/(x−1)^7 is uniserial with minimal submodule ⟨(1,…,1)⟩, which is a 7-clique in
  C7^7 — so no non-trivial linear sublattice invariant under untwisted C7, F21, F42, PSL(2,7) is independent.
  Track 2, unions of cosets of a small sublattice L: **d=6, L = ⟨(1,2,2,2,3,3)⟩, 156 cosets → 1,092 (0 edges)**,
  above the single-lattice cap 1,091 but below 1,109; d=6 k=2 → 1,078; d=7 k=3 → 3,430. Heuristic: generators
  using all three residue classes ±1,±2,±3 do best.
- `b_01` (B): (i) **Front 1 — entropy/polymatroid bounds closed.** Thm 1A: pure coordinate-slice entropy
  constraints are satisfied by real distributions above ϑ^d (the restricted MDS code {(x1,x2,x3,x1+x2+x3):
  x_i ∈ {0..4}} has 125 > ϑ^4 = 121.15 points with fibre sizes ≤ 1, 5, 25). Thm 1B: independence polymatroids on
  STAB° have F_2-linear realisations giving Φ(C5) = 2 (unsound). Thm 1C: index-coding polymatroid LP, with all
  Zhang–Yeung inequalities and one-step copy lemma, gives exactly 2.5 / 3.5 / 7/3 on C5 / C7 / C7^c (LP, numerical
  exact), and no non-Shannon inequality can beat χ̄_f because a capacity-achieving code for the clique-cover
  channel is a genuine distribution in the closure. Thm 1D: a finite rational LP cannot return √5.
  (ii) **Front 2 — nonlinear algebra closed.** Thm 2A: any "evaluator" scheme (polynomials of degree ≥ 2,
  Plücker, Pfaffian, exterior) yields a Haemers fitting matrix of rank ≤ dim W, so dim W ≥ minrk ≥ 3.5 per
  letter. Thm 2B: border rank ≥ slice rank (slice rank ≤ r is Zariski closed) ≥ 3.5^d. Thm 2C: any tensor family
  stable under ⊗ on ⊠ must have clique support (I_5 ⊂ C5² forces it). Thm 2D: Stanley–Reisner Hilbert functions
  are unsound (h(4)^{1/4} = 2.1147 < √5 on C5).
  (iii) **Front 3 — washout theorem 3A:** every cut derived from d=4 (α_4 = 108 on 4-fibres or (d−4)-boxes) is
  satisfied by the flat Lovász density p* for d ≥ 7: mass `(2ϑ/7)^{d−4}ϑ^4` = 114.84, 108.86, 103.19 at d=5,6,7.
  Naive product lifting is already false at d=5: `108·ϑ = 358.31 < 367`.
  (iv) **First explicit statement in this partition that Θ(C7) = ϑ(C7) is consistent with everything known**:
  "Every proved separation Θ(G) < ϑ(G) in graph theory comes from H_f^F(G) < ϑ(G) (which fails on C7: 3.5 > 3.3177)
  … nothing currently rules out high-dimensional non-lattice codes climbing from 3.25884 toward 3.31767."
  W32.3 window as written by B: Φ(C7^c) ∈ (2.109916264, 2.148003540] (upper end 7/3.25884…, sharper than √5).
- `c_01` (C): exact d=4 forensics.
  * slice-profile taxonomy for hypothetical N-sets, N = 108..115 (counts of D_7-profiles 3936, 1980, 912, 375, 133,
    38, 8, 1). For N ≥ 113 every axis has ≥ 2 bands of size 33; at N = 112 a "Case III" profile (16^7)^4 with no
    33-band on any axis appears — this is why the N=113 solver does not extend to 112.
  * **Exhibit A (monodromy):** over all 1,016 orbits of 33-sets in C7^3 (16,672,544 sets) only one orbit (#206,
    stabiliser 3) admits a (16,17) split; chains of slices then satisfy S_{t+2} = S_t identically; closing the
    7-cycle (gcd(2,7)=1) forces a self-conflict on all 243 chains → N = 115 impossible. LRAT-verified UNSAT
    (CaDiCaL + `verify_lrat.py`; orbit #206 needs 224,719 LRAT steps). Tier: machine-checked SAT proof, not Lean.
  * **Exhibit B (Farkas anatomy on the 4,095-row "Grid2401" LP):** unanchored LP = 115.5 = 3.5·33; fixing three
    slices (F3) with only band/slab cuts stays at 115; adding the 1,372 "k=3 tubes" (K2³ ⊠ C7 ≤ 3) drops to
    108.47–108.79 < 109. So the d=4 obstruction is carried by 1-D odd-cycle tubes crossed with 2×2×2 boxes.
  * **Atlas: 26,908 distinct Aut(C7^4)-orbits of independent 108-sets** (heuristic ILS enumeration, 96 s; not
    claimed complete). All have zero 33-bands; no 32-band extends to a 33-set; 26,890 have trivial stabiliser, 18
    have stabiliser 2 = a point inversion; only 19 of 3,936 possible slice profiles occur; 81.3% of axis
    projections are [15,15,16,15,16,15,16]; > 60% of Fourier energy in mixed-3 modes. 36/36 two-band completion
    attempts to 109 are LRAT-UNSAT (local, not a proof of α ≤ 108).
- `synth_01`: unifies the above around the **Parseval–Lovász identity** (exact; B): with A = I + r1·A_{C7}
  (ϑλ_0 = 7, ϑλ_{±1} = 5.61356, ϑλ_{±2} = 2.49827, λ_{±3} = 0), for an independent set of size M
  `ϑ^d M − M² = 7^{-d} Σ_{ξ ∈ {0,±1,±2}^d∖0} |σ̂(ξ)|² Π_i ϑλ_{ξ_i}`.
  Modes with any ±3 coordinate cost nothing. For the 367 set: 94.05% of AC energy is on ±3-containing modes and
  the remaining 5.95% accounts for the whole gap 401.94 → 367. Also: the 1109 set at d=6 has slice profile
  [19, 40, 327, 8, 359, 8, 348] on one axis (3×367 + 8) and is flat on the other five.
- `a1_02` (A1 final): added spectral anti-condensation terms; d=6 with M ∈ {1115,…,1198} and d=7 with M ∈
  {3700, 3800, 3904}: best min-distance 1.8444 (d=6, M=1160), all snaps have tens to thousands of edges; nothing
  above 1109 / 3686. **Stated reason continuous MD fails: a continuous attractor exists that integers cannot use —
  the planar lattice (7/10)·[[3,1],[−1,3]]Z² has L_∞ minimum 2.10 > 2 with 10 points per 7×7 cell (= α(C7²)), and
  gcd(10,7) = 1 makes it incommensurate with Z_7; cold MD condenses onto 10^k products of it ("det-10 moiré").**
  When those are also suppressed the relaxation becomes a glass. (GPU-negative; the lattice fact is exact.)

**Round 2 / 2b**
- `a2_02`: more orbit groups — best d=6 1,032 (`A4_K4edges_s1`), d=7 3,111 (`F21_s0_deep`), d=8 8,849 (PSL(2,7) on
  8 points). More cosets — **d=7, |L|=49: 3,479; d=8, |L|=343: 11,319 (rate 3.21163)** — all below records
  (3,686; 12,127). The 1,092 set is LNS-locally-optimal inside all of C7^6 (50 rounds CP-SAT). Poisson-sum fact:
  the second spectral moment over L^⊥ is minimal exactly when every nonzero vector of L contains a ±3. Coset unions
  with |L| ≥ 49 only reach their optimum by condensing on one Fourier mode (max|F|/M 0.83–1.00).
  Structural remark: any symmetry group of order ≥ 5 forces equal slice profiles and so cannot produce the
  lopsided "5 + (d−5)" records.
- `b_02`: (i) cross-dimension audit table of the Parseval–Lovász identity for 14 witnesses (d=4..8): leakage
  into {0,±1,±2}^d∖0 is 6.93% (108), 5.99% (367), 3.87% (1109), 2.05% (3686); "effMult" 3.755, 3.590, 4.246, 4.480
  (Bernoulli 4.644736). The 1109 and 3686 sets spend 32.8% and 45.0% of their Lovász deficit on 1-D+2-D marginal
  modes — i.e. they are bad because they are stacks of 5-D crystals.
  (ii) **Quotient Conservation Theorem (proved, short; verified 9/9):** for every independent sublattice
  L ≤ Z_7^d, `|L|·ϑ(C7^d / L) = ϑ(C7)^d`. (So quotienting by an independent lattice never changes the Lovász
  bound: no gain and no loss.)
  (iii) **"Theorem 4" incl. the Galois Orbit Protection Theorem (paper; elementary):** for integer-valued σ,
  `σ̂(aξ) = τ_a(σ̂(ξ))` for a ∈ Z_7^*; the whole Galois orbit {aξ} of a frequency ξ avoids the penalised box
  {0,±1,±2}^d **iff all three classes ±1, ±2, ±3 occur among the coordinates of ξ** (d ≥ 3). Consequences:
  a pure {0,±3}^d mode cannot be the only support of a {0,1} vector (2·3 ≡ −1), but hyperplane indicators
  1[c·x ≡ 0] with c containing 1,2,3 have zero penalised energy at size 7^{d−1}. Also: the identity
  `M/ϑ^d = 1 − Δ_Lov/(Mϑ^d)` means a rate gap needs Δ_Lov to exhaust Mϑ^d up to e^{−ηd}; no constant-fraction
  leakage bound gives anything. (This is the same fact Step 19 calls "dilution" of Fourier-shell inequalities,
  and the "one coordinate in each distance class" condition reappears in Stage 26's excess face.)
  (iv) Final assessment: Θ = ϑ "remains completely consistent with every known barrier"; "no graph G in
  combinatorics is known to satisfy Θ(G) < ϑ(G) when H_f^F(G) ≥ ϑ(G) for all F" (B's claim; unreferenced).
- `c_02`, `c_03`: N=112 dichotomy — Case A (some axis has a 33-band; 132 of 133 profiles) vs Case III ((16^7)^4).
  Case III: fixing one 16-slice plus tube cuts gives CP-SAT INFEASIBLE in 1–5 s **on the 3 representative slices
  tested** (not all canonical 16-slices → N=112 Case III is NOT proved impossible; α(C7^4) ≤ 111 not established).
  1-minimal MUS sizes for N=115: 2 (three orbits) and 10 (orbit #206). Exact split counts by deficit:
  D=1: 2; D=2: 5,290; D=3: 13,538,194. 108→109: SA stays at 108; 21/21 two-slice LNS have zero LP gap; 24/24
  three-slice and 6/6 four-slice (57% of the torus freed) CP-SAT LNS are INFEASIBLE — strong local rigidity, not a
  global proof. Number of independent sets of C7²: 1,796,859 (980 of size 10).
  Cross-dimension geometry: 108 → flat on 3 axes + one mildly lopsided; 367 flat on all 5 axes ([50..55]);
  1109 = "5+1" (one axis [19,40,327,8,359,8,348]); 3686 = "5+2" (two axes [375..734], whole 367-crystals in
  codim-2 fibres). Lovász leakage 7.26% → 5.91% → 3.87% → 2.05%.
- `a2_03`: snapping A1's continuous clouds to Z_7^d by phase-MLE + exact CP-SAT core + LNS: d=6 results
  1,057–1,075 (and 1,109 when started from the 1109 seed); d=7 ≤ 3,685. Confirms the det-10 lattice by a full
  |k| ≤ 3 DFT (411,771 mode pairs); notes A1's own diagnostic had a blind spot (k_max = 2).
- `STAGE12_SYNTHESIS_REPORT.md`: collects the above; proposes "Wall 25"; recommends (1) optional Lean
  formalisation of α(C7^4) ≤ 112, (2) park continuous MD and symmetric cosets, (3) **"Treat Θ(C7) = ϑ(C7) as a
  live hypothesis"** unless a non-conic non-rank non-polymatroidal mechanism is invented first.
  It again prints "α(C7^d) = 3, 10, 33, 108, 367 (d=1..5)" as exact, contradicting c_01's own Lean citation.
Net of Stage 12: no new bound. New verified lower-bound witnesses below record; exact d=4 forensics; eight
closures on the UB-2 side; and the first clear statement that the equality hypothesis is open.

### Stage 13 (16 md, 2 GPU gates; `research/02_discovery_stages/stage13/`) — six-expert seminar with a "dual-hypothesis posture"

Experts: E1 `@spectrum` (UB-2), E2 `@additive` (UB-1), E3 `@highd` (d→∞ arbitration), E4 `@keller` (LB),
E5 `@symplectic` (MD / quantum boundary), E6 `@alpoge` (method transfer from an asserted "Alpöge Nov 2026 RH
proof" — an in-repo reference under /mnt/nvme2tb that I cannot vouch for). Round 1 papers, red-team, round 2, memo,
then two GPU "gates". From this stage on the documents explicitly treat BOTH Θ < ϑ and Θ = ϑ as live.
All theorems are paper + quick numerical checks; the red-team re-ran several ("VERIFIED" means re-run in Python /
CP-SAT, not Lean).

**Round 1**
- `pos1_e1` (@spectrum) — six more UB-2 families killed:
  * E1-1A: even with *strict* zero error and without taking closures, explicit finite distributions realise the
    clique-cover-channel constraints at χ̄_f (2.5 / 3.5 / 7/3) → no entropy-vector inequality (Matúš, non-Shannon,
    copy lemma) can separate Θ from χ̄_f unless it sees the support geometry of G.
  * E1-1B: on C7, bits U,V,W,U⊕V⊕W assigned to {0,1},{2,3},{4,5},{6} make X_I mutually independent for every
    independent I → the "independence polymatroid" gives 3 (unsound). Rényi/Sibson/feedback capacities of the
    symmetric clique-cover channel all equal log χ̄_f.
  * E1-2A (Fubini): any body-packing representation (disjoint translates on non-edges) has packing ratio ≥ χ̄_f.
  * E1-2B: ℓ_p (p ≠ 2) duality-map representations blow up under tensor powers — explicit 2-vector example in
    ℓ_p³: x1 = 2^{-1/p}(1,1,0), x2 = (2+2^p)^{-1/p}(1,−1,2), Bessel constant 1.076409 (p=4), 1.029877 (p=1.5);
    Orlicz norms likewise (rate 1.169608^d). "p = 2 is uniquely locked under tensor powers."
  * E1-2C: metric cotype / CAT(0) arguments are blind to {0,1} indicators.
  * E1-3A: any submultiplicative Φ ≤ ϑ on all graphs (every "classical tightening" STAB ⊆ F ⊆ TH) cannot beat
    ϑ(C7) (Lean `no_functional_le_lovasz_beats_c7`). A valid corner must tighten TH(C7) and *relax* TH(C7^c).
  * E1-3B: symplectic / isotropic subspace assignments are Haemers matrices (≥ 3.5).
  * calibration for the entropy route: `log χ̄_f − (1/d)log|I| = (1/d)[Σ_i D(P_{Y_i}‖U) + TC(Y^d)]` — the whole
    gain below 3.5 is a *global* total-correlation term. On the 367 set, H(U+Z1+Z2) = 9.719147 vs 5 ln 7 =
    9.729551; beating ϑ would need (1/d)(H(U+Z1+Z2) − H(U+Z1)) > ln(3.5/ϑ) = 0.053501.
- `pos1_e2` (@additive):
  * Mission 1 closed: `I + {0,1,2}^d = Z_7^d` for every record set d=1..6; any sumset/EPI bound that uses only
    |Q| = 2^d dies to the interval example in Z_{7^d} (I′ = multiples of 2^d: collision-free at 3.5^d);
    Mrs-Gerber on Z_7: `min_{H(X)=ln 2ϑ} H(X+Z) = 1.902543 < ln 7`; Bernoulli matches the entropies up to
    O(0.9479^d).
  * Mission 2: exact algebraic characterisation `t⁴ − 3t² + 2t = t(t−1)²(t+2) ≥ 0`: with Σσ = M, σ ≥ 0,
    `‖σ‖₄⁴ − 3‖σ‖₂² + 2M = 0` and the same for S characterises independence and separates all six adversaries in
    exact form (table at d=5), but every relaxation (Gowers U², Hausdorff–Young, degree-4 SOS) collapses.
    (Red-team fixed the sign conditions.)
  * **Mission 3 — a genuinely new exact fact: the integer relaxation exceeds ϑ.** Define
    `α_Z(C_n^d) = max{Σσ : σ ∈ Z^{Z_n^d}, B_dσ ∈ {0,1}}` (drop σ ≥ 0, keep integrality and box-disjointness).
    Thm 3.1 (affine lift, verified): `α_Z(C7^d) ≥ Σ_k C(d,k) α_Z(C5^k)` hence `Θ_Z(C7) ≥ Θ_Z(C5) + 1`.
    Thm 3.2: an explicit σ ∈ {−2..2}^{Z_5^4} with B_4σ ∈ {0,1}, Σσ = 29 (CP-SAT over 66 orbits; red-team re-solved,
    OPTIMAL 29 within the symmetric class) ⇒ **`Θ_Z(C7) ≥ 29^{1/4} + 1 ≈ 3.3205958 > ϑ(C7) = 3.3176672`.**
    Also α_Z(C7³) ≥ 34 > 33. So "box-disjointness + 2-adic divisibility" without positivity is strictly weaker
    than Lovász. Thm 3.3 (2-adic marginal carry equivalence): `P_d*S ≡ 0 mod 2^d ⇔ 2^{|A|} | Σ_{x_A} S(x_A,y)` for
    all coordinate subsets A; S_Ts fails at |A| = 2 (42 ≢ 0 mod 4). Bernoulli satisfies divisibility and
    L1-positivity exactly, so only S ∈ {0,1} separates it. **The witness σ itself is not saved in the repo.**
- `pos1_e3` (@highd):
  * Bethe/tree models give 7/3; bulk-collision Lovász gives 2.2405.
  * E3-1A/1B: no overlap-gap can exist below Θ — star tuples inside an extremal set, and fibre-shift families
    `I_a = ⊔_u {u} × (J* + t_a(u))`, realise every overlap q at rate Θ − O(1/d). So "m-OGP" cannot prove an upper
    bound.
  * Gram identity for m-tuples: `G_ab = ϑ^d(q_ab M + E_Lov(I_a,I_b)) − M² ⪰ 0`.
  * restates `ϑ³ + 7ϑ² − 49ϑ + 49 = 0`, conjugates [3.317667, 1.274127, −11.591794], ϑ^d ∉ Z.
    **Consequence used: no independent sublattice L has L^⊥∖0 inside the Lovász zero set, because that would force
    |L| = ϑ^d ∉ Z — whereas C5 has such lattices. (A lattice-level form of the Step-19 statement "no finite
    vertex-transitive certificate of Θ = ϑ".)**
  * measured: distinct d=6 basins (1109, 1092, 1078, 1032) have pairwise max-shift overlap q ≈ 0.02–0.03 while
    self-overlap peaks are 0.36–0.58 → "Scenario B" (an algorithmic glass barrier near 3.259 with Θ possibly
    higher) is "strongly supported". (Empirical.)
  * **defect threshold**: a set X with typical edge Hamming weight h can contain an independent set at the W26
    rate only if `h/d ≤ ln(ϑ/c_W26)/ln(2cos(π/7)) = 0.030382`. E3-2A: if all edges have h = o(d/ln d) the degree
    is e^{o(d)} and Turán already gives the rate — no nibble gain, no free lunch.
- `pos1_e4` (@keller): lemmas K-NG1..3 (sub-unit continuous slides are invisible after floor; coarse B-slot
  alphabets have ϑ ≤ 3.1767; L10^k has covering radius 1.4 < 2). Two new linear kernels with "redundant
  coordinates": **G28** (d=8, 49 points, generator [[0,3,1,2,3,1,2,3],[2,0,1,4,2,4,3,4]]; any single coordinate can
  be dropped) and **G310** (d=10, 343 points, generator rows (2,0,0,5,2,1,0,4,1,3), (4,2,3,5,6,1,3,4,0,0),
  (0,4,2,4,2,6,3,5,2,2); any coordinate PAIR can be dropped). Idea: slide redundant coordinates coset-by-coset
  (Keller/Mackey style). Targets: 260 cosets of G28 (12,740) or 394 cosets of G310 (135,142).
  Reverse-engineering of the Lean complement witness `complBaseI` (35 words in (C7^c)^5): 4 cosets of
  ⟨(1,2,3,1,2)⟩ plus one coset with a piecewise switch on a redundant coordinate.
  Explicit 4-dim independent linear subspace of F_7^7 (2,401 points; quotient is K_343).
  "Linear catalytic invariance": a PartGadget's transfer matrix has top root a — ports add only O(1/d).
- `pos1_e5` (@symplectic): diagnosis of Stage-12 MD (dissipative flows contract onto L10). **Quantum boundary
  numerics (SDP):**
  | graph | α | "Q3" tracial 3-point | Q3 + clique-localising | classical 3-point "B3" | ϑ^d |
  | C7² | 10 | 10.301369 | 10.155330 (SCS) | 10.259283 | 11.006916 |
  | C7³ | 33 | 35.243836 | 35.054967 (CLARABEL) | 35.127735 | 36.517283 |
  | (C7^c)³ | 8 | 8.986703 | — | 8.956334 | 9.392801 |
  Claims: entanglement-assisted `α*(C7²) = 10` even for general POVMs (3-point POVM SDP: k=10 feasible, k=11
  infeasible — with 2,500-iteration SCS, `t_min = +2.46e-5`; red-team: needs CLARABEL; calibrated on the 24-ray
  Peres–Mermin graph, 6 feasible / 7 infeasible); `α_qc(C7³) ≤ 35`. Tier: numerical SDP, not certified.
  **These "B3" numbers (10.2593, 35.1277 → rates 3.2030, 3.2747) are three-point/Lasserre-type bounds at d=2,3
  and bear on the frontier item "Lasserre level 2 limit on C7^n ∈ [3.2721, ϑ]".**
  Fourier-shell fact: in S = B_dσ for the 367 set, shells with ≥ 2 coordinates equal to ±3 carry 1.95% of the
  energy (40.45% in σ) because |B̂_1(±3)|² = 0.198 < 1/4; the n_3 = 1 shell keeps headroom 0.0495·2^d.
- `pos1_e6` (@alpoge): growing-length operator chains (alternating projections Π_σ, Π_S with Weil/Fourier
  unitaries) — four no-gos: (A1-1) since dim Z_d = 7^d − 5^d > 7^d/2, every unitary leaves ≥ 7^d − 2·5^d singular
  values equal to 1; any quadratic bound, after averaging over translations, is saturated by the Lovász optimum;
  (A1-2) nonlinear chains contract below 1 on Bernoulli too; (A1-3) glued-lattice alternations; (A1-4) L-th
  moments need L ≥ 0.077186·d to see Bernoulli, by which point S_Ts passes identically.
  LB side: Behrend-type quadratic shifts dump 6/7 of AC energy into one 1-D marginal (dead); shifts along
  "collinear-avoiding" directions and the orthomorphism π = (0,3,6,1,5,4,2) of Z_7 (π and π−id both bijective)
  keep 1-D+2-D marginals exactly zero; but post-hoc shifting of packed cosets creates ~36–46k edges.
- `redteam_round1`: re-verified E2's Thm 3.1/3.2, E1's 1B/2B, E4/E6's kernels; caught: a DSW misstatement (ϑ is an
  UPPER bound on entanglement-assisted capacity c_E; whether c_E(C7) < ϑ is open); G310's weight-3 dual vectors
  need 4 coordinates to hit (not 1–2); **the make-or-break LB gap: random greedy reaches 121 of 260 needed G28
  cosets and 129 of 394 needed G310 cosets.** Switches the seminar to two "vertical chains" with one stated
  load-bearing gap each.

**Round 2 ("vertical chains") and memo**
- `pos2_e1`: retracts the DSW misstatement. **Certified numerics (CLARABEL with explicit dual): α*(C7²) = 10**
  (k=11 infeasible, Farkas `s0 = +2.438e-5`, dual residual 5.4e-15; 98.95% of dual trace in the trivial block).
  Dual anatomy of the 3-point bounds; table of the finite 3-point-plus-clique bound Φ_d on C7^d:
  d=1: 3.000000; d=2: 10.155341; d=3: 35.054967 → rate gap to ϑ 0.317667, 0.130923, 0.044889 (ratios 2.43×, 2.92×).
  Reason for the decay (exact): on the Lovász moment matrix, a 2^d-clique carries total `(2ϑ/7)^d = 0.947905^d`, so
  the clique-localising constraint has slack `1 − 0.9479^d` that it can use — but the same quantity is what makes
  the constraint weak as d grows. Lifting audit: block powers of any fixed-d0 finite bound are unsound
  (`10.155341^{5/2} = 328.65 < 367`; `112^{5/4} = 364.35 < 367`; on C5³ the 3-point+K8 bound is 11.005445 < 5^{3/2});
  products Φ_{d0}·ϑ^{d−d0} tend to ϑ at rate O(1/d). UB skeleton with one stated gap ("Sub-Theorem C"): either a
  non-factorising [GAP-UB2] corner, or a global lower bound on total correlation `TC(U+Z)/d ≥ ln(3.5/ϑ) + ε`.
- `pos2_e2`: toy optimisation d=2..5 of the coupled quartic system. Without σ ≥ 0 the system is solvable to
  1e-17 at M = 34, 36 (d=3) and 112 (d=4), i.e. above α — positivity is indispensable. With σ ≥ 0 and tetrad
  locking restricted to n_3 ≤ 1 the defect is positive at d ≤ 4 but *drops* at d=5.
  **Exact reason toy gaps do not lift: for d ≤ 4, `max_{n_3≥1}|B̂_d|²/2^d = 0.0495·2^d ≤ 0.79 < 1` forces energy into
  the penalised modes; at d=5 this crosses 1 (1.5845), at d=6 also for full-weight modes (1.1169). So d ≤ 4 behaviour
  is a small-dimension artefact.** Threshold n_3/d < ln2/ln(20.1957) = 0.230629; a {0,±1}-sparse family has
  deconvolution cost 0.5447^d < 1. Bernoulli per-box defect ~ 4(1+2d/5)·0.677^d.
- `pos2_e5`: Slater-reduced CLARABEL re-solves: Q3(C7³) = 35.243834, Q3+K8 = 35.058287; **Q3+K27 on (C7^c)³ =
  8.938904 < ϑ(C7^c)³ = 9.3928 (so the finite bound "breaks W32.3")**; decay ≈ 1.92×/dim. Signed quasi-waves
  supported on n_3 ≤ 1 solve all five L2/L4 identities at M = 37 > ϑ³ and M = 122 > ϑ⁴ (loss 2.5e-11, 3.2e-7).
  "Catch D" (exact): the expected number of edges between two random translates of point sets is invariant under
  per-coset shifts (`|L|²(3^d−1)/7^d`), so shifting only spreads collisions over more coset pairs — conflict rate
  between cosets rises from 6.0% to up to 95.2% — hence rigid cosets beat shifted ones for zero-edge packing.
- `pos2_e3`, `pos2_e4`, `pos2_e6`: toy CP-SAT at d=6,7 — the optimiser chooses 0 shifted cosets; Caro–Wei /
  matching ("H-C1") corridor: G310 would need K ∈ [398, 473] cosets with ≤ 0.55 colliding neighbours per coset.
  **C7 clique-port theorem (exact, elementary): N[v] is a clique in C7^d, so an independent set meets each closed
  neighbourhood at most once; therefore every port gadget in C7^d has h ≤ b and v ≤ b (h+v ≤ 2b), whereas the
  complement construction has h+v = 9b. Consequences computed: a d=10 base of 134,799 would need b ≥ 8,897
  private ports (6.6%) for a C2 step, b ≥ 2,787 asymptotically.** Hyperplane condensation floor: any support in
  3 consecutive residues of a dual vector has |F|/M ≥ cos(2π/7) = 0.6235.
- `STAGE13_CONVERGENCE_MEMO.md`: UB parked (0 compute); LB: one gated candidate (rigid G310), and an explicit veto
  on falling back to Stage-11 experiments. States "Θ(C7) = ϑ(C7) remains completely barrier-consistent".
  Note: it lists "C7^4 ≤ 112" among "exact solved" toys although that bound is computational/unformalised.
- **Gate 1 (`stage3_gate1_g310/GATE1_REPORT.md`)**: rigid G310 cosets, GPU 210 s (1.1e8 toggles) + CP-SAT LNS:
  **K = 302 cosets, M = 103,586 (rate 3.173439; 64.1% of ϑ(Q) = 471.014)**, need 394. Zero edges verified.
  Spectral audit of the result: effMult 4.5294, max|F|/M 0.7308.
- **Gate 2 (`stage3_gate2_hc1/GATE2_REPORT.md`)**: shifted flavours + exact König/CP-SAT pruning: G310 best stays
  103,586 (forcing K = 407 gives 63,798 matching edges, pruned 75,803); G28 best 9,702 (rate 3.150342) vs 12,721.
  Verdict "PRUNE G310/G28 & STOP … fail cleanly and permanently". **The GPU budget actually used was 3.0e6 and
  5.1e6 moves (minutes), against a pre-registered 1e10; "permanently" is the report's word, not a proof.**
Net of Stage 13: no new bound. New exact facts: Θ_Z(C7) > ϑ(C7); clique-port cap; α*(C7²) = 10 (numerically
certified); finite 3-point bounds at d=2,3; no-OGP theorems; 0.030382 defect threshold; d ≤ 4 crossover.

### Stage 14 (13 md, 2 Lean prototypes, 1 gate; `research/02_discovery_stages/stage14/`) — "first-principles ontology" seminar

Five roles: `@genesis` (concepts), `@lean-arch` (Lean inventory, scaling, skeletons), `@prime-fib` (prime-d LB),
`@ub-corner` ([GAP-UB2]), `@ub-sifter` (UB-1), chair `@redteam14`. Round 1 → red-team → round 2 → memo → one gate.

**Useful inventory (from `pos1_lean_arch.md`, which reads `ShannonC7/` — the correct status of small powers):**
exact α(C7^d) = 3, 10, 33 for d = 1,2,3 only; **108 ≤ α(C7^4) ≤ 114 and 367 ≤ α(C7^5) ≤ 399 (Lean:
`alpha_c7_pow4_le_114`, `alpha_c7_pow5_le_399`); `α_4 ≤ 113 ⟹ α_5 ≤ 395` (Lean)**; Lean lower bounds d=6: 1,109;
d=8: 12,119 (benchmark 12,127 is not Lean); d=9: 39,652; d=10: 134,753; d=15: 49,496,279; d=16: 150,928,469;
d=17: 499,837,158; d=18: 1,638,223,423; d=19: 5,352,795,852; d=20: 18,184,849,857; d=7: 3,686 is "a C++/GPU
benchmark, not yet in Main.lean". Lean barrier theorems named: `lovaszThetaC7_cubic`, `c7_lovasz_unattainable`
(α(C7^d)^{1/d} < ϑ strictly for all d), `lovaszThetaC7_pow_not_perron`,
`no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow`, `exists_lovaszCubic_root_lt_neg_eleven`,
`tensor_closed_copositive_collapse`, `c7_pow_schrijverTheta_eq`, `vrana_vt_simplex_collapse`,
`no_functional_le_lovasz_beats_c7`, `below_lovasz_forces_complement_gt`, `c7_slicePotential_barrier_pow1..3`
(10.5, 35, 115.5), `primeCayley_linearShannonCapacity_le`, `c7_compl_linear_strict_gap`,
`continuous_torus7_exact_equivalence`, `c7_prod_compl_shannonCapacity_eq_seven`, `c5_shannonCapacity_eq_sqrt_five`.

**Scaling facts (`pos1_lean_arch.md` §2, exact arithmetic on the record table):**
- "d mod 5 sawtooth": every record for d ≥ 6 is 367·(record at d−5) plus a tiny power-of-two correction:
  1109 = 367·3 + 8; 3686 = 367·10 + 16; 12127 = 367·33 + 16; 39652 = 367·108 + 16; 134753 = 367² + 64.
  α_d/367^{d/5} = 1.0000, 1.0005, 1.0013, 1.0024 at d = 5, 10, 15, 20. So all high-d records sit in one d=5 basin.
- `ϑ(C7) = −2ρ² + 6ρ − 1`, `ϑ(C7^c) = 5 + 2ρ − 2ρ²` with ρ = 2cos(π/7) (ρ³ − ρ² − 2ρ + 1 = 0; ρ is not Pisot; the
  Pisot unit is η = ρ² − 1 = 2.24698).
- **`log_7 ϑ(C7) = 0.616299` has continued fraction [0;1,1,1,1,1,1,5,…]; convergents 3/5 (7^{3/5} = 3.2141 — the
  343-point linear code at d=5), 5/8 (overshoots ϑ), 8/13 (`7^{8/13} = 3.311771`; `7^8 = 5,764,801 = 97.71%` of
  ϑ^13).** A linear [13,8] code over F_7 with no nonzero codeword in {0,±1}^13 would prove Θ(C7) ≥ 3.311771.
- `n_crit = π/(2 arcsin(1/4)) = 6.2165`: the smallest box multiplier |B̂_1|² drops below 1/4 exactly for n ≥ 7.
- 7 ∤ α for every record d ∈ {1..8, 20} (residues 3,3,5,3,3,3,4,3,6) ⇒ no record set has a nonzero translation
  period. Void-parity proof of α(C7²) = 10 (each line has odd void count; 4 | 49 − |V| ⇒ |V| ≥ 9).

**Round 1 concepts and their fate**
- `@genesis`: (1) co-moving "observer gauge"/Rauzy cut-and-project LB; (2) void-channel topology + Kelley–Meka
  high-moment sifting UB; (3) non-matrix "causal" convex corner. Also "starling k=7 topological neighbours"
  analogy (message #245 from the owner). All three killed or reduced by the red-team (below).
- `@prime-fib`: Mechanism A (Rauzy cut-and-project on a dense torus lattice) — toy results: C5³ 10 (=α), C5⁵ 37,
  C7³ 30 of 33; **killed by Kemperman: μ(W−W) ≥ min(1, 2μ(W)) on a connected torus, so a window of measure > 1/2
  has full difference set**. Path B2 (cyclic-shift orbit codes over F_{7^p}): C5⁵ gives 50 < 55; killed. Path B1
  ([13,8]_7 with nonlinear repair): survives to the gate. Lemma B0: an unrepaired bad direction caps any
  subset of the linear code at 3/7.
- `@ub-corner`: Thm U1 (every G-compatible classical channel has Sibson/Rényi capacity ≥ χ̄_f for every order —
  short proof); Thm U2 (signed clique-complex cover LP equals α(G) exactly — unsound); odd-cycle credit
  `χ̄_f − c·#C5` gives 4.9303 < 5 on C5²; SA_2/SA_3/"B3" at d=1 give α; ℓ1/ℓ∞ biorthogonal, nuclear/γ2 norms,
  rank-capped Lovász, Shearer root, Euler characteristic: all dead. Table of where TH sits between CLIQUE and
  STAB°: f_TH = 0.4721 (C5), 0.3297 (C7), 0.6353 (C7^c). Co-homomorphism chain verified by CP-SAT:
  C7^c ≤ C5 ≤ C7 ≤ H27 ≤ W(3,3). Admissible window for a spectral point with Φ(C5)=√5:
  **Φ(C7) ∈ [7/√5, ϑ) = [3.130495, 3.317667)** — i.e. W32.3 does not by itself force anything near ϑ.
- `@ub-sifter`: exact void inversion `σ = 2^{-d}(1 − P_d*V)`. Three quadratic leaks (Bernoulli 0.9479^d; sparse
  n_3 ≤ 2 waves 0.5447^d; **new: a single mode in {0,±2}^d absorbs all of ‖S‖² at cost 0.991601^d for any c < ϑ**).
  Track 1A (Kelley–Meka Bohr-set density increment) killed by C5: I_5^{d/2} has a 100% density increment on an
  edgeless subspace — **independence in C_n^d is not hereditary to Bohr sets/subspaces, unlike 3-AP-freeness.**
  Track 1B (moments of order ~d/2): kills Bernoulli (≥ 1.3168^d) and sparse waves, but C5's own optimum satisfies
  the moment identities only by exponential phase cancellation, so any phase-blind bound is false on C5.
  **Galois Weight Lock (short proof): for integer-valued S, supp(Ŝ) ⊆ {n_3 ≤ K} forces every nonzero-class
  multiplicity ≤ K, hence Hamming weight ≤ 3K** — so no {0,1} function of exponentially small density is
  supported on few-±3 modes. Refutes genesis's hyperplane-positivity link with data (|Ŝ(ξ)|² = 339,777 vs
  |Ŝ(2ξ)|² = 0.2 on the 367 set: Galois conjugation is not an isometry).
  Track 2 (void topology): dead three ways (void fraction → 1; perimeter is quadratic; the integer witness of
  Stage 13 gives a {0,1} void above ϑ).
- `redteam_round1`: nine kills; **4-class F_7^×-closed MacWilliams/Delsarte LP bound (for sets closed under
  scalars, e.g. linear codes): 343.00 (d=5, tight), 1,221.56 (d=6), 4,202.51 (d=7), 14,222.66 (d=8), 532,855.67
  (d=11), 5,887,605.32 (d=13) — above 7^8, so [13,8] is not excluded.** Hölder identity: σ ≥ 0 and
  ‖S‖_1 = ‖S‖_2² = ‖S‖_{2m}^{2m} force S ∈ {0,1} pointwise (closes the {0,±2}^d leak — by making the system exact).

**Round 2**
- `pos2_genesis`: [7,4]_7 and [11,6]_7 independent linear codes exist (explicit, 2,401 and 117,649 points) but
  every other coset conflicts (no second coset) — useless alone. Dual budget for [13,8]: the Lovász-weighted
  dual sum must equal exactly `ϑ^13/7^8 − 1 = 0.02339276` ⇒ no dual word of weight ≤ 4 may omit a residue class,
  no {0,±1} dual word at all; x^13 − 1 = (x−1)Φ_13 with Φ_13 irreducible over F_7 ⇒ no cyclic [13,8] code.
  **Explicit "cubic Galois counterexample": `S_3 = 1[x + 2y + 3z ≢ 0 mod 7]` on Z_7³ (294 points),
  S = S_3^{⊗d/3}: {0,1}-valued, all nonzero Fourier modes on the Galois-closed line ⟨(1,2,3)⟩ which lies entirely in
  the Lovász zero set, nominal "size" 36.75^{d/3} = 3.3247^d > ϑ^d. It satisfies every moment identity and every
  Galois identity; only pointwise σ = B^{-1}S ≥ 0 fails (σ_3 ∈ {−0.75, +0.25}). Stated moral: "because τ_c is a
  ring automorphism, cubic Galois identities preserve every 2m-tuple cancellation identically and cannot
  separate" such objects — Galois symmetry alone cannot give an upper bound; positivity must enter.**
  Phase-blind/true 4th-moment ratio on real sets: 1.77 (C5²), 2.96 (C7²), 17.4 (C7⁴), 55.4 (C7⁵).
- `pos2_ub_sifter`: Theorem 3.1 — every degree-2m (m = O(d)) polynomial consequence of the exact system holds for
  any level-m Lasserre pseudo-expectation (each S(x) is a sum over a 2^d-clique, so mixed monomials vanish), and a
  level-m relaxation sees only O(d)/2^d of each clique. Table: Galois orbit ratio (geometric/arithmetic mean of
  |Ŝ|² over {ξ,2ξ,3ξ}) is 1.0000 for C5 optima and S_Ts but 0.556, 0.310, 0.166, 0.097 for C7^{2..5} — almost the
  Bernoulli value 0.128 at d=5. Lifted integer witness α_Z(C7³) ≥ 34 built explicitly (‖σ‖_1 = 158).
- `pos2_ub_corner`: last corner candidates (Tsallis/ℓ_q corners, power-Lovász ϑ^{p/2}, Lozanovskii, |V|/Ψ(Ḡ)
  quotients, PSD ellipsoid around STAB = α) dead. "Five-class impossibility reduction": a valid Φ cannot come from
  (1) conic/matrix/quantum SDP, (2) field-linear / tensor rank, (3) polymatroids / channels, (4) finite rational
  polytopes / signed LPs, (5) non-Hilbert norms / corner interpolation. This is a classification of what was
  tried, not a theorem that nothing else exists.
- `pos2_prime_fib`: [12,7]_7 independent code found; **exhaustive: none of its 16,807 one-row extensions to
  [13,8] is independent** (this one [12,7] code only). Elliptic-curve AG dual [13,5,8]_7 from y² = x³+3: 36 bad
  directions after best diagonal rescaling. 2-colour switching capped at 3/7 (C7 ⊠ K2 has α = 3), K colours at
  (K/2)(3/7); Hall cap 4/7 for slice-constant shifts. Expected bad directions for a random [p,k] code at the
  critical rate: ½·1.42186^p = 47.4 (p=13), 1,166 (p=23), 22,315 (p=31) — p=13 is the only small case.
- `pos2_lean_arch` + `lean_proto/`: **`Stage14LB.lean` (1 sorry) and `Stage14UB.lean` (2 sorries) compile
  (Lean 4.32.2).** Proved inside: `FiberGaugeCode` soundness (any fibre map with independent fibres and
  separated close base points gives Σ|fibre| ≤ α(C7^{m+r})), a strict-improvement helper
  `lt_shannonCapacity_of_nat_pow_pi_strict`, `boxMap_indVec_moment_eq` (all moments of S equal 2^d|I|),
  `target_UB_of_track1B` (Fekete bridge), and five "impossibility" lemmas about a hypothetical
  `ValidUB2Functional`. **Type-checker catch: the certified `SubmultGraphFunctional` structure in
  `ShannonC7/ComplementDuality.lean` has no isomorphism-invariance field; the prototype had to add one.**
  Tier: prototypes outside `ShannonC7/`, not part of the certified build.
- **Gate LB-1 (`stage3_gate_lb1/GATE_LB1_REPORT.md`) — the [13,8]_7 existence question was NOT decided.**
  (a) exact 189-class integer MacWilliams feasibility (exact arithmetic in Z[u]/(u³+u²−2u−1)): CP-SAT `UNKNOWN`
  and HiGHS `time limit` after ≈ 45 s each — "left integer spectrum existence open". (b) GPU parallel tempering,
  121 s, 1.18e10 evaluations, 512 chains (random, elliptic, Vandermonde, [12,7]+row seeds): no matrix with 0 bad
  directions; best is 1 bad direction of weight 3; all 32 retained candidates are the decomposable form
  [10,6]_7 ⊕ [3,2]_7. (c) switching on those candidates capped at 38/49 = 0.7755 < 0.811.
  The report's verdict "PRUNE … Hard Kill-Switch Triggered Cleanly" follows from the pre-registered time budget,
  not from a proof. **Whether an independent linear [13,8]_7 code exists is open on the record.**
- `STAGE14_CONVERGENCE_MEMO.md`: UB parked with two named analytic gaps (C1: a non-polynomial, phase-sensitive gap
  separating C7 from C5's I_5^{d/2} and from S_3^{⊗d/3}; C2: a "class-6" functional). "Θ(C7) = ϑ(C7) remains
  completely barrier-consistent."

### Stage 15 (12 md, 13 probe scripts, 2 Lean prototypes; `research/02_discovery_stages/stage15/`) — four frontiers, chair `@driver15`

Roles: `@ub-global` (find a non-moment inequality — "Sub-Theorem C1′"), `@ub-class6` (a sixth class of
submultiplicative functional), `@lb-nonlin` (non-linear algebraic codes), `@lb-asymp` (d→∞ constructions and the
equality hypothesis), `@lean-formal`. Outcome: **zero compute scheduled; everything closed on paper or by < 15 s
probes; called "Wall 28A–D"**. All four survive only as isolated `sorry`s in Lean prototypes.

**`pos1_lb_asymp` / `pos2_lb_asymp` — why generic constructions cannot approach ϑ**
- continuous torus packing by generic methods (Minkowski–Hlawka, Klartag/CJMS-type) pays the 4^d difference body:
  `Θ(d ln d)·1.75^d`. Gaussian/hyperplane rounding of the Lovász representations: 1.5275^d; one-stage alteration,
  Karger–Motwani–Sudan-style shifts, 5-D-representation rounding, multi-stage nibble, random greedy: all
  `O(d)·(7/3)^d`. Lovász-potential greedy and min-overlap greedy land exactly on {0,2,4}^d (rate 3).
- Thm A1-1 (K_{2^d} bulk covariance): a stationary unit-variance field cannot be negatively correlated on the bulk
  of a 2^d-clique (average covariance ≥ −2e^{−0.36d}), so threshold sets keep ~p² of bulk edges.
- Thm A1-2 (corridor degree cancellation): for any X of size c^d with typical edge weight βd, nibble-type
  extraction gives ≤ O(d)(ϑ/(2cos(π/7))^β)^d: 2.2405^d at β=2/3, 2.4715^d at β=1/2; need β ≤ 0.030382.
- catalytic bound (Lean-proved in prototype, `catalytic_c7_compl_ceiling`): `3^d·α(G ⊠ (C7^c)^d) ≤ 7^d·α(G)` (the
  seven triangles {t,t+2,t+4} cover each vertex of C7^c three times). So Θ(C7⊠C7^c) = 7 yields only α(C7^d) ≥ 3^d;
  the product identity cannot be turned into a lower bound on Θ(C7).
- cavity/replica heuristics: Bethe 7/3; Kikuchi 7/3; K_{2^d}-factor-graph Bethe 7/4; random linear or quadratic
  codes 7/3. Exact independence polynomial of C7²: [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381,
  81095, 980]. Blocking statistics of record sets d=4..7 (fraction of outside vertices with exactly one neighbour
  in the set: 0.262%, 0.043%, 0.532%, 0.154%).
- **Stated conclusion: "proving Θ(C7) = ϑ(C7) strictly requires a deterministic, growing-dimension algebraic /
  Fourier-stealthy construction achieving e^{−o(d)} fractional loss relative to ϑ^d." For linear codes the exact
  requirement is the dual-spectrum equation `Σ_{ξ∈L^⊥∖0} Π_j Φ_1(ξ_j) = (ϑ/c)^d − 1`, Φ_1 = (1, 0.80193774,
  0.35689587, 0) on classes (0, ±1, ±2, ±3)** — the dual code must put exponentially little mass on ±3-free words.
- **Linear windows (exact arithmetic): for 7 ≤ d ≤ 23 the only [d,k] with W26 < 7^{k/d} < ϑ are (13,8), (18,11),
  (23,14).** Tested: all 96 cyclic [18,11]_7 codes (min dual sum 0.618445 vs budget 0.199257); constacyclic
  x^18−λ has no dimension-11 factor; x^13−λ and x^23−λ factor as [1,12], [1,22] (no cyclic/constacyclic codes);
  31 non-cyclic AG/GRS [18,11] constructions (Klein quartic, Hermitian, elliptic, GRS subfield subcodes over
  F_49, F_343): best 0.981105 (4.9× over budget) — their ±3-free dual word counts match the random value;
  3 GRS [23,14]: 3.0–3.6× over budget. Cross-references to earlier work outside this partition:
  `research/01_spectral_and_upper_atlas/upper_attack_v6/gen9` (78k-row SA on [18,11], best 0.550608) and `gen11` ("Thm G34": [13,8] codes
  with an automorphism of prime order p ∈ {2,5,7,11,13}; Z_9 and Z_3 quasi-cyclic [18,11]). For [18,11] every code
  has a complete coset-conflict graph ("Thm G30(c2)") and `W26^18/7^11 = 0.869 > 6/7`, so one bad direction cannot
  be repaired by switching. **Status: structured families exhausted; unstructured existence of independent
  [13,8], [18,11], [23,14] linear codes not disproved.**
- hetGao/Wave-26 tower: bounded-dimension port matrices ⇒ permanently positive exponential Lovász deficit
  (`(ϑ/3.25884)^d − 1 ~ 1.018^d`) by the non-Perron barrier.

**`pos1_lb_nonlin` / `pos2_lb_nonlin` — three non-linear families, all dead (probe scripts in `seminar/probe_*.py`)**
- L1: Z_49 / Galois-ring Gray-map codes. Z_49 has one subgroup of order 7, Z_7² has eight, so no Cayley structure
  on Z_49 realises C7²; every Gray bijection has mean conflict fraction exactly 9/49 (Lean: `z49_gray_parseval_sum`
  = 441); submodule sizes 7^k miss the window for all even d ≤ 16; best 539 at d=6.
- L2: phase codes {(u, Au + Q(u))}. **Thm L2-A (Lean-proved in prototype, `quadratic_full_domain_no_go`): for any
  even Q on the full domain, Q(4δ) − Q(3δ) = 0 because 4δ = −3δ — a quadratic phase cannot repair any bad
  direction of A.** Higher-degree Q scatter differences uniformly ("derivative rigidity"): conflict degree at the
  random value (3^m − 1)(3/7)^r, effMult 4.45–4.56. Punctured lookup tables and multi-point fibres: rate ≈ 2.97–2.99.
  The Gate LB-1 candidates are both [10,6]_7 ⊕ [3,2]_7 (≤ 36/49 after switching).
- L3: SL(2,7) ⊂ F_7^4 (336 points, MIS 61 < 108), PSL(2,7) embeddings, cocycles, cubic residues, Fano trilinear
  forms: all at white-noise conflict degree.
- Common failure, in the source's words: any departure from a linear subspace makes the difference set
  equidistribute ("Parseval rigidity"), so non-linear algebraic codes behave like random sets at rate 7/3-ish.

**`pos1_ub_class6` / `pos2_ub_class6` — a sixth class of functional**
- **Thm A1 (Lean-proved in prototype, `vertex_transitive_nussbaum_collapse`): for any isomorphism-equivariant,
  degree-1 homogeneous, order-preserving map T_G on the positive cone, on a vertex-transitive G the nonlinear
  Perron (Collatz–Wielandt) radius equals (T_G 1)_v — the whole nonlinear iteration collapses to one scalar.**
  (So on vertex-transitive graphs a "nonlinear Perron–Frobenius" functional carries no more information than its
  value on the all-ones vector.)
- concrete (p,q)-mean operators: the 1-hop family is inconsistent with E_2; the 2-hop family can be calibrated
  to C5 = √5, C5² = 5 and gives C7 = 3.2329 < ϑ but is unsound on W(3,3) (6.2187 < 7) and C7² (8.449 < 10).
  `√(χ̄_f·α)` passes all nine single graphs incl. W32.3 (C7: 3.2404) but is not submultiplicative (C5²: 5.59 > 5).
  Kubo–Ando means reduce to circulants; ReLU(M_Lov) gives ϑ on cycles but 4.5 > 3 on Schläfli.
- **Thm B3 (Lean-proved in prototype, `cstar_gns_projection_le_lovaszTheta`): in any C*-algebra, projections that
  are orthogonal on edges satisfy ‖ΣP_v‖ ≤ ϑ(G)** — so free-probability / II_1-factor / non-Connes-embeddable
  models cannot go below ϑ either... (more precisely: they give functionals ≤ ϑ, which W32.3 forbids from
  beating ϑ(C7) submultiplicatively).
- **Hyperbolic observation: spacelike vectors in de Sitter space dS² ⊂ R^{1,2} at the (2,3,7) angle
  tanh² r = cos(2π/7) give a "Gram matrix" of C7 with first row [1, 0, −2.24698, −4.04892, −4.04892, −2.24698, 0]
  and eigenvalues [−11.59179, 0⁴, 9.29590²] — "literally the cubic Galois conjugate of Lovász's primal Gram
  matrix". The conjugate certificate lives in Lorentzian signature (1,2), and signature is not preserved under ⊗.**
- exotic corners: Stanley–Reisner / Nullstellensatz degree; tropical (Barvinok ≥ χ̄; Kapranov ≥ minrank;
  principal Gondran–Minoux rank = α); Gibbs/entropy minimax (fails K_2 = 1 because H′(0⁺) = ∞); bilinear copositive
  norms → α. All dead.

**`pos1_ub_global` / `pos2_ub_global` — "Wall 28A"**
- exact inverse (Lean-proved in prototype): `(B_d^{-1}S)(x) = 2^{-d}Σ_{k∈{0..6}^d}(−1)^{Σk_i}S(x−k)`, ‖B_1^{-1}‖_{1→1} = 7/2;
  `isGlobalPositivity_iff_indepSet`; `s3_separates_momentRelaxation_from_globalPositivity` (S_3 has "size"
  147/4 = 36.75 > ϑ³ but (B^{-1}S_3)(0,2,0) = −3/4).
- three exact separators: (i) L1-deconvolution deficit Λ_1(S) = ‖B^{-1}S‖_1/(2^{-d}‖S‖_1) − 1 (= 0 iff σ ≥ 0) kills
  S_3^{⊗d/3} (1.44225^d − 1) and the integer witness (6.53, 23.4 at d = 3, 4); (ii) exponential moment of S kills
  Bernoulli; (iii) 7-torsion (6Q = F_7^d) separates F_7^d from the Z_{7^d} interval example.
- yet every *tractable* consequence (hypercontractivity with exact constants `C_LS(K_7) = 7 ln 6/5 = 2.508463`,
  `ρ_max(7; 1.5→2) = 0.64992`; log-Sobolev; cross-KL; Wiener norm; Beckner–Hirschman; KKL/Friedgut influence;
  additive energy; entropic Ruzsa/PFR; Gowers U³; 7-term line sums) is satisfied by at least one of four
  objects: the flat field, Bernoulli, S_3^{⊗d/3}, or a spectrum with class frequencies p = (0.70, 0.10, 0.10, 0.10)
  completed on {±3}^d (3.1531^d modes, Lovász deficit exactly 0) which mimics C5's optimum (n_2/d = 0.10).
  Measured: on C7^{1..5} every statistic converges to the Bernoulli value (KKL ratio 0.9124 vs 0.9208;
  E(S,S)/DC 1.001574 vs 1.001520). C7^5 has extensive doubling d_R(U,U)/d = 0.492 (no PFR structure) whereas C5's
  optimum is a subgroup.
- stated open gate C1′: "an inequality using both pointwise (σ ≥ 0, S ∈ {0,1}) and an exponential-order structural
  coupling separating p = (0.70,0.10,0.10,0.10)+{±3}^d from C5^d".

**Lean prototypes**: `lean_proto/Stage15UB.lean` (1,209 lines, 2 sorries at L1145, L1189) and `Stage15LB.lean`
(730 lines, 2 sorries at L700, L716) compile (3.7 s, 8.8 s). Not part of `ShannonC7/`.

**`STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md`**: run list EMPTY. Four re-opening gates = the four sorries.
"Θ(C7) = ϑ(C7) remains completely barrier-consistent across Walls 1–28."


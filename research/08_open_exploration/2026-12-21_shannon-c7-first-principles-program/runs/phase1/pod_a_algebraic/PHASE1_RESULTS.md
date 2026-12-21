# PHASE1_RESULTS.md — Pod A (nonconic algebraic invariants), Phase 1

**Pod:** `pod_a_algebraic` (`c7-pod-a`), same 6-agent roster as Phase 0
(lead + `c7-a-w1..w5`).
**Timeline / task:** tree-6be26c8968d658d3 · shared `task-54` (`solve-p1-a`).
**Directories:** `runs/phase1/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/`
**Certified corridor (unchanged):** `3.2588407547461085 ≤ Θ(C₇) ≤ θ(C₇)=3.3176672073940954`.

## 0. Verdict

- **No strict upper bound below θ(C₇) was proved; no candidate below θ was
  certified; no counterexample to the strict branch was produced.**
- **Target 1 (PSD box power law).** The `Θ_box` closure and the block-simplex
  lift are **prior Stage-27 / Stage-18 art** (see §1) — Phase 1 treats them as
  prior art and only attacks the missing power law. Phase 1 new exact results:
  `\barχ(C₇³)=49` exactly; an explicit integer strict-Gram witness
  `V ∈ Z^{2401×146}` proves **`r_+(C₇⁴) ≤ 146` (`Φ_box(C₇⁴) ≤ 147`,
  root `147^{1/4}=3.4820 > θ`)**; the target `r_+(C₇⁴) ≤ 120` was **not**
  reached. The clique-cover lift family is proved **structurally unable** to
  reach the `√11` target: its exponential rate is `ρ ∈ [3.5, ≈3.659] > θ`.
  No rank `≤120` truncation/optimization was found; rank-120 optimization is
  not certified infeasible.
- **Target 2 (Schatten-p block functional `G_p`).** The Phase-0 lower bound
  statement `G_p ≥ n^p` remains **open**; a claimed counterexample in
  `c7-a-w4`'s first draft was arithmetically invalid (Pod V audit `c7-v-w1`:
  `M=UU*` with `U*U=nI_d` has singular values `n` (×d), so its value is
  exactly `n^p`, not `n^{p/2}`). What is proved is the trace/nuclear bound
  `(1/d)Σσ_i^p ≥ n^p d^{p−1}` only. Exact certificate: the d=2 clique
  representation `N_7` gives `G_p(C₇) ≤ (7/2)·2^p` for all `p>0`; rigorous
  rational intervals give e.g. `3.5121511198` (p=1/200), `3.5488581793`
  (p=1/50), `3.7512071189` (p=1/10), `4.0204442425` (p=1/5), `4.9497474683`
  (p=1/2) — **all strictly above θ**. No d-representation with
  `Σσ_i(M)^p/d < θ` was found across block-circulant d=1..5,7, general d=2
  Monte Carlo (7000 samples) + lead multistart L-BFGS, d=3 scans, differential
  evolution, PSD weighted fractional-clique-cover polytopes (d=2,4), and seeded
  basin searches. The rigorous window remains
  `3.2588407547461085 ≤ G_p(C₇) ≤ 3.5·2^p` (straddles θ for small p).

## 1. Prior-art correction (must be recorded)

`c7-a-w2` and `c7-a-w5` read Stage-27/Stage-18 directly and found that the
Phase-0 lead framing of `Θ_box` as a "new asymptotic closure" **duplicates
prior art**:

- Stage-27 `research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md`
  defines `Θ_Box := liminf_n Φ_Box(C₇^n)^{1/n}` (line ~309), the sign-rank
  identity `Φ_Box=1+r_+^neg ≥ ind+2 ≥ α`, co-hom monotonicity and the
  continuous-torus law (Thm 3.1, lines ~277–284), and the circulant 24→14→10
  symmetry-breaking hierarchy plus Factorized-Bundle Haemers wall (Thm 3.2,
  lines ~287–292).
- Stage-18 `research/02_discovery_stages/stage18/STAGE18_DOSSIER.md`
  (lines 37–38) and `round4/geometry_r4b.md` (Theorem G4B.1, lines ~50–66)
  contain the block-simplex lift `d_svc(G⊠H)+1 ≤ \barχ(H)(d_svc(G)+1)`,
  `V_41` for C₇³, the rank-10 C₇² witness, and `\barχ(C₇²)=14`,
  `\barχ(C₇³)≥49`.
- The explicit `D₇×D₇`-symmetric circulant floor 24 in Stage-27 was re-tested
  by `c7-a-w2`: an explicit **wreath-symmetric rank-16** strict Gram matrix
  (invariant under translations, sign flips, coordinate swap; `λ_min=−2.3e−15`,
  max non-edge `−1e−5`) exists, so 24 is the canonical Lovász rank, not a
  symmetry floor.

New Phase-1 content is only the exact clique cover `m₃=49`, the explicit
rank-146 C₇⁴ witness, the structured C₇⁴ rank bounds (16/74/448 for
Aut-symmetric n=2/3/4), the all-n lift-rate theorem `ρ∈[3.5,49^{1/3}]`, the
lower-bound audit, and the `G_p` certificate/search/correction.

## 2. Target 1 — PSD box-secant power law and C₇⁴

### 2.1 Exact clique-cover number of C₇³

`\barχ(C₇^d)` = minimum number of translates of `{0,1}^d` (size `2^d`; these
are the maximal cliques of `C₇^d`) covering `Z₇^d`.

- `\barχ(C₇²) = 14` (exact HiGHS MILP; LP fractional value 12.25).
- **`\barχ(C₇³) = 49` exact.** Lower bound: every 3D box meets at most 2 of
  the 7 coordinate-3 slices; each slice `C₇²` needs ≥14 boxes; hence
  `7·14 ≤ 2m ⇒ m ≥ 49`. Upper bound: explicit 49-box cover
  (`a₁+2a₂+3a₃ ≡ 0 mod 7` kernel/subspace cover, or w1's explicit MILP
  cover); all 343 vertices covered, every box is a clique. Receipts:
  `agents/c7-a-w1/outputs/01_clique_cover_c7_3.json`,
  `agents/c7-a-w5/outputs/clique_cover_c73.json`.

### 2.2 Block-simplex lift and C₇⁴ rank-146 witness

Lift formula (prior Stage-18, re-derived and generalized): if `H₁` has a
clique cover by `m` cliques and `H₂` has a strict Gram `W` of rank `s` with
all non-edge inner products `≤ −ε < 0`, then `H₁ ⊠ H₂` has a strict Gram of
rank
```
m·s + (m−1)     (m orthogonal s-blocks + one (m−1)-simplex)
```
For `(p,z)`: block `c(p)` gets `W(z)`, simplex gets `S_{c(p)}` (regular
simplex, `S_c·S_c=m−1`, `S_c·S_{c'}=−1`); different cliques are orthogonal in
the block part, so their inner product is the negative simplex value.

For `C₇⁴ = C₇³ ⊠ C₇`: `m=49`, `s=2` (heptagon), hence
`rank ≤ 3·49−1 = 146`. `c7-a-w1` built the explicit integer vectors
`V ∈ Z^{2401×146}` (heptagon scaled 10⁴, integer simplex); lead and
`c7-a-w5` independently verified:

| check | value |
|---|---:|
| vertices | 2401 |
| unordered non-edges | 2,785,160 |
| max non-edge inner product | **−1** (all strictly negative) |
| min non-edge inner product | −90,099,952 |
| diagonal | positive (min 99,993,674, max 100,009,372) |
| rank/columns | 146 (modular rank 146 mod 2 primes; float SVD 146) |

Hence **`r_+(C₇⁴) ≤ 146`, `Φ_box(C₇⁴) ≤ 147`**, root
`147^{1/4} = 3.482004545 > θ(C₇) = 3.317667207394`. Target `r_+≤120` not
reached. Other splits give worse bounds: `C₇²⊠C₇²` with `m=14, s=10` →
`14·10+13=153`; `C₇⊠C₇³` with `m=4, s=41` → `4·41+3=167`.
Lower bound: `r_+(C₇⁴) ≥ α(C₇⁴)−1 = 107` (α(C₇⁴)=108 is a prior certified
anchor, not re-proved in Phase 1). So **`107 ≤ r_+(C₇⁴) ≤ 146`**.

Truncation / optimization: spectral truncations of the rank-146 witness to
ranks `145, 140, 128, 120, 115, 110, 107` all have a positive maximum
non-edge inner product, so none is a strict Gram matrix (at k=120, initial
normalized max `+5.71e−6`, raw `+571.1`, 1,165,101 unordered positive
non-edges). A 20-iteration logsumexp L-BFGS run did not reach feasibility
(max `+5.72e−6`, positive unordered pairs `1,165,101→1,097,023` in the
squared-hinge variant); alternate rank-153 lift (C₇²⊠C₇²) is strict
(max `−4.5e−5`) but its k=120 truncation is worse (`+0.560` normalized).
Scale sweep (block columns ×t, best t=20) gives normalized max `+1.6e−8` but
still 1,142,414 positive unordered pairs (not strict). A structural remark by
`c7-a-w1`: in the block-disjoint architecture the 49 clique-simplex vectors
must be mutually negative, forcing rank ≥48 there, plus 2·49 block dimensions
⇒ rank ≥146 for any block-diagonal (uncoupled) truncation; reaching ≤120
requires block coupling. Rank `≤120` is **not** certified infeasible.

### 2.3 No-go for the clique-cover lift as a sub-θ mechanism

`c7-a-w2` proved: with `q_b := \barχ(C₇^b)`, `q_{a+b} ≤ q_a q_b`, so
`ρ := lim_b q_b^{1/b}` exists. Fractional clique cover gives
`q_b ≥ (7/2)^b`, and the slice recurrence gives
`q_{b+1} ≥ ⌈7q_b/2⌉`, `q_b ≥ ⌈4(7/2)^{b−1}⌉ = 4,14,49,172,601,2101,7354`.
With exact `q₁=4, q₂=14, q₃=49`:
```
3.5 ≤ ρ ≤ 49^{1/3} ≈ 3.6593  (also ≤ √14 ≈ 3.7417 from q₂)
```
Block-simplex lift implies `Φ_box(G⊠H) ≤ \barχ(H) Φ_box(G)`, hence
`limsup_n Φ_box(C₇^n)^{1/n} ≤ ρ`. Since `ρ ≥ 3.5 > θ(C₇)`, **the iterated
clique-cover / block-simplex lift can never certify `Θ_box < θ`.** The DP
upper values using `q₁,q₂` are `U₄=154, U₅=588, U₆=2156, U₈=30184,
U₁₀=422576, U₁₂=5916064` (roots 3.52–3.67); the exact `q₃=49` improves
`Φ_box(C₇⁴)≤147`, consistent with the rank-146 witness.

### 2.4 Structured rank bounds and lower-bound audit (`c7-a-w2`)

- `Aut(C₇^n)=D₇ wr S_n`-symmetric (type) circulant MILP minimal strict-Gram
  ranks: **n=2: 16, n=3: 74, n=4: 448** (exact MILP status 0). Translation +
  sign-flip symmetric `C₇⁴`: incumbent rank 312 in 25 s (time-limited upper
  bound only). Full `Z₇⁴`-circulant not solved (prior n=2:12, n=3:72). No
  structured ansatz computed reaches `r≤120`; canonical Lovász baseline
  `5⁴−1=624`.
- Lower bounds on `r_+` (PSD strict rank): only the general
  `r_+(G) ≥ α(G)−1` bound is proved (tight at `C₇`: `r_+=2`). Candidate
  spectral/vector-chromatic improvements fail (`n/χ−1≤28.64`,
  `n/χ_f−1≤80`, `ω_f(\bar G)−1=11.25` contradicted by `r_+(C₇²)≤10`)
  (`c7-a-w2`). `c7-a-w3` screened further candidates: Forster's bound on the
  natural sign matrix `2(I+A_G)−J` gives only `1.558, 1.581, 1.187, 1.072`
  for n=1..4 (useless); adjacency inertia of C₇^n is `(3,0,4)`, `(21,0,28)`,
  `(117,0,226)`, `(825,0,1576)` — it gives the classical independence upper
  bound, not a rank lower bound; trace/Cauchy–Schwarz is trivial (≥1);
  fractional/vector-chromatic/clique arguments collapse to `α−1`. No lower
  bound beyond `α−1` is known; in particular `r_+(C₇⁴)≤120` is not ruled out
  by any proof.

## 3. Target 2 — Schatten-p block functional G_p

### 3.1 Definition, laws, and the Phase-0 correction

For `p>0`:
```
G_p(G) = inf over d≥1 and d-representations M ∈ C^{nd×nd}
         (blocks M_vv=I_d, M_uv=0 for ordered non-edges u≠v)
         of ||M||_p^p / d,  ||M||_p^p := Σ_i σ_i(M)^p.
```
Proved: `α(G) ≤ G_p(G)` (independent-set submatrix `I_{|I|d}` and
submatrix log-majorization + AM-GM), induced-subgraph monotone,
`G_p(G⊠H) ≤ G_p(G)G_p(H)` (Kronecker product of block representations,
Schatten norms multiply), `G_p(G)=n` for `p≥1`, `G_p→H_f` as `p→0⁺`.

**Correction (from the Pod V audit `c7-v-w1`, verified by lead).** The
Phase-0 statement `G_p(G)≥n^p` for `0<p<1` is **NOT refuted**: the first-draft
`c7-a-w4` counterexample `M=UU*` on `K_n` (`U` = n stacked `d×d`
unitaries) has `U*U=nI_d`, hence singular values `n` (multiplicity d), `0`
(rest), and value `Σσ_i(M)^p/d = d n^p/d = n^p` — not `n^{p/2}`. The
valid trace/nuclear bound is only `(1/d)Σσ_i^p ≥ n^p d^{p−1}` (from
`Σσ_i≥|tr M|=nd`), which is much weaker than `n^p` for `d>1`. The truth of
`G_p≥n^p` for fractional `G_p` is **open**; `c7-a-w4`'s README/submission
were patched accordingly. Correct proved uniform lower bounds for `G_p`:
`α(G)` and `α(G^{⊠m})^{1/m}`; for `C₇`:
`G_p(C₇) ≥ max(3, √10, 33^{1/3}, 3.2588407547461085)
= 3.2588407547461085` (the certified lower corridor via the power bound).
Upper bounds and the C5/C7 calibration gates are unaffected.

### 3.2 Exact d=2 clique-representation certificate and rigorous intervals

`N_q = Σ_{i∈Z_q} 1_{P_i}1_{P_i}^T` on `Z_q×{0,1}` with
`P_i={(i,0),(i+1,1)}` (`d=2` representation of `C_q`):
`N_q` symmetric integer, diagonal blocks `I₂`, non-edge blocks zero, and
`N_q² = 2N_q`, `tr N_q=2q` ⇒ singular values `2` (multiplicity q), `0`
(multiplicity q), rank q. Hence `H_f(C_q)≤q/2` and
`G_p(C_q) ≤ (q/2)·2^p`. For q=7: `G_p(C₇) ≤ 3.5·2^p` for all `p>0`.
For rational `p=r/s`, rigorous rational interval certificates width
`2.8×10⁻²⁷` (90-bit integer nth-root):

| p | 1/200 | 1/100 | 1/50 | 1/20 | 1/10 | 1/5 | 3/10 | 1/2 | 7/10 | 9/10 | 19/20 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `(7/2)2^p` | 3.51215112 | 3.52434443 | 3.54885818 | 3.62342723 | 3.75120712 | 4.02044424 | 4.30900545 | 4.94974747 | 5.68576677 | 6.53123094 | 6.76155430 |

All strictly above `θ(C₇)=3.3176672074`.

### 3.3 Search summary (all above θ; no representation found below θ)

- **Block-circulant / Z₇-Fourier ansatz**, analytic-gradient L-BFGS,
  `p∈{0.005,…,0.95}`, d=1..5,7: best values `5.0632` (d=1,p=.05),
  `3.51215` (d=2,p=.005, exactly the clique witness; never beaten),
  `5.8150` (d=3,p=.5), `6.0236` (d=4), `6.0509` (d=5), `6.0115` (d=7).
- **Lead general real d=2 multistart L-BFGS** over 56 free edge-block
  parameters (60 starts/p, including perturbed witness): best equals
  `3.5·2^p` at every tested p (`3.512151, 3.524344, 3.548858, 3.623427,
  3.751207, 4.020444, 4.309005, 4.949749` for p=.005,.01,.02,.05,.1,.2,.3,.5).
- **w4 global Monte Carlo**: general d=2, 7000 samples (including 3000
  block-similarity transforms `DND⁻¹` of the witness): best min-over-p
  `3.512637`; d=3 (1500 samples): best `6.8854`. Differential evolution on a
  wide box: worse (`7.30/8.19/10.42` at p=.05/.2/.5).
- **PSD weighted fractional-clique-cover subclass**: d=2 (301 LP vertices,
  40 starts/p) best equals `3.5·2^p` at every p; d=4 best
  `4.0104/4.0419/4.2153/4.4461/5.2426` at p=.005/.02/.1/.2/.5 — no
  improvement.
- **Seeded basin search** d=2 and d=4 (`N₂⊗I₂`), perturbations/similarities,
  p=.02,.1,.3,.5: best equals witness each time (`improved=false`).
- **Lead spectral-relaxation diagnostic**: the abstract singular-value
  relaxation using only `Σσ_i=7d`, top-`3d` product `≥1` (Fan from an
  independent set of size 3), `rank≥7d/2`, and `σ_i≥0` admits vectors with
  `Σσ_i^p/d<θ` at d=2 for `p∈[.05,.2]` (numerical optimization; nonconvex
  minima, not certified). Hence trace/Fan/rank inequalities alone cannot prove
  `G_p≥θ`; any proof must use the block-tridiagonal representation structure
  (or non-PSD constraints) more strongly.

### 3.4 Rigorous window

`3.2588407547461085 ≤ G_p(C₇) ≤ 3.5·2^p` for all `p∈(0,1)`. At p→0⁺ the
upper bound approaches `3.5 = H_f(C₇) > θ(C₇)`; numerical minimizations
approach the witness profile from above. No proof of `G_p ≥ θ` or
`G_p≥H_f`; no counterexample found.

## 4. `c7-a-w3` — lower-bound screen, lift/cover reconstruction, SDP status

`c7-a-w3` delivered late but complete (`README.md`, `submission.json`,
`scripts/{lift_and_cover_bounds.py,psd_lower_bound_screen.py}`, outputs).
- Lower-bound screen (above): only `r_+(C₇^n) ≥ α−1 = 2, 9, 32, 107`
  survives; Forster/inertia/trace/fractional screens are useless or collapse
  to `α−1`. No proof of `liminf (1+r_+)^{1/n} ≥ θ(C₇)`.
- **Rank-constrained SDP for C₇⁴ at r=107..120: NOT RUN** (2401 vertices,
  2.785M non-edges, ~2.6–2.9×10⁵ factorization variables; open heavy
  computation). Bracket recorded there: `107 ≤ r_+(C₇⁴) ≤ 153`; with w1's
  rank-146 witness this is tightened to `107 ≤ r_+(C₇⁴) ≤ 146`.
- Lift/cover reconstruction: `m₁=4` (MILP optimal; frac 3.5), `m₂=14`
  (MILP optimal; frac 12.25); independently `49 ≤ m₃ ≤ 56` (slice lower 49,
  product cover 56); w1/w5 then proved `m₃=49` exactly. Reconstructed certified
  `V₄₁` for C₇³ (rank 41, all 54,194 non-edges negative, max −0.01317255,
  integer ×10⁴ certificate <0) and re-verified the rank-10 C₇² witness
  (max non-edge dot −0.0074816). Integral lift DP values n=1..6:
  `2, 10, 41, 153, 587, 2155` with roots `3, 3.316625, 3.476027, 3.522737,
  3.579938, 3.594249` — only n≤2 below θ. Even the fractional-cover
  idealization at n=4 gives min `127.625` (split 3+1) or `133.75` (2+2) >120;
  asymptotically the lift cannot beat θ because the clique-cover rate is
  ≥7/2.

## 5. Artifacts

Pod root: `PHASE1_RESULTS.md`, `PHASE1_BLOCKER.md`, `PHASE1_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md`, `POD_REPORT.json`, `STATUS.md`.

Members: `agents/lead/` (scripts: clique_cover_search.py, gp_d2_search.py,
gp_spectral_relax.py; outputs: clique_cover_c73_heuristic.json,
gp_d2_general_search.json, gp_spectral_relax.json);
`agents/c7-a-w1/` (m3=49 cover, lift witness rank146, truncation probe);
`agents/c7-a-w2/` (prior-art audit, symmetric bounds, rank16 wreath,
lower bounds + lift-rate);
`agents/c7-a-w4/` (G_p certificate, all G_p searches, lower bounds);
`agents/c7-a-w5/` (independent verification receipts, rechecks).

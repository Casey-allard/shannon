# PHASE2_RESULTS.md — Pod A, Round 2: Schatten-p block functional `G_p(C₇)`

**Pod:** `pod_a_algebraic` (`c7-pod-a`); same 6-agent roster (lead + `c7-a-w1..w5`).
**Timeline / task:** tree-6be26c8968d658d3 · shared `task-62` (`solve-p2-a`).
**Scope:** ONLY `G_p` (Theta_box / box-secant closure NOT revisited — Stage-27
prior art).
**Directories:** `runs/phase2/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/`.

## 0. Verdict

- **No d-representation with certified `||M||_p^p/d < θ(C₇)=3.3176672073940954`
  was found**; **no proof of `G_p(C₇)≥θ` or `G_p(G)≥H_f(G)` was obtained.**
  The clique d=2 witness `N₇` remains the best known representation.
- Rigorous window (unchanged, all `p∈(0,1)`):
  ```
  3.2588407547461085 ≤ G_p(C₇) ≤ (7/2)·2^p
  ```
  with `G_p(C₇)=7` for `p≥1` and `G_p→H_f(C₇)=7/2` as `p→0⁺`.
- **New theorem (c7-a-w1): rank-7 d=2 classification.** Every rank-7 d=2
  representation `M` of C₇ over C is block-diagonal similar to `N₇`
  (`M_ij=C_i^T P_i^T P_j C_j^{-T}`, `P_i=[e_{i-1},e_i]`, `C_i∈GL₂(C)`),
  hence `M²=2M`, `spec={2⁷,0⁷}`, the product of its seven nonzero singular
  values is `≥2⁷`, and Weyl/Jensen gives `Σσ_i^p/2 ≥ (7/2)2^p > θ` for
  every `p>0`. Thus no rank-7 d=2 representation can beat θ; any
  counterexample must have rank ≥8 (d=2) or d≥3.
- **Phase-2 new results:** exact Fourier reduction of block-circulant
  representations and a proved all-`d` block-circulant lower bound
  `L_p(d)=(3d−1+(4d+1)^p)/d` (below the witness, showing spectral-only
  arguments cannot prove optimality); a **similarity-orbit theorem**
  (`G_p(DN₇D^{-1}) ≥ (7/2)2^p`); rigorous PSD/Hermitian-subclass bound
  `(7−2/d)3^{p−1}`; explicit counterexample profiles showing all standard
  trace/Fan/Frobenius/rank inequalities are insufficient; a sharp exact
  rational/interval certifier (θ enclosure width 3.73×10⁻⁶¹); a proposed
  block-identity Schatten lemma `Σσ_i(M)^p ≥ d n^p` (`M_vv=I_d`, open,
  numerically unrefuted, would cover `p≥log₇θ=0.6163`); and exhaustive
  negative search over structured families. **New theorem (w1): every rank-7
  d=2 representation is block-diagonal similar to N₇**, hence `M²=2M`,
  `spec={2⁷,0⁷}`, `∏σ_i≥2⁷` and `G_p≥(7/2)2^p>θ` on the whole rank-7 stratum
  (any counterexample needs rank≥8 at d=2, or d≥3).

## 1. Object and exact laws (recap)

`G_p(G)=inf over d≥1 and d-representations M∈C^{nd×nd}` (blocks
`M_vv=I_d`, `M_uv=0` for ordered non-edges `u≠v`) of
`||M||_p^p/d`, `||M||_p^p=Σ_i σ_i(M)^p`, `0<p<1`.

Proved (Phase 0–2):
- `α(G) ≤ G_p(G)`; induced-subgraph monotone; `G_p(G⊠H) ≤ G_p(G)G_p(H)`
  (Kronecker product of block representations, Schatten norms multiply);
- `G_p(G)=n` for `p≥1`; `G_p→H_f` as `p→0⁺`;
- `G_p(G) ≥ α(G^{⊠m})^{1/m}` for every `m` (tensor power `M^{⊗m}`), hence
  `G_p(C₇) ≥ Θ_lo = 3.2588407547461085` (and `≥3,√10,33^{1/3}`);
- fixed-d trace/nuclear bound `(1/d)Σσ_i^p ≥ n^p d^{p−1}` (from
  `Σσ_i≥|tr M|=nd`); `G_p≥n^p` itself is **open/unrefuted** (Phase-1
  correction retained; the K_n `UU*` “counterexample” is invalid: singular
  values are `n`×d, value exactly `n^p`).

## 2. Exact d=2 certificate and rational intervals

`N_q=Σ_{i∈Z_q}1_{P_i}1_{P_i}^T`, `P_i={(i,0),(i+1,1)}` on `Z_q×{0,1}`:
symmetric integer, diagonal blocks `I₂`, non-edge blocks 0, `N_q²=2N_q`,
`tr=2q`, rank q, singular values `2` (×q), `0` (×q). Hence
`H_f(C_q)≤q/2`, and `G_p(C_q)≤(q/2)2^p`; for q=7, `G_p(C₇)≤3.5·2^p` for all
`p>0`. `c7-a-w5`'s exact Fraction certifier (structure check, Faddeev–LeVerrier
charpoly, squarefree/Sturm isolation, integer nth-root propagation, rational θ
enclosure width 3.73×10⁻⁶¹) certifies `N₇` and values:
p=1/200 `[3.512151119783259, 3.512151119783262]`; p=1/2
`[4.949747468305832, 4.949747468305835]`; all strictly `>θ`. Rational
similarity `DN₇D⁻¹` gives `[3.515837607119, 3.515837607221]` (p=1/200)>θ.

## 3. Phase-2 findings per area

### 3.1 Representation-theoretic / block-circulant (`c7-a-w2`)

Block-circulant `M` is unitarily equivalent to `⊕_{m=0}^6 S_m`,
`S_m=I_d+ω^m B_+ + ω^{−m} B_-`, `ω=e^{2πi/7}`. Exact identities (verified to
1e-15): `Σ_m S_m=7I_d`, `Σ_m S_m^*S_m=7(I+B_+^*B_+ + B_-^*B_-)`.
Closed forms: `G_1=G_2=7` (all graphs), `G_p(C₇)=7` for `p≥1`, `G_{0+}=H_f=7/2`;
`N₇` has `(B_+,B_-)=(E_{01},E_{10})`, rank7, seven singular values 2.
- **Proved block-circulant lower bound:** rank `≥ceil(7d/2)` (H_f),
  `σ_i≥1` for `i≤3d` (interlacing from independent 3-set principal
  `I_{3d}`), nuclear `≥7d`; extreme-point bound
  `L_p(d)=(3d−1+(4d+1)^p)/d` (0<p<1). Values p=.5: `L_2=4.0`, `L_3=3.8685`,
  `L_5=3.7165`, `L_10=3.5403`, `L_20=3.4` — **strictly below** the witness
  `4.949747`, so generic spectral inequalities cannot prove all-d optimality.
- **Similarity-orbit theorem (proved):** for every block-diagonal invertible
  `D`, `DN₇D⁻¹` has rank7 and product of nonzero singular values `2^7`;
  Weyl/AM–GM gives `Σσ_i^p≥7·2^p`, i.e. `G_p≥(7/2)2^p` on the orbit.
  Numerics: 200 random similarities min `Σσ^.5=10.857 > 9.899` witness.
- **Search:** block-circulant d=2 best equals witness at p=.02,.05,.1,.2,.5,.8;
  d=4 padded witness same; d=3 worse (5.02–6.37). Hermitian `B_-=B_+^*` d=2
  equals witness; reflection `B_-=B_+` worse; general non-circulant complex
  d=2 best equals witness; general d=3 worse; d=1 best 5.06–6.46 (all ≥
  witness, d=1→5 as p→0). Gauge `DMD^{-1}` diagonal unitary preserves all
  singular values. Cyclic averaging **fails** for `p<1` (nonconvex):
  explicit d=1 `M=I+λE_{0,1}`, λ=100,p=.5: `||M||_p^p=15.10` vs cyclic
  average 26.47 (ratio 1.75); so no symmetrization to block-circulant.
- Conjecture (open): `G_p^{bc}(C₇)=(7/2)2^p`. Missing symbol-level inequality
  `Σ_m tr((S_m^*S_m)^{p/2}) ≥ (7/2)2^p d`.

### 3.2 Dual/trace/Fan/Frobenius/rank screens (`c7-a-w3`)

Valid bounds: trace/nuclear fixed-d `G_p≥7^p d^{p−1}` (→0 as d→∞); rank
`≥3.5d` (no uniform p<1 lower bound alone); Fan/interlacing `σ_i≥1` for
`i≤3d` ⇒ `G_p≥3`; Frobenius `Σσ²=||M||_F²≥7d` ⇒ `7^{p/2}d^{p/2−1}`;
tensor hierarchy ⇒ `G_p≥Θ_lo`; PSD/Hermitian subclass: block PSD ⇒
`||M_uv||≤1`, block Gershgorin `λ∈[0,3]`, concave extreme point
`Σλ^p/d ≥ (7−2/d)3^{p−1}` (exceeds θ only for `p≥0.3204`; not a general
lower bound).
- **Explicit profiles showing insufficiency** (satisfy trace=7d, rank≥3.5d,
  `σ_i≥1` for i≤3d, Fan, Frobenius): d=2 `σ=(9,1,1,1,1,1,ε)` gives
  `(9^p+5)/2<θ` for `p≤0.22` (3.022 at p=.02); d=10
  `(41,1×29,ε×5)` gives 3.008/3.045/3.205 at p=.02/.1/.3 (<θ up to .36);
  d=20 hierarchy profile through α₄ gives 3.31672<θ at p=.1. So **none of
  trace/Fan/rank/Frobenius (even through α₄) can prove a θ-level bound**;
  block-tridiagonal structure beyond these is required.
- d=2 analytic proof not completed; numerical L-BFGS-B over all 112 real
  parameters returns exactly the clique witness values; `min σ₇=0.61696<1`
  observed; a valid d=2 representation with edge block `tI₂`, `t=1.1` both
  ways has nonzero-singular-value product `0.0441<1` — refutes any
  `∏σ≥1`-type proof route.

### 3.3 Broad search + block-identity lemma (`c7-a-w4`)

- d=2 full multi-start non-block-circulant complex optimization (19 seeds/p,
  identity/witness/perturbations scales .05–2/random similarities/sparse,
  ε-homotopy then exact L-BFGS-B), p=.005,...: no improvement at every p
  (best = `3.5·2^p`: 3.512151, 3.548858, 3.623427, 3.751207, 4.020444,
  4.460962, 4.949747, 5.685767, 6.531231).
- d=3,4,5,6 seeded searches: d=4,6 reproduce witness; d=3 base 4.70–5.63;
  d=5 best 6.099 at p=.5 — no improvement.
- Hermitian d=2: witness best at all p. Rank-deficient alternating projection
  d=2 r=7..14, d=3 r=11..21: exact r≥11 (d=2), r≥18 (d=3) reached but profiles
  are huge (e.g. d=2 r=11: 5.755 at p=.02, 17.83 at p=.5) — no low-profile
  solution.
- Gauge/phase twists: per matched pair 2×2 block `[[1,z],[w,1]]`, |z|=|w|=1
  gives `σ₁²+σ₂²=4`; concavity makes `σ₁^p+σ₂^p` minimal at `(4,0)`
  (untwisted witness); generic phases increase it.
- **New candidate lemma (open):** for all `M∈C^{nd×nd}` with diagonal
  blocks `I_d` and `0<p≤1`, `Σσ_i(M)^p ≥ d n^p` (attained by `J_n⊗I_d`).
  No violation in 15-start analytic-gradient minimizations for
  `(n,d)=(2,2),(3,2),(2,3),(3,3),(4,2)` at p=.1,.5,.9. If proved,
  `G_p(G)≥n^p` for all G ⇒ `G_p(C₇)≥7^p`, exceeding θ for
  `p≥log₇θ=0.6163` (closes that range).
- Relaxation insufficiency: DE over all necessary constraints
  (`Σσ=14, Σσ²≥14, rank≥7, top-6 product≥1`) gives
  `3.0009, 3.0188, 3.0792, 3.2693, 3.6195` at p=.02,.1,.2,.35,.5 — below θ
  for p≤.35; general-d one-large pattern approaches 3 as d→∞. Proof needs
  block-tridiagonal structure.

### 3.4 Independent certification + search (`c7-a-w5`)

- Sharp certifier described in §2. It certifies `G_p<θ` or `≥θ` with no
  floats in bounds; certified `N₇`, rational similarity, rank14 integer
  candidate (all `>θ`).
- Search: 920 random integer/small-integer/rational d=2,3 block matrices
  best min-over-p **3.516556** (> clique 3.512151 >θ); 1,120 sparse patterns
  best 6.005; D7-symmetric d=2 best = witness, d=3 best 6.785; general d=2
  analytic-gradient best 6.50 (rank-deficiency ill-conditioning); similarity
  best 3.512748; weighted-clique LP vertices = witness; best integer
  candidate 6.502263 rank13 certified >θ.
- Profile frontier (necessary condition to beat θ at rank7 d=2): p=.005 needs
  one large + six tiny `ε<~2.4e−6`; p=.02 `ε<~0.0269`; p=.05 `ε<~0.175`.
- Sibling read-only rechecks all PASS: w1 (rank7 manifold best 3.512175; exact
  matching search best ≥clique; 0/1 exact-certified >θ), w2 (block-circulant
  d2 ratio=1.0), w3 (raw scores corrected for zero-singular inflation;
  recomputed best=clique), w4 (no improvement), lead (recomputed best=clique).

### 3.5 Lead — rank-7 d=2 manifold and complex search

- **Correction (lead bug found and fixed).** The first lead script's
  `NONEDGES` list omitted cyclic differences 4 and 5 (it kept only 2,3), so
  its 140→? constraints did not enforce zero blocks on all 14 unordered
  non-edges; its saved `gp_rank7_random_solutions.json` is marked `INVALID`
  and its low pseudo-determinants (`108.148`) are **not** C₇
  representations. With all non-edges enforced, the corrected script
  (`gp_rank7_random_solutions_corrected.py`) finds 58 rank-7 solutions, all
  with `M²−2M` residual ≤3×10⁻¹¹ and pseudo-determinant `≥151.3` (min; all
  ≥2⁷), numerically confirming w1's classification theorem. The earlier
  continuation (`gp_rank7_manifold.py`, also using the buggy list) gave
  pseudo-det 128–129.85 around N₇; those were valid only because N₇
  satisfies the missing non-edge zeros too.
- `w1`'s theorem (above) now proves the rank-7 stratum cannot beat θ and
  supersedes this numerical exploration. Best `G_p` over corrected rank-7
  samples is still >θ.
- `gp_d2_complex_search.py`: general complex d=2 (112 real parameters) with
  analytic SVD gradient. Gradient check 1e-9. Direct L-BFGS from perturbed
  witnesses suffers from the non-smooth `s^p` derivative at rank deficiency
  (best 6.50 at p=.005); not usable as evidence of a lower bound. (w4's
  ε-homotopy handled smoothing and recovered the witness.)
- `gp_spectral_relax.py` (Phase 1) and w3/w4 screens agree: necessary spectral
  constraints are insufficient.

## 4. Missing lemmas / next obligations

1. **`G_p(G) ≥ H_f(G)` for all G,p∈(0,1)** — would give `G_p(C₇)≥7/2>θ`.
   No proof, no counterexample.
2. **Direct `G_p(C₇) ≥ θ`** via block-tridiagonal structure beyond
   trace/Fan/Frobenius/rank.
3. **Block-identity Schatten lemma** `Σσ_i(M)^p≥d n^p` for `M_vv=I_d`
   (open, numerically supported; covers p≥0.6163 only).
4. **Symbol-level block-circulant inequality** proving `G_p^{bc}≥(7/2)2^p`.
5. **Explicit certified d-representation** (rational/integer, non-PSD allowed)
   with `Σσ_i(M)^p/d<θ` — disproof of the G_p lead. None found.
6. Tighten/refute the rank-7 profile frontier (`ε` thresholds) or prove a
   structural lower bound on the smallest singular value / determinant.

## 5. Artifacts

Pod root: `PHASE2_RESULTS.md`, `PHASE2_BLOCKER.md`, `PHASE2_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md`, `POD_REPORT.json`, `STATUS.md`.
Members: `agents/{lead,c7-a-w1..w5}/` each with README/submission/scripts/outputs.

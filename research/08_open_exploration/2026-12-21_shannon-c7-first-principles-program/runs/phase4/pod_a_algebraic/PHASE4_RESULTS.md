# PHASE4_RESULTS.md — Pod A, Round 4: fractional Haemers / G_p on Q_H; G_p(C7) lower bound

**Pod:** `pod_a_algebraic` (`c7-pod-a`); same 6 roster (lead + `c7-a-w1..w5`).
**Timeline / task:** tree-6be26c8968d658d3 · shared `task-67` (`solve-p4-a`).
**Directories:** `runs/phase4/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/`.

## 0. Verdict

- **Q_H theta-tightness is NOT refuted.** No fractional-Haemers / G_p /
  other nonconic upper bound below `θ(Q_H)=5.216754752740535` was certified.
  Best explicit certified G_p upper bound `G_p(Q_H) ≤ 6.398402` (d=3 clique
  partition, rational/Sturm certificate) is above θ; fractional Haemers
  obeys `√21=4.5825757 ≤ H_f(Q_H) ≤ 49/8=6.125` (explicit d=1 rank 7
  and fractional clique-cover bound 49/8); theta variants equal θ; box secant
  numerical `r_+(Q_H)=5` gives `Φ_box=6>θ` (and is not all-n multiplicative).
- **Major new theorem (w4): block-identity Schatten lemma is PROVED**:
  for any `M∈C^{nd×nd}` with all `d×d` diagonal blocks `I_d` and any
  `0<p≤1`, `Σ_i σ_i(M)^p ≥ d n^p`. Proof via Rotfel'd–Thompson
  singular-value subadditivity for concave `f` + a phase-averaging pinching
  inequality `‖E(M)‖_p^p ≤ n^{1-p}‖M‖_p^p`.
  Consequences: `G_p(G) ≥ n^p` for every n-vertex graph; in particular
  `G_p(C₇) ≥ 7^p`, hence **`G_p(C₇) ≥ θ(C₇)` for all
  `p ≥ log₇ θ(C₇) = 0.6162986961…`**. The strict-`G_p(C₇)<θ` possibility is
  restricted to `p < 0.6162986961`.
- This resolves the Phase-2/3 open lemma `G_p≥n^p` (which had been wrongly
  "refuted" then withdrawn). `G_p≥H_f`, `G_p(C₇)≥θ` for `p<0.6163`, and the
  rank≥8 d=2 lower bound remain open. No strict Θ(C₇) bound proved.

## 1. Q_H verified from first principles (lead, w1, w5)

`Q_H = Cay(Z7², S0)` with `S0 = {red(x): x∈{0,±1}³\{0}} ∪ {(0,0)}` where
`red(x)=(x2−(x1/B0)B1, x3−(x1/B0)B2)` for `B=(1,2,3)`; `|S0|=27`, nonzero 26.

| invariant | value | evidence |
|---|---:|---|
| vertices / degree / edges | 49 / 26 / 637 | lead, w1, w5, w3 |
| symmetry / connected | vertex-transitive, connected, no loops | w5 |
| α(Q_H) | **4** | HiGHS MILP; w5 brute force 211,876 4-subsets: 735 max 4-sets, 0 extendable to 5 |
| ω(Q_H) | **8** | MILP; maximal cliques: 49 size-8, 1330 size-7 (1379 total) |
| θ(Q_H) | **5.216754752740535** | CLARABEL 5.2167547527836655; exact `-35+98y−42y²`, y=2cos(π/7), equals θ(C₇)³/7; rational interval width 7.34e-60 |
| θ'(Q_H) (Schrijver) | 5.2167547577 (equal θ, no gap) | w3 CLARABEL |
| θ(complement) | 9.39281265592 | w3 |
| fractional clique cover | 49/8 = 6.125 | w3/w5; integer clique cover 7 (partition into 7 size-7 cliques) |
| adjacency eigenvalues | 11 distinct: 26, 10.3448(×2), 2.7409(×6), 1.8019(×6), 0.4450(×6), −0.8291(×2), −1.24698(×6), −1.5157(×2), −2(×6), −2.3351(×6), −6.4058(×6) | lead/w3 |
| Θ(Q_H) lower | **√21 = 4.58257569495584** (α(Q²)≥21; α(Q³)≥84) | prior Phase-3; w3 |

## 2. Fractional Haemers for Q_H (w1, lead)

`H_f(Q_H)=inf_d minrank_drep(Q_H)/d`, and `minrank(Q_H)` (d=1:
`M_vv≠0`, `M_uv=0` on the 539 unordered non-edges, edges arbitrary).

- **Exact upper bound `H_f(Q_H) ≤ 7` (d=1, all fields)** and `≤49/8=6.125`
  via the fractional clique cover. Q_H has a partition
  into 7 cliques of size 7; the block-diagonal `J₇` matrix (permuted) has
  `M_vv=1`, `M_uv=0` across cliques (non-edges) and rank 7 over any field.
  Also w1's exact `F₂[Z7²]` Fourier enumeration: a group-circulant fitting
  matrix of rank **7** over F₂ (trivial character + 2 Frobenius orbits of
  size 3); k=1 infeasible. (Lead independently rebuilt the 49×49 matrix:
  diag ones, zero outside S0, weight7, actual F2 rank 7 — a first-draft
  script printed "rank 1" due to a rank-formula bug; corrected value 7.)
- **Lower bounds:** `minrank(Q_H) ≥ α(Q_H)=4` (independent-set principal
  submatrix is diagonal nonzero); generally `H_f(Q_H) ≥ Θ(Q_H) ≥ √21 =
  4.582575695`. Fractional clique cover `49/8=6.125` gives the general bound
  `H_f(Q_H)≤\barχ_f(Q_H)=49/8=6.125` (explicit fractional clique cover
  verified), and the d=1 rank-7 matrix gives `≤7`.
  So **`4.582575695 ≤ H_f(Q_H) ≤ 6.125`**.
- **Field/ring screens (w1):** natural fitting family `I+cA` ranks over
  F_p: p=2:49, p=3:30 (c=1), p=5:43, p=7:35 (c=4), p=11:43, p=13:37,
  p=17:43 (others 48–49); 60 random symmetric fitting matrices per field
  min ranks 46/47/47/48 (p=2/3/5/7); translation-invariant circulant
  fitting matrices over C: 2000 random symmetric f all rank 49 (Fourier
  support full; stabilizer orbit indicators all support 49); Z[i] rank =
  rank over C; Z/4, Z/8, Z/6 local Smith invariants of I±A,I+2A,3I+A over
  Z/8 all exponent 0 (rank mod2 full 49); Z/6 via Z/2×Z/3; group algebra
  F_p[Z7²] min I+cA over F7 =35. **No fitting matrix of rank ≤5 found**
  (d=1); no rank≤6 certificate.
- **Numerical minrank_R:** lead's rank-r factorization search `M=UVᵀ`
  (L-BFGS on 1078 ordered non-edge + diagonal terms): r=5 best residual
  19.17, r=6 3.66 (not feasible); **r=7 residual 3.1e-16 (max nonedge
  dot 4.4e-9, max diag err 2.5e-10) and r=8 residual 7.2e-16** — numerical
  evidence `minrank_R(Q_H) ≤ 7` (consistent with the exact rank-7 field
  constructions). Exact/rational rank-7 certificate not extracted.
- **Fractional d≥2 probes (w1):** alternating-projection search for
  d=2,r=10 (`ratio=5<θ`): 24 trials best residual 4.96 (expected feasible
  <1e-7), no convergence; d=2,r=11 12 trials best 4.35; d=3,r=15 and
  d=4,r=20 not reached at close-out. No fractional sub-θ representation.

## 3. G_p and other nonconic upper bounds for Q_H

### 3.1 G_p upper bounds (w5, w2, lead, w4)

`G_p(Q_H) = inf ‖M‖_p^p/d`; proven lower bounds: `α=4`, tensor hierarchy
`Θ(Q_H)≥√21`, and (new w4 theorem) `G_p(Q_H) ≥ 49^p` for `0<p≤1`.

Exact clique-partition d-representations (integer incidence, rational/Sturm
certificates by w5):
- d=1 (7 cliques of size7): rank 7, `G_p(Q_H) ≤ 7·7^p` (7.068439 at p=.005,
  7.715302 at p=.05, 8.5037 at p=.1, 10.3304 at p=.2).
- d=2 (13 cliques, 7×8+6×7): `G_p(Q_H) ≤ 6.565911`.
- d=3 (19 cliques, 14×8+5×7): **`G_p(Q_H) ≤ 6.398402`** at p=1/200 and
  p=1/20, exact intervals `[6.39840181, 6.39840181]`; **best explicit
  certified upper bound**.
Search negatives: block-circulant Z7²-Fourier d=1 best 36.09–48.63 (lead),
d=2 37.67–46.79 (w2/w4); general d=1 seeded best 7.715 (w2); d=2 seeded
best 6.5659; translation-orbit-averaged d=2 43.87; 30 random fractional
cover mixtures d=1 best 28.88 (w5); alternating projection rank13/16/20/24
d=2 residuals 2.66/0.28/0.37/0.45; similarity samples no improvement.
No value below θ(Q_H) found.
**New p-range closure by w4 theorem applied to Q_H:** for
`p ≥ log₄₉ θ(Q_H) = 0.42443…`, `49^p ≥ θ(Q_H)`, so G_p(Q_H) cannot refute
theta-tightness there. Open range p<0.42443. Window:
`max(√21,49^p) ≤ G_p(Q_H) ≤ 6.398402` (for p<.42443), θ inside.

### 3.2 Box secant / theta variants / other bounds (w3)

- **Box secant `r_+(Q_H)`:** proved `r_+≥α−1=3` (obtuse-rank lemma).
  Numerical multistart L-BFGS-B (logsumexp, betas 4→400, 36 starts):
  r=3 best max nonedge dot +0.2170; r=4 best +0.00785 (8 starts), +0.00225
  (36 starts); **r=5 strict fit found**: 49×5, rank5, diag dev 4.4e-16,
  all 539 nonedges negative, max −0.0590997, min −0.92516 (witness saved).
  r=6..9 also valid. So numerically `r_+(Q_H)=5`, bracketed [3,5];
  `Φ_box=1+r_+=6 > θ(Q_H)=5.21675` — no finite-level beat. Even a rank-4
  fit would give finite-level `Φ_box=5<θ` but `1+r_+` is NOT submultiplicative
  (Phase 0/1), so it could not by itself refute theta-tightness.
- **Theta variants:** Lovász theta SDP 5.21675475705; Schrijver θ′
  (X_ij≥0 on nonedges) 5.21675475770 (=θ, no gap); θ(complement)=9.39281266;
  fractional clique cover 6.125>θ; weighted theta uniform reproduces θ;
  CVZ quantum/projective ranks ≥θ or no lower candidate; analytic/slice/
  partition ranks not computed (finite-level only without multiplicative
  lift). No variant gives <θ with all-n multiplicativity.
- **Lower bounds:** `Θ(Q_H) ≥ √21 = 4.58257569495584` (α(Q_H²)≥21,
  α(Q_H³)≥84); any valid universal upper bound F must satisfy
  `F(Q_H) ≥ √21`; refuting theta-tightness needs `F(Q_H) ∈ [√21, θ(Q_H))`.

## 4. G_p(C₇) lower-bound proof (w4 major theorem)

**Theorem (block-identity Schatten lemma).** For every `n,d≥1`,
`M∈C^{nd×nd}` with all diagonal `d×d` blocks `I_d`, and `0<p≤1`,
```
Σ_i σ_i(M)^p ≥ d n^p .
```
**Proof.**
1. *Rotfel'd–Thompson subadditivity:* for `A,B∈M_m(C)` and concave
   `f:[0,∞)→[0,∞)` with `f(0)=0`,
   `Σ_i f(σ_i(A+B)) ≤ Σ_i f(σ_i(A)) + Σ_i f(σ_i(B))`. With `f(x)=x^p`,
   `‖A+B‖_p^p ≤ ‖A‖_p^p + ‖B‖_p^p` for 0<p≤1 (classical: Rotfel'd 1969;
   Thompson, Pacific J. Math. 66 (1976) 285–290). w4's numerical sanity:
   30,000 random complex/real pairs × p grid, 0 violations.
2. *Pinching inequality:* let `P₁,…,P_n` be orthogonal projections summing
   to `I` with `rank P_i=d`, `E(M)=Σ_i P_i M P_i`. With
   `Z=Σ_i ω^i P_i` (ω=e^{2πi/n}, unitary),
   `E(M)=(1/n)Σ_{k=0}^{n−1} Z^k M Z^{−k}`; each `Z^k M Z^{−k}` is
   unitarily similar to M, so subadditivity gives
   `‖E(M)‖_p^p ≤ n^{1−p}‖M‖_p^p`. (Numerical sanity: 4000 matrices,
   (n,d)∈{(2,1),(2,2),(3,1),(3,2),(2,3),(4,1)}, 0 violations.)
3. If the diagonal blocks of `M` are `I_d`, then `E(M)=I_{nd}` so
   `‖E(M)‖_p^p=nd`, hence `nd ≤ n^{1−p}‖M‖_p^p`, i.e.
   `‖M‖_p^p ≥ d n^p`. ∎

**Corollaries.**
- `G_p(G) ≥ n^p` for every n-vertex graph and 0<p≤1.
- `G_p(C₇) ≥ 7^p`; hence `G_p(C₇) ≥ θ(C₇)=3.3176672073940954` for
  `p ≥ log₇ θ = lnθ/ln7 = 0.6162986961…`. (At p=1 both `7^p` and clique
  upper `3.5·2^p=7` equal 7.)
- Combined window: for `0<p<0.6162986961`,
  `max(7^p, 3.2588407547461085) ≤ G_p(C₇) ≤ 3.5·2^p`.
- Applies to every graph, e.g. `G_p(Q_H) ≥ 49^p`, closing the Q_H G_p
  sub-θ possibility for `p ≥ log₄₉θ(Q_H)=0.42443…`.

**Remaining open:** `G_p(C₇) ≥ θ` for `p<0.6162986961`; `G_p(G)≥H_f(G)`;
rank≥8 d=2 lower bound `Σσ_i^p/2≥θ`; exact rational rank-7 certificate for
`minrank_R(Q_H)`; any certified fractional-Haemers/G_p bound for Q_H in
`[√21, θ(Q_H))`.

## 5. Artifacts

Pod root: `PHASE4_RESULTS.md`, `PHASE4_BLOCKER.md`, `PHASE4_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`.
Member dirs: `agents/{lead,c7-a-w1..w5}/` with README/submission/scripts/outputs
(lead: qh_basic.json, qh_simple_fitting_ranks.json, qh_gp_d1_fourier_search.json,
qh_minrank_factor_search.json, qh_minrank_factor_r{5,6,7,8}.npy).

# c7-a-w4 — Phase 1, Target 2: the Schatten-p block functional `G_p`

**Agent:** `c7-a-w4` (Pod A, direct worker). **Date:** 2026-12-21 (Phase 1).
**Write scope:** this directory only (`runs/phase1/pod_a_algebraic/agents/c7-a-w4/`).
**Status: working report; updated as results arrive. No Θ(C7) bound below
ϑ(C7)=3.3176672073940954 is claimed.**

Ground truth: `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`,
`Θ(C5)=√5=2.23606797749979`, `α(C7)=3, α(C7²)=10, α(C7³)=33`,
`H_f(C7;F)=7/2` for every field, `minrank_F(C7)=4`, `minrank(C7²)≥12`,
`minrank(G27)=7<9=ϑ(G27)`.

---

## 1. Definition and exact laws (inherited from Phase 0, re-verified)

For a graph `G` on `n` vertices and `p>0`:
```
M is a d-representation of G  iff  M ∈ C^{nd×nd} indexed by V(G)×[d],
       M_vv = I_d,  M_uv = 0_d for every ordered non-edge u≠v.
G_p(G) = inf_{d≥1} inf_{M d-rep of G} ||M||_p^p / d,
||M||_p^p = Σ_i σ_i(M)^p   (0^p := 0).
```
Exact laws (proofs in Phase 0 README, reproduced by the same arguments):
| law | statement |
|---|---|
| normalization | `α(G) ≤ G_p(G)` for all p>0; `M_II = I_{|I|d}` on an independent set and submatrix log-majorization (`s(B)≺_log s(A)`) give `||M||_p^p/d ≥ |I|`. |
| monotonicity | induced-subgraph monotone (and complement-homomorphism monotone where applicable). |
| submultiplicativity | `G_p(G⊠H) ≤ G_p(G)G_p(H)` (M⊗N is a d₁d₂-representation; Schatten norms multiply). |
| p≥1 collapse | `G_p(G)=n` for all p≥1 (trace=nd, power mean, identity attains). |
| p→0+ | `G_p(G) → H_f(G)` as p→0+ (fractional Haemers). |
| elementary bounds | `G_p(G) ≥ α(G)`; `G_p(G)^m ≥ α(G^{⊠m})`; for fixed d `(1/d)Σσ_i^p ≥ n^p d^{p-1}` (equals `n^p` at d=1); for C7 `G_p(C7) ≥ 3.2588407547461085` (and `≥ 7^p` **conditional** on the open bound `G_p ≥ n^p`). |

**Correction to the Phase 0 note (revised).**  The Phase-0 claim
`G_p(G) ≥ n^p` for 0<p<1 is not established by the trace argument: the
nuclear bound `Σσ_i ≥ |tr M| = nd` gives only
`(1/d)Σσ_i^p ≥ (nd)^p/d = n^p d^{p-1}` for a fixed d (equal to `n^p` only at
d=1).  An earlier Phase-1 note wrongly announced a counterexample using `K_n`,
`U` = n stacked `d×d` unitaries and `M=UU^*`: there `U^*U=n I_d`, so the
nonzero singular values of `M=UU^*` are `n` with multiplicity `d`, and
`Σσ_i(M)^p/d = d n^p/d = n^p`, **not** `n^{p/2}`.  Thus this example does not
refute `G_p≥n^p`; whether `G_p(G)≥n^p` holds for all G, d, p∈(0,1) remains
**open/unrefuted**.  The single-matrix `F_p` proves `F_p(G)≥n^p` directly
(no division by d).  Currently proved uniform lower bounds for `G_p` are only
`α(G)` and the power bounds `α(G^{⊠m})^{1/m}` (plus the fixed-d trace bound).

**Explicit optimal fractional-Haemers representation (exact certificate).**
For `C_q`, `q` odd, `d=2`: vertices `(i,a)∈Z_q×{0,1}`; let
`P_i={(i,0),(i+1,1)}` (mod q), `N_q = Σ_{i=0}^{q-1} 1_{P_i}1_{P_i}^T ∈ {0,1}^{2q×2q}`.
`N_q` is a valid d=2 representation (`N_vv=I_2`, zero non-edge blocks) and
satisfies `N_q² = 2 N_q` with `tr N_q = 2q`, so its eigenvalues/singular values
are `2` with multiplicity `q` and `0` with multiplicity `q`; `rank N_q=q`.
Hence `H_f(C_q) ≤ q/2` (C7: 7/2, C5: 5/2) and the **rigorous bound**
```
G_p(C_q) ≤ (q/2) · 2^p          all p>0.
```
For C7: `G_p(C7) ≤ 3.5·2^p`: p=0.005→3.51215, 0.02→3.54886, 0.05→3.62343,
0.1→3.75121, 0.2→4.02044, 0.3→4.30901, 0.5→4.94975, 0.95→6.76155.  Every
value is >ϑ(C7); as p→0+ it approaches 3.5 from above.
Certificate script: `scripts/certify_clique_rep.py` (integer arithmetic:
`N²=2N`, diagonal blocks, non-edge zeros; exact formula `(q/2)2^p`).

---

## 2. Phase 1 search programme for `G_p` (task-54, Target 2)

We sought either (i) a d-representation with `Σσ_i(M)^p/d < ϑ(C7)=3.317667...`
(certifiable), or (ii) a proof that `inf G_p(C7) ≥ ϑ(C7)` / `≥ H_f=3.5`.
All numerical values below are **upper bounds on the infimum** (explicit
matrices), unless marked lower bound. Singular values are thresholded at
`τ=1e-10/1e-11` in exact re-evaluation.

### 2.1 Block-circulant / Z7-Fourier ansatz (d=1..5)
A block-circulant d-representation is `M_{(i,a),(j,b)}=B_{j-i}[a,b]` with
`B_0=I_d`, `B_{±2}=B_{±3}=0`, `B_{±1}=B_±` free.  It is unitarily equivalent to
`⊕_{m=0}^6 S_m`, `S_m=I_d+w^mB_++w^{-m}B_-`, `w=e^{2πi/7}`, so
`G_p ≤ (1/d)Σ_{m,j}σ_j(S_m)^p`.  Analytic-gradient L-BFGS-B over `B_+,B_-`
(`scripts/gp_blockcirculant.py`, `outputs/gp_blockcirculant.json`), p grid
0.005..0.95, random + identity + clique-witness seeds:
| d | best min-over-p value found | at p | comment |
|---:|---:|---:|---|
| 1 | 5.0632 | 0.05 | circulant scalar symbols |
| 2 | **3.51215** | 0.005 | recovers clique witness `(7/2)2^p` exactly at every p |
| 3 | 5.8150 | 0.5 | no improvement; d=3 cannot embed d=2 witness |
| 4 | 6.0236 | 0.5 | no improvement |
| 5 | 6.0509 | 0.5 | no improvement |
| 7 | 6.0115 | 0.5 | no improvement |
At d=2 the optimizer reproduces the clique-witness values
`3.5·2^p` to ~1e-6 at every p and never beats them.  Note d=4,6 admit the
padded clique witness `N_7⊗I_{d/2}` with the same value `(7/2)2^p`; d=7 is
prime and was run separately (`scripts/gp_blockcirculant_d7.py`,
`outputs/gp_blockcirculant_d7.json`): best value 6.0115 at p=0.5, no
improvement (d=7 block-circulant values 6.835, 6.694, 6.623, 6.335, 6.011,
6.669 at p=0.005, 0.02, 0.1, 0.3, 0.5, 0.9).

### 2.2 Global Monte-Carlo scan, general d=2,3 (non-PSD allowed)
`scripts/gp_global_scan.py`, `outputs/gp_global_scan.json`: 7000 d=2 samples
(i.i.d. complex Gaussian at scales 10^{-2.5}..10, sparse, {0,±1}, scale-decayed,
rank-1-ish, plus 3000 random `D N D^{-1}` block-diagonal similarity transforms
of the clique witness) and 1500 d=3 samples, each evaluated at 11 p-values.
- d=2 best min-over-p found: **3.512637** (top 3 all `≈ clique witness`:
p=.005→3.5126, .02→3.5508, .1→3.7616, .2→4.0428, .5→5.0195, .95→6.9457).
  No sample below the clique profile; similarity transforms approach it.
- d=3 best min-over-p: 6.8854 (generic random basin near identity; no low-rank
  sample found).  No candidate below 3.5 or θ.

### 2.3 PSD weighted fractional-clique-cover subclass, d=2
`scripts/gp_weighted_cliques.py`, `outputs/gp_weighted_cliques.json`.
Allowed cliques of `C7[K2]` that keep diagonal blocks `I_2`: singletons and
edges `{(v,a),(w,b)}` with `v~w` (one copy of each base vertex).  The polytope
`{w≥0: Σ_{C∋u}w_C=1}` gives PSD symmetric d=2 representations
`M(w)=Σ_C w_C 1_C1_C^T`.  SLSQP from 301 LP vertices + random feasible starts,
13 p-values:
best values equal the clique witness at every p (e.g. p=.005→3.512151,
.02→4.041878 vs clique 3.548858 [worse], .2→4.026795 vs 4.020444, .5→4.949747,
.95→6.761554).  No weighted-clique PSD representation beats the clique
witness, and none dips below 3.5.

### 2.4 Tracial-Haemers / literature check
The tracial Haemers bound (Gao–Gribling–Li, arXiv:2107.02567) is a von Neumann
algebraic generalization of fractional Haemers; for odd cycles it equals the
fractional clique-cover value `k+1/2` (=7/2 for C7), so it gives no improvement
on C7 and is incomparable-with-θ only on other graphs.  The recent Schatten-p
family `O_p(G)` of arXiv:2612.15316 is for the *entanglement-assisted* capacity
and the *Hermitian/trace-norm* setting; `G_p` here is the classical block
(fractional) analogue, and no C7 computation or `G_p≥H_f` theorem appears
there.  Prior repo record: all-field fractional Haemers `H_f(C7)=7/2`,
minrank C7=4, C7²≥12.

### 2.5 Differential evolution (global, wide box), d=2
`scripts/diffev_gp.py`, `outputs/diffev_gp.json`: scipy
`differential_evolution` over `[-4,4]^{112}` (112 real edge-block parameters),
`maxiter=45, popsize=5`, at p=0.05,0.2,0.5.  Best values found:
**7.3032, 8.1863, 10.4175**, far worse than the clique witness
(3.6234, 4.0204, 4.9497).  The sparse 0/1 witness basin is not found by naive
box-global search; no value below the witness or below 3.5 appears.

### 2.6 Seeded basin search with larger perturbations and similarity seeds
`scripts/gp_seeded_basin.py`, `outputs/gp_seeded_basin.json`:
analytic-gradient L-BFGS-B from the clique witness, its perturbations at scales
0.05,0.2,0.5,1.0,2.0, and random block-diagonal similarity transforms
`D N_q D^{-1}`, for d=2 (`N_2`) and d=4 (`N_2⊗I_2`), p=0.02,0.1,0.3,0.5.
Every run returned exactly the witness value: d=2/d=4:
p=.02→3.548858, .1→3.751207, .3→4.309005, .5→4.949747.  `improved=false`
for every seed.  (An earlier d=4 build in the script was missing the padded
edges and gave 5.27; corrected to `N_2⊗I_2`, reported here.)

### 2.7 PSD weighted fractional-clique-cover subclass, d=4
`scripts/gp_weighted_cliques_d4.py`, `outputs/gp_weighted_cliques_d4.json`:
28 singletons + 112 copy-distinct edge cliques of `C7[K4]` (140 weights,
28 exact-cover constraints, 120 LP vertices); SLSQP at p=0.005,0.02,0.1,0.2,0.5
from feasible vertices/mixtures.  Best values found: **4.0104, 4.0419, 4.2153,
4.4461, 5.2426**, all worse than the d=2 clique bound (3.5122, 3.5489, 3.7512,
4.0204, 4.9497).  No improvement below the clique witness was found.

---

## 3. Theorem attempt: is `G_p(G) ≥ H_f(G)` (or `≥ θ(C7)`)?

**Status: open; no proof, no counterexample.**  What is established:
- Pointwise `G_p(G) ≥ α(G)` and multiplicativity/normalization as above.
- For C7, using `G_p(C7)^m ≥ α(C7^m)` and the certified lower bound:
  `G_p(C7) ≥ 3.2588407547461085`.
- The naive route via nuclear norm/rank: for a d-representation `M`,
  `rank(M) ≥ H_f(G)d` and `tr M = nd`, but `Σσ_i^p` is *not* bounded below by
  rank (`σ_i<1` can reduce it), so `H_f ≤ rank/d` does not directly imply
  `G_p ≥ H_f`.  The fixed-d trace bound gives only `n^p d^{p-1}`; if the
  open/unrefuted bound `G_p≥n^p` held, C7 would gain the lower bound `7^p`
  (exceeding θ for p ≥ log_7 θ ≈ 0.616), but this is not proved.  With only
  currently proved bounds, `G_p(C7)≥max(3,√10,33^{1/3},3.25884)`, none reaching θ.
- *Failed interpolation attempt:* combining `rank(M)≥H_f d` and
  `||M||_F²≥nd` suggests a candidate lower bound
  `(1/d)Σσ_i^p ≥ H_f^{1-p/2}n^{p/2}` (which would give `≥H_f` for all p and
  close Target 2).  The needed singular-value inequality
  `Σσ_i^p ≥ r^{1-p/2}||M||_2^p` has the **wrong direction** for 0<p<2
  (power mean gives `≤`, not `≥`), and is false for concentrated spectra
  (e.g. rank-2 matrix with σ=(3,0.01) at p=.5).  A d-representation might
  still satisfy the bound via graph zero-pattern constraints, but we could
  neither prove it nor find a violating d-representation; recorded as a
  precise false-at-the-matrix-level conjecture, not used as a lower bound.
- **Key missing lemma (form A):** `G_p(G) ≥ H_f(G)` for all G,p — then
  `G_p(C7)≥7/2>θ`.  **Form B:** directly `G_p(C7) ≥ θ(C7)` for all p∈(0,1).
  **Form C (disproof):** an explicit d-representation with
  `Σσ_i(M)^p < d·θ(C7)`.
- Numerical evidence so far supports no dip below the clique profile
  `(7/2)2^p` in all searched structured/general families; the best rigorous
  upper bound remains `(7/2)2^p` and the best lower bound is `Θ(C7)_lo`.

---

## 4. Verdict so far (to be updated)

- No certifiable `G_p` value below θ(C7) found; no proof of `G_p≥H_f` found.
- Exact clique-partition certificate gives `G_p(C7) ≤ 3.5·2^p`; searches over
  block-circulant d=1..5,7, general d=2,3 (Monte Carlo + similarity orbit +
  differential evolution), PSD weighted clique covers d=2 all fail to beat it
  or to go below 3.5.
- The live window for `G_p(C7)` remains `[3.2588407547461085, 3.5·2^p]`.

---

## 5. Artifacts / reproduce
Run: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`
under this directory.

| script | output | purpose |
|---|---|---|
| `scripts/certify_clique_rep.py` | `outputs/clique_rep_certificate.json` | exact integer certificate of `N_q`, `G_p≤(q/2)2^p` |
| `scripts/gp_blockcirculant.py` | `outputs/gp_blockcirculant.json` | Z7-Fourier block ansatz d=1..5, p grid |
| `scripts/gp_blockcirculant_d7.py` | `outputs/gp_blockcirculant_d7.json` | d=7 Fourier ansatz |
| `scripts/gp_global_scan.py` | `outputs/gp_global_scan.json` | Monte Carlo d=2,3 + similarity orbit |
| `scripts/gp_weighted_cliques.py` | `outputs/gp_weighted_cliques.json` | PSD fractional clique cover d=2 |
| `scripts/gp_weighted_cliques_d4.py` | `outputs/gp_weighted_cliques_d4.json` | PSD fractional clique cover d=4 |
| `scripts/gp_seeded_basin.py` | `outputs/gp_seeded_basin.json` | seeded basin search d=2 and padded d=4 |
| `scripts/check_bc_grad.py` | — | analytic-gradient check |
| `scripts/diffev_gp.py` | `outputs/diffev_gp.json` | differential evolution global search d=2 (p selected) |
| `scripts/gp_lower_bounds.py` | `outputs/gp_lower_bounds.json` | collect rigorous lower/upper bounds for C7 |
| `scripts/validate_deliverables.py` | — | submission.json / artifact validation |

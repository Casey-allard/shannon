# PHASE5_RESULTS.md — Pod A Round 5: G_p(C7) for p < 0.6163

**Pod:** `pod_a_algebraic` (`c7-pod-a`); same 6 roster.
**Timeline / task:** tree-6be26c8968d658d3 · shared `task-75` (`solve-p5-a`).
**Scope:** `G_p(C7)` only, for `p < 0.6162986961` (Q_H not needed).
**Directories:** `runs/phase5/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/`.

## 0. Verdict

- **New rigorous lower bound closes p ≥ p\* = 0.12381820485186351:**
  ```
  G_p(C7) ≥ B(p) := 2^{p−1}(5 + 2^p) ≥ θ(C7)  for all p ≥ p*,
  p* = log₂( (√(25+8θ(C7)) − 5) / 2 ) = 0.12381820485186351…
  ```
  proved by partition pinching (arbitrary orthogonal projections, constant
  `k^{1−p}`), component additivity, exact `G_p(K2)=2^p`, exact
  `G_p(independent_m)=m`, block-identity `G_p(H)≥|V(H)|^p` (Phase 4), choosing
  the vertex partition `{0,2,4,5} | {1,3,6}`. This supersedes the Phase-4
  `p≥0.6162986961` closure (B(p)≥7^p for all p∈(0,1]).
- **Remaining open window: `0 < p < p* = 0.12381820485186351`.** No proof of
  `G_p(C7)≥θ(C7)` there; no certified `d`-representation with
  `Σσ_i^p/d < θ(C7)` found. Best proved lower for `p<p*`:
  `max(B(p), Θ_lo=3.2588407547461085)`; upper: `3.5·2^p` (exact N7 witness).
  At p→0: `limsup_{p→0+}G_p(C7) ≤ 7/2` (w3, from N7); `liminf≥7/2` is exactly
  the open `G_p≥H_f` statement. No counterexample to `G_p≥H_f`.
- **New open conjecture (w3):** for every d-representation M of C7,
  `∏_{i=1}^{⌈7d/2⌉} σ_i(M) ≥ 1`. If proved, AM–GM gives
  `Σσ_i^p ≥ ⌈7d/2⌉` for all p>0, hence `G_p(C7)≥7/2=H_f` for all p>0,
  `G_p(C7)>θ(C7)` for every p, `G_p≥H_f`, and `lim_{p→0}G_p=7/2` — closing
  the whole G_p question. Numerically supported (d=1,2,3 optimizations never
  below1; identity gives exactly1); not proved. Note the product of *all*
  nonzero singular values can be <1 (t=1.1 edge-block example 0.0441), so a
  proof must use the top-`⌈7d/2⌉` cutoff.
- **No `G_p(C7)` monotonicity/interpolation proof:** fixed-matrix `Σσ^p` is
  log-convex but nonmonotone (valid d=2 one-edge-block example); power-mean
  interpolation loses a `d^{p/q−1}` factor; concave-tangent variational
  formula gives upper bounds on `Σσ^p` for fixed tangents, not lower bounds.
- **Rank≥8 d=2 lower bound and `G_p≥H_f` remain open**; Phase-2 rank-7
  classification stands (rank-7 d=2 ⇒ value `(7/2)2^p`). Fresh small-p
  complex d=2 multistart global best = N7 exactly at p=.005,.05,.08,.12.
- **Path subgraph values:** w2 PROVES exact even paths `G_p(P_{2m})=m·2^p`
  (P2=2^p, P4=2·2^p, P6=3·2^p) by bipartition pinching + matching clique
  partition; P3∈[2,2^p+1], P5∈[3,2·2^p+1] (d=1 numerics match upper);
  `α(P_k^m)=ceil(k/2)^m` for k=3..6,m≤3 so tensor powers no improvement;
  even adding exact-looking path bases P3,P5 leaves threshold unchanged (w2),
  and plugging conjectured path values into DP gains zero on C7 (w1).
  w2 also shows the active partition `{0,2,4,5}|{1,3,6}` has both parts
  exact and `2^{1−p}` sharp, so no vertex-aligned refinement or alternative
  partition improves p*; weighted/unequal-rank/Fourier/mixed screens no gain
  (Fourier pinching only trivial `7^{2p−1}d^{p−1}`).

## 1. Proof of the new partition-pinching bound

### 1.1 Ingredients (all proved)

1. **Rotfel'd–Thompson subadditivity** (w4 Phase 4, classical): for
   `A,B∈M_m(C)` and concave `f` with `f(0)=0`,
   `Σ f(σ_i(A+B)) ≤ Σ f(σ_i(A))+Σ f(σ_i(B))`; with `f=x^p`, `0<p≤1`:
   `‖A+B‖_p^p ≤ ‖A‖_p^p+‖B‖_p^p`.
2. **Pinching for arbitrary orthogonal projections** (w4 Phase 5, proved;
   verified): let `P_1,…,P_k` be mutually orthogonal projections summing to
   `I` (unequal ranks allowed), `E(M)=Σ_i P_i M P_i`. Then
   `‖E(M)‖_p^p ≤ k^{1−p}‖M‖_p^p` for 0<p≤1. Proof: with
   `ω=e^{2πi/k}`, `Z=Σ_i ω^i P_i` is unitary and
   `E(M)=k^{-1}Σ_{t=0}^{k−1}Z^t M Z^{−t}`; each `Z^t M Z^{−t}` is unitarily
   similar to M (same singular values); subadditivity gives the bound.
   The constant `k^{1−p}` is sharp even for unequal ranks: ranks [1,2],
   p=.5 attain `2^{1−p}=√2` (w4,w2); the rank-sharpened candidate
   `(Σ m_i^p)/N^p` is FALSE. Numerical validation (w4,w5 corrected with
   zero-singular threshold): 0 violations.
3. **Component additivity:** if `G` is a disjoint union of components with no
   edges between, every d-representation M is block diagonal across
   components (cross blocks are non-edges =0) and
   `G_p(G)=Σ_components G_p(component)` exactly. (Infimum adds; padding
   `M→M⊗I_l` preserves normalized value; w4.)
4. **Exact small bases:** `G_p(independent_m)=m` (α=m lower; identity upper);
   `G_p(K2)=2^p` (block-identity `n=2` lower; `J₂⊗I_d` upper); block-identity
   `G_p(H)≥|V(H)|^p` for every induced H (Phase 4 w4 theorem).
5. **Partition DP:** for any vertex partition `S=S_1⊔…⊔S_k`, k≥2,
   `G_p(G[S]) ≥ k^{p−1}Σ_i G_p(G[S_i])`; recursively applied over all
   partitions of all 55 nonempty subsets of V(C7) (w4 implemented in
   80-digit Decimal; lead independently computed the same table).

### 1.2 Explicit closed-form bound

Partition `V(C7) = A ⊔ B` with `A={0,2,4,5}`, `B={1,3,6}`.
- `B` is independent (3 vertices) ⇒ `M_B=I_{3d}`, `‖M_B‖_p^p=3d`.
- Induced `C7[A]` has components `{0}`, `{2}`, `{4,5}` (an edge) ⇒
  `‖M_A‖_p^p = d + d + ‖M_{K2}‖_p^p ≥ d(2+2^p)`.
- 2-part pinching: `‖M‖_p^p ≥ 2^{p−1}(‖M_A‖_p^p+‖M_B‖_p^p)
  ≥ 2^{p−1}d(5+2^p)`.
Divide by d:
```
G_p(C7) ≥ B(p)=2^{p−1}(5+2^p)=(u²+5u)/2,  u=2^p.
```
`B(p)` is strictly increasing in p. `B(p)=θ(C7)` ⇔ `u²+5u−2θ=0` ⇔
`u*=(√(25+8θ)−5)/2 = 1.0896148003355726…` ⇒
`p* = log₂u* = 0.12381820485186351…`.
`B(p*) = θ` to machine precision; table:
| p | 0.02 | 0.05 | 0.10 | 0.12 | p* | 0.15 | 0.30 | 0.50 | 0.6163 | 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| B(p) | 3.048956 | 3.124049 | 3.253783 | 3.307333 | **3.317667** | 3.389496 | 3.835719 | 4.535534 | 5.007292 | 7 |
| ≥θ? | no | no | no | no | yes | yes | yes | yes | yes | yes |

The full DP over all partitions equals `B(p)` (no partition gives more), so
this explicit bound is the DP optimum. For `p<p*`, `max(B(p), Θ_lo)` is the
best proved lower (Θ_lo dominates for p≲0.1015); neither reaches θ.

## 2. Small-p structure, duals, and the top-k product conjecture (w3)

- `limsup_{p→0+}G_p(C7) ≤ 7/2` (N7); for every fixed M,
  `lim_{p→0+}Σσ_i^p=rank(M)≥(7/2)d`; uniformity in d is the open issue.
  `liminf≥7/2` ⇔ `G_p≥H_f` in the limit; proved lower limits only
  `max(B(0+)=3, Θ_lo=3.2588407547461085)`.
- **Variational dual direction:** for `0<p<1`,
  `x^p=min_{t>0}[p t^{p−1}x+(1−p)t^p]`; for each fixed `t_i` the bracket is
  an **upper** bound on `Σσ_i^p`, so inserting trace/rank/Frobenius yields
  upper bounds on G_p, not lower bounds. Same for `q=p/2` on `σ²`. No new
  lower closure.
- **Top-k product conjecture:** `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1` for every
  d-representation of C7. Evidence: d=1 (k=4) 60 random/scale min products
  1.0238/1.280/3.863 at p-scale .01/.1/.5; L-BFGS over 28 params min
  log-product 2.6e−14 at identity (product1). d=2 (k=7): 60 random min
  1.0827/2.515/97.33; 3-start optimization over112 params min product
  1.00000000000005 at identity (other local minima1.0012,1.0047). d=3
  (k=11): 60 random min1.207/7.104/10033. No product<1 found. If proved,
  `Σ_{i=1}^k σ_i^p ≥ k` by AM–GM (since product≥1) for all p>0 ⇒
  `G_p(C7)≥k/d→7/2`; at d fixed k/d≥ceil(7d/2)/d≥3.5 ⇒ `G_p≥3.5>θ` all p,
  `G_p≥H_f`, `lim G_p=7/2`. This single conjecture would close the entire
  G_p lower-bound program.
- Monotonicity of G_p(C7) not proved; fixed-matrix `S_M(p)=Σσ_i^p` is
  log-convex (log-sum-exp) but nonmonotone: valid d=2 one-edge-block t=1.1
  representation has σ=(2.1,2.1,0.1,0.1,1×10), S_M(p)/2=6.97 at p=.02 vs
  6.765 at p=.5. Log-convex chord gives upper bounds between endpoints, not
  lower. Power-mean interpolation loses `d^{p/q−1}`.

## 3. Search / rank-strata evidence (w1, w5)

- **Rank≥8 d=2:** no proof of `Σσ^p/2≥θ` or `≥(7/2)2^p`, no counterexample.
  Fresh general complex d=2 multistart L-BFGS (12 starts incl N7/perturbed/
  random sparse): global best = N7 exactly at p=.005 3.51215112, .05
  3.62342723, .08 3.69956314, .12 3.80357202; medians ≈6.5. Phase-2 rank8
  best 4.01072 (spectrum 2^6,1^2,0^6 →3·2^p+1 >3.5·2^p for p<1); rank10/12/14
  5.0074/6.0045/6.9877 all >N7.
- **No rational/integer sub-θ d=2/d=3 representation at small p** found;
  best remains N7=`(7/2)2^p` (>3.5>θ). D3 structured values 6.8790/6.5185/
  6.0048 at p=.02/.1/.5.
- **Small-p search w5:** no sub-θ candidate; pinching/subadditivity numerical
  checks pass with zero-singular threshold (an initial untruncated test
  produced false pinching violations from `(6.6e−16)^p` contributions;
  corrected, all_valid=true — also a caution for any numeric G_p computation
  with rank-deficient matrices).
- **DP with conjectured exact path values:** zero gain on C7 (w1); path
  bases not binding.

## 4. Status

Proved: `G_p(C7) ≥ max(B(p), Θ_lo)`; hence `G_p(C7)≥θ(C7)` for all
`p≥p*=0.12381820485186351`. Open: `0<p<p*` (prove `≥θ` or find certified
sub-θ representation); `G_p≥H_f`; rank≥8 d=2 lower bound; top-k product
conjecture. No strict Θ(C7) bound / no finite-level Θ claim.

## 5. Artifacts

Root: `PHASE5_RESULTS.md`, `PHASE5_BLOCKER.md`, `PHASE5_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`.
Lead: `scripts/gp_pinching_dp2.py` → `outputs/gp_pinching_dp2.json`;
`scripts/gp_partition_bound_closed.py` → `outputs/gp_partition_bound_closed.json`.
Members: `agents/{c7-a-w1..w5}/` (README/submission/scripts/outputs).

# c7-a-w4 — Phase 4: proof of the block-identity Schatten lemma; Q_H probe

**Agent:** `c7-a-w4` (Pod A, direct worker), task-67.
**Date:** 2026-12-21 (Phase 4). **Write scope:** this directory only.
**Target:** continue `G_p` lower bounds: block-identity Schatten lemma
`Σσ_i(M)^p ≥ d n^p`, `G_p(C7)` lower bounds, and (if time) `G_p(Q_H)`.

**Main result: the block-identity Schatten lemma is PROVED (Theorem 4.1–4.4).**
Consequently `G_p(G) ≥ n^p` for every graph on n vertices and `0<p≤1`; for C7
`G_p(C7) ≥ 7^p`, which **proves `G_p(C7) ≥ θ(C7)` for all
`p ≥ log_7 θ = 0.6162986961`**.  For `p < 0.6162986961` the window remains
`[3.2588407547461085, 3.5·2^p]` (the upper bound is the exact clique witness).
No sub-θ `G_p(C7)` value was found, so still **no strict Θ(C7) upper bound
below ϑ(C7)=3.3176672073940954** and no finite-level Θ claim.

---

## 1. The block-identity Schatten lemma (proved)

### Theorem 4.1 (Rotfel'd–Thompson singular-value subadditivity)
For `A,B ∈ M_m(C)`, let `σ(A),σ(B),σ(A+B)` be the nonincreasing singular
values, and let `f:[0,∞)→[0,∞)` be concave with `f(0)=0`.  Then
```
Σ_i f(σ_i(A+B)) ≤ Σ_i f(σ_i(A)) + Σ_i f(σ_i(B)).
```
This is Rotfel'd's inequality for singular values of sums of not-necessarily
Hermitian matrices (S. Yu. Rotfel'd 1969; R. C. Thompson, *Convex and concave
functions of singular values of matrix sums*, Pacific J. Math. 66 (1976),
285–290, eq. (1)).  Taking `f(x)=x^p`, `0<p≤1`, gives the subadditivity
```
||A+B||_p^p ≤ ||A||_p^p + ||B||_p^p.
```
Numerical sanity check (`scripts/subadditivity_test.py` →
`outputs/subadditivity_test.txt`): 30 000 random complex/real, aligned,
anti-aligned, rank-one, diagonal and ±1 matrix pairs for each
p∈{0.1,0.3,0.5,0.7,0.9,1.0}; **0 violations**, max ratio
`Σσ(A+B)^p/(Σσ(A)^p+Σσ(B)^p)` ≤ 1.000000 in every run.

### Theorem 4.2 (pinching inequality for Schatten p-th powers)
Let `P_1,…,P_n` be mutually orthogonal projections on `C^{nd}` with
`Σ_i P_i=I` and `rank P_i=d`.  Let `E(M)=Σ_i P_i M P_i` be the block-diagonal
pinching.  For every `M∈M_{nd}(C)` and `0<p≤1`,
```
||E(M)||_p^p ≤ n^{1-p} ||M||_p^p.
```
**Proof.** Let `ω=e^{2πi/n}` and `Z=Σ_i ω^i P_i` (a unitary, since
`Z^*Z=Σ_i P_i=I`).  For `k∈Z_n`, `Z^k M Z^{-k}` is unitarily similar to `M`,
so has the same singular values.  Its `(i,j)` block is
`(Z^k M Z^{-k})_{ij}=ω^{k(i-j)}M_{ij}`.  Averaging over k kills all
off-diagonal blocks:
`(1/n)Σ_{k=0}^{n-1} Z^k M Z^{-k} = E(M)`.
By Theorem 4.1 iterated (or induction on n),
`||Σ_k X_k||_p^p ≤ Σ_k ||X_k||_p^p` for `X_k=Z^kMZ^{-k}`.  Therefore
```
||E(M)||_p^p = n^{-p} ||Σ_k X_k||_p^p ≤ n^{-p} Σ_k ||X_k||_p^p
             = n^{1-p} ||M||_p^p.   ∎
```
Numerical sanity check (`scripts/pinching_test.py` →
`outputs/pinching_test.txt`): 4000 random/structured matrices for
`(n,d)∈{(2,1),(2,2),(3,1),(3,2),(2,3),(4,1)}` and p∈{0.1,0.5,0.9}; for the
subclass with diagonal blocks `I_d` we record `||E||_p^p/||M||_p^p = nd/||M||_p^p`;
**0 violations** of `≤ n^{1-p}` (general matrices also satisfy it; equality
`n^{1-p}` is approached by `J_n`-type matrices).

### Corollary 4.3 (block-identity Schatten lemma — proved)
Let `M∈C^{nd×nd}` have every `d×d` diagonal block equal to `I_d`.  Then its
block-diagonal pinching is `E(M)=I_{nd}`, so `||E(M)||_p^p=nd`.  Theorem 4.2
gives
```
nd = ||E(M)||_p^p ≤ n^{1-p}||M||_p^p
  ⇒  ||M||_p^p ≥ nd / n^{1-p} = d n^p.       ∎
```
This resolves the open lemma from Phases 2–3 for all n,d and all `0<p≤1`
(Phase 2 numerical evidence had found no violation; it is now a theorem).

### Corollary 4.4 (new lower bound for `G_p`)
Every `d`-representation `M` of a graph G on n vertices has diagonal blocks
`I_d`.  By Corollary 4.3, `||M||_p^p ≥ d n^p`, so
```
G_p(G) = inf_M ||M||_p^p / d ≥ n^p            for all 0<p≤1.
```
For C7 (`n=7`):
```
G_p(C7) ≥ 7^p              (0<p≤1).
```
Combining with the exact clique upper bound `G_p(C7) ≤ 3.5·2^p` (and the
certified power lower bound `G_p(C7) ≥ 3.2588407547461085`):
```
3.2588407547461085 ≤ G_p(C7),   7^p ≤ G_p(C7) ≤ 3.5·2^p.
```
Since `7^p` is increasing, for
```
p ≥ log_7(θ(C7)) = 0.6162986961...
```
we get **`G_p(C7) ≥ θ(C7)`**.  Thus a hypothetical `G_p(C7)<θ(C7)` strict
upper-bound certificate can only exist for `p < 0.6162986961`; the range
`p∈[0.6162986961,1]` is rigorous-closed above θ (the clique upper bound
`3.5·2^p` remains >θ there, so this is not an upper bound below θ, it says
the G_p relaxation itself cannot beat θ in that range).  Table
(`scripts/phase4_bounds.py` → `outputs/phase4_bounds.json`):
| p | 0.30 | 0.50 | 0.60 | 0.61630 | 0.70 | 0.90 | 1.00 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `7^p` | 1.792 | 2.646 | 3.214 | 3.318 | 3.905 | 5.762 | 7.000 |
| upper `3.5·2^p` | 4.309 | 4.950 | 5.305 | 5.365 | 5.686 | 6.531 | 7.000 |
| `G_p(C7) ≥ θ`? | no | no | no | **yes** | yes | yes | yes |
At p=1 Theorem 4.4 gives `G_p(C7)≥7`, matching the exact `G_1(C7)=7` and the
clique upper bound `3.5·2=7` (sharp endpoint).

### Remaining lower-bound gaps
- `G_p(C7) ≥ θ(C7)` for `0<p<0.6162986961` remains **open** (proved lower is
  `max(7^p,3.2588407547461085)`).
- `G_p ≥ H_f` (`H_f(C7)=7/2`) remains **open**: Theorem 4.4 gives only `7^p`,
  which for p→0 tends to 1, not 7/2.  No counterexample was found.
- Rank≥8 d=2 lower bound `Σσ^p/2 ≥ θ`: **not proved**.  Phase 2's rank-7
  classification (`rank-7 d=2 representations are block-diagonal similar to
  N_7`, value exactly `3.5·2^p`) says any sub-θ counterexample needs rank≥8 at
  d=2 or d≥3, but the spectral relaxation with rank≥8/necessary constraints
  still allows values <θ for small p (`outputs` of Phase 2); no new analytic
  rank≥8 bound was obtained.  The new Theorem 4.4 does rule out strict
  improvement for `p≥0.6163` at any d.

---

## 2. `G_p(Q_H)` probe (partial, no refutation)

`Q_H` is the 49-vertex quotient `Cay(Z7², S0((1,2,3))\\{0})` (26-regular;
`|S0|=27`, `theta(Q_H)=5.216754752740535`), reconstructed via
`runs/phase2/pod_l_lower/members/c7-l-w1/scripts/qh_common.py`.
We tried block-circulant (`Z7²`-Fourier) `d`-representations `d=1,2`:
`M_{(u,a),(v,b)}=B_{v-u}[a,b]`, `B_0=I_d`, `B_s=0` for non-neighbours,
`B_s` free on the 26 connection shifts; equivalently 49 symbols
`S_χ=I_d+Σ_s χ(s)B_s`, objective `(1/d)Σ_χΣ_jσ_j(S_χ)^p`.
Verification: analytic gradient checked (`scripts/check_fast_grad.py`, max error
~1.8e-8).
- A max clique containing 0 was found: size 8,
  `{(0,0),(0,1),(4,4),(4,5),(5,4),(5,5),(6,0),(6,1)}`.  The clique-indicator
  Fourier seed `f=1` on the 7 nonzero clique shifts gives `G_p(Q_H)≤
  49.302575` at p=.02 and `49.799705` at p=.05 (d=1; same for the diagonal
  d=2 embedding).
- L-BFGS-B from this and random seeds (partial run; stopped before finishing
  the full p grid) reached at p=.02: d=1 best **47.276807**, d=2 best
  **47.379891**.  All values are far above `theta(Q_H)=5.21675475`; **no
  value below theta(Q_H) was found, so theta-tightness of Q_H is not
  refuted**.  The block-circulant Fourier ansatz is a poor basin for Q_H
  (values near the trivial 49); a more general / symmetry-reduced
  non-circulant search would be needed.  Raw values: `outputs/qh_gp_partial.json`.

---

## 3. Verdict

- **Proved:** block-identity Schatten lemma `Σσ_i(M)^p ≥ d n^p` for all
  `M∈C^{nd×nd}` with `d×d` diagonal blocks `I_d`, all n,d≥1, all `0<p≤1`
  (via Rotfel'd–Thompson subadditivity + phase-averaging pinching).
- **Consequence:** `G_p(G)≥n^p` for every graph G on n vertices; for C7
  `G_p(C7)≥7^p`, hence **`G_p(C7)≥θ(C7)` for p≥log_7θ=0.6162986961**, closing
  that p-range to any strict `G_p<θ` possibility.  Still no strict Θ(C7)
  improvement below θ and no `G_p` value below θ; for p<p* window remains
  `[3.2588407547461085, 3.5·2^p]`.
- **Open:** `G_p(C7)<θ` construction for p<p* (would need rank≥8 d=2 or d≥3),
  `G_p(C7)≥θ` for p<p*, `G_p≥H_f`, rank≥8 d=2 lower bound.
- **Q_H:** partial block-circulant d=1,2 probe gives G_p upper values ~47–49,
  far above theta(Q_H)=5.2168; no refutation.

## 4. Artifacts / reproduce
Run under this directory with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

| script | output | purpose |
|---|---|---|
| `scripts/subadditivity_test.py` | `outputs/subadditivity_test.txt` | Rotfel'd–Thompson subadditivity numerical sanity (0 violations) |
| `scripts/pinching_test.py` | `outputs/pinching_test.txt` | pinching inequality `||E(M)||_p^p≤n^{1-p}||M||_p^p` numerical sanity |
| `scripts/phase4_bounds.py` | `outputs/phase4_bounds.json` | proved `G_p(C7)≥7^p` and p≥log_7θ closure table |
| `scripts/qh_gp_fast.py` | `outputs/qh_gp_partial.json` (partial) | Q_H block-circulant d=1,2 G_p probe |
| `scripts/qh_gp_blockcirculant.py` | — | initial slower Q_H version (stopped; superseded by fast) |
| `scripts/check_fast_grad.py`, `scripts/check_qh_grad.py` | — | gradient checks |
| `scripts/validate_deliverables.py` | — | submission/artifact validation |

# W09 — Obstruction / negative-certificate theory for restricted subclasses on C7⊠²

Agent: `lq-p4l-w09` (Lower half, Pod 4). Tree `tree-cf3b9aaf4be9b9c1`, task `lq-pod4`.
All writes are confined to this directory. All Python runs used
`CUDA_VISIBLE_DEVICES=""` and `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Bottom line

- **Proved (written proof + runnable exact checks / rational certificate):**
  1. **r = 1 no-go:** any rank-1 ensemble has `m <= α(C7⊠²) = 10`. Hence no m=11 code at Schmidt rank 1.
  2. **Rank-tight vertex theorem (general PSD β, arbitrary r):** if every vertex `u` is rank-tight
     (`Σ_i rank β_i^u = r = rank ρ`), then the connected confusability graph forces the message ranges
     to be constant across vertices and `range(ρ)` to lie in every message range; for `m ≥ 2` this is
     impossible. Hence every `m ≥ 2` ensemble has a **slack vertex** with `Σ_i rank β_i^u ≤ r-1`.
  3. **Full-rank-effect bound:** if some single `β_i^u` has `rank = r` (full support), then all other
     messages live on the induced subgraph `U = V \ N[u]` (40 vertices) and `m-1 <= ⌊θ(G[U])⌋`, where
     `θ(G[U]) <= 39/4 = 9.75 < 10` is certified by an **exact rational positive-definite dual matrix**
     (strictly positive rational LDL pivots; `outputs/theta_GU_certificate.json`). Hence `m <= 10`.
  4. **Corollaries (lead's R2 and R3 verified as special cases, in fact without needing uniform ρ):**
     - R2: `r = m = 11`, one vector per site, full support ⇒ every vertex tight ⇒ impossible.
     - R3: `r = 10`, one vector per site, exactly 10 present messages at every vertex ⇒ every vertex
       tight ⇒ impossible (presence would be constant, and then 11 nonzero pairwise-orthogonal lines
       in C^10 or a globally zero message give a contradiction).
     - For `r = 2`, any hypothetical m=11 general-PSD ensemble has **all effects rank ≤ 1**, i.e. it is
       automatically a one-vector-per-site (rank-one β) ensemble.
  5. **Strict restriction of the single-vector-per-site ansatz:** true. Rank-one *decomposition* is WLOG
     only with **multiple** vectors per site. Counterexample to the single-vector ansatz at fixed `r`:
     `G = K_1`, `r = 2`, `ρ = I_2` admits the general-PSD ensemble `β = ρ` (rank 2) but no
     one-vector-per-site ensemble with full-rank `ρ` (a single rank-one vector cannot sum to `I_2`).
  6. **2-vertex orthogonal-frame subclass at r=2:** if every message uses exactly two unit orthogonal
     rank-one vectors (frame = I₂), then the line-pair classification gives an independent set of size
     `m` in C7⊠², so `m <= 10`. (proof in §5)
- **Numerical only (not a certificate):** low-rank Stiefel/Adam searches for m=11 find no zero
  (`Fo=0`); best Fo by rank: r=2 **0.750017**, r=3 **0.444480**, r=4 **0.312527** (complex);
  real symmetric r=2 0.750102, r=3 0.450139. All are local minima of a nonconvex objective.
  No certified global lower bound on Fo for r=2 was obtained.
- **Open:** no proof of `m <= 10` for r=2 rank-one-per-site with arbitrary frames; no proof of m=11
  either. `10 <= α*(C7⊠²) <= 11` remains open.

## 1. Exact graph facts (`scripts/obstruction_theory.py`, `outputs/obstruction_theory.json`)

- C7⊠C7: 49 vertices, 196 edges, degree 8, closed-neighbourhood 9, **49** cyclic 2×2 cliques, each
  vertex in 4 cliques.
- Exact bitmask branch-and-bound (integer): **α(C7⊠²)=10** (102,289 nodes), witness
  `[(0,0),(0,3),(1,5),(2,0),(3,2),(3,4),(4,6),(5,1),(5,3),(6,5)]` up to the stored sorted list.
- `U = V \ N[(0,0)]` has 40 vertices; **α(G[U])=9** (18,223 nodes); explicit witness
  `[(0,3),(1,5),(2,0),(3,2),(3,4),(4,6),(5,1),(5,3),(6,5)]`.
- `θ(G[U])`: CLARABEL dual optimum **9.747682400442994**; the rounded rational dual
  (`y = 39/4`, `λ` denominator `10^4`) gives an exact rational matrix `P = yI - J - Σ λ_e(E_ij+E_ji)`
  whose symmetric rational elimination has all pivots strictly positive (min pivot
  `0.009539020896…`, float min eigenvalue `0.002317542142…`). Therefore `θ(G[U]) ≤ 39/4 < 10`
  is a rigorous computer-assisted bound. (Certificate: `outputs/theta_GU_certificate.json`.)

## 2. Rank-tight vertex theorem (new, general PSD β, arbitrary r)

Let `r = rank ρ` (restrict to `supp ρ ≅ C^r`), `d_i^u = rank β_i^u`, and
`V_i^u = range(β_i^u) ⊆ C^r`. Facts: `V_i^u ⊥ V_j^v` whenever `i≠j` and `u≃v`;
`Σ_u β_i^u = ρ` implies `Σ_u d_i^u ≥ r` (the ranges span `C^r`); at every vertex
`Σ_i d_i^u ≤ r`; `β_i^u ≤ ρ`.

**Theorem.** If `Σ_i d_i^u = r` at every vertex `u` of the connected graph `C7⊠²`, then `m = 1`.

*Proof.* Fix an edge `u≃v` and a message `j`. `V_j^v` is orthogonal to `V_i^u` for all `i≠j`.
Since `u` is tight, `Σ_{i≠j} d_i^u = r - d_j^u`, so `(⊕_{i≠j}V_i^u)^⊥` has dimension `d_j^u` and
contains `V_j^u` (which has the same dimension). Hence `V_j^v ⊆ V_j^u`; applying the same at `v`
gives equality. Connectivity makes `V_j^u =: V_j` independent of `u`, and then
`range(ρ) = range(Σ_u β_j^u) ⊆ V_j` for every message `j`. Since `rank ρ = r`, every message
present has `dim V_j ≥ r`, hence `dim V_j = r`; the ranges `V_j` are pairwise orthogonal at each
vertex, so at most one message is nonzero, and all others have `Σ_u β_j^u = 0 ≠ ρ`. ∎

Consequences: any `m ≥ 2` ensemble must have a **slack vertex** `Σ_i d_i^u ≤ r-1`.
With `ρ` not normalised, the same applies on its support. This unifies R2/R3:
- R2 (`r=m=11`, one vector per site, all nonzero): `d_i^u=1`, sum 11 = r at every vertex ⇒ tight ⇒ impossible.
- R3 (`r=10`, exactly 10 present messages each vertex): sum 10 = r everywhere ⇒ tight ⇒ impossible.
  (Also presence `d_j^u∈{0,1}` would be constant along the connected graph.)

## 3. Full-rank-effect no-go (rank/partial-trace/induced-subgraph argument)

Suppose `rank β_i^u = r` for some `i,u`. For every `v∈N[u]` and `j≠i`, `β_j^v β_i^u=0`, so
`range β_j^v ⊆ range(β_i^u)^⊥ = 0`: all other messages vanish on the closed neighbourhood `N[u]`.
Restricted to `U = V\N[u]` (`|U|=40`), the other `m-1` messages satisfy the same conditions on the
induced confusability graph `G[U]` with the same `ρ`. By Beigi's bound `α*(G[U]) ≤ θ(G[U])`,
and `θ(G[U]) ≤ 39/4 < 10` from §1, so `m-1 ≤ 9`, i.e. **`m ≤ 10`**. ∎

Corollary: in any hypothetical m=11 ensemble with `r=2` (and `ρ` of rank 2), every effect has rank ≤1,
so general PSD β reduces exactly to the rank-one-per-site (one vector per site) search. If
`rank ρ=1` then §4's r=1 bound applies directly.

## 4. r = 1 no-go

If `r=1`, every `β_i^u = p_i^u ≥ 0` is scalar, `Σ_u p_i^u = ρ > 0`, and
`p_i^u p_j^v = 0` for `i≠j`, `u≃v`. Pick `u_i` with `p_i^{u_i}>0`. For `i≠j`, if `u_i≃u_j` then
`p_i^{u_i}p_j^{u_j}=0`, contradiction. Hence `{u_i}` is an independent set of C7⊠², so
`m ≤ α(C7⊠²)=10`. ∎

## 5. Restricted subclass: r=2, two orthogonal unit vectors per message

This is a natural minimal-frame subclass of the one-vector-per-site ansatz at r=2: each message has
exactly two nonzero rank-one effects `|L⟩⟨L|` and `|L^⊥⟩⟨L^⊥|` summing to `I_2` (so `ρ=I_2`).
Fix a message's unordered pair `{L,L^⊥}` of orthogonal lines in C². For two messages with pairs
`{L,L^⊥}` and `{M,M^⊥}`: if the pairs are different, **no** line of one is orthogonal to any line of
the other; if they are equal, the only orthogonalities are opposite labels. Consequences:
- between different line-pair classes, every pair of support vertices must be non-confusable;
- inside a class, same-label supports of different messages are cross-non-confusable, and each message
  has both labels nonempty (to span C²).
Choosing one `L`-label vertex from each message therefore gives `m` pairwise non-confusable vertices,
an independent set of C7⊠², so `m ≤ α = 10`. ∎
(Verified numerically: the line-pair orthogonality fact on 200 random pairs; see output
`restricted_subclass_line_fact_ok`.)

## 6. Rank-one-per-site vs general PSD β — exact clarification

- **What is WLOG:** decomposing each PSD `β_i^u` into rank-one summands
  `β_i^u = Σ_k w_{i,u,k} w_{i,u,k}^*` keeps feasibility (ranges stay inside `range β_i^u`, sums and
  cross-orthogonality preserved). This yields potentially **`d_i^u = rank β_i^u` vectors per site**.
- **What is NOT WLOG:** requiring **one** vector per site (`d_i^u ∈ {0,1}`) is a strict restriction.
  Counterexample (fixed `r`, full-rank `ρ`): `G=K_1`, `r=2`, `ρ=I_2`. General PSD: `m=1` message with
  `β_1^u=ρ` (rank 2) is feasible. One-vector-per-site: only one site, so the frame is a single
  rank-one matrix `w w^*` and cannot equal `I_2`. (With rank-1 `ρ` the ansatz succeeds, so the
  separation is at fixed full Schmidt rank.) The same mechanism lives on any graph where a message is
  forced to saturate its support at a single vertex (e.g. an isolated component vertex with full-rank
  effect): general PSD can place a rank-r effect, single-vector-per-site cannot.
- A separation that survives **allowing arbitrary r** would require a graph/code with `α*(G) > α(G)`
  and no rank-one-per-site realization; we did not find one. Note: for `rank ρ=1` (or scalar ρ) the
  ansatz reduces to the commuting/r=1 strategies, hence `m ≤ α(G)`. So any any-r separation must be
  a genuine entanglement advantage, and is open.

## 7. Rank budget / clique defect identities (used, verified on m=10 calibration codes)

With `Tr ρ = 1` and `B_i(Q)=Σ_{u∈Q}β_i^u` for the 49 cyclic 2×2 cliques `Q`:
`d(Q)=Tr(ρ-Σ_i B_i(Q)) ≥ 0` (trace argument: `Σ_i Tr B_i(Q) ≤ Tr(ρ Σ_i P_i(Q)) ≤ Tr ρ`, with
orthogonal range projectors `P_i(Q)`) and `Σ_Q d(Q) = 49 - 4m`. For `m=11` the total defect is **5**
(independent of `r`); `m=10` classical calibration gives total 9.
Rank budget at every vertex: `Σ_i d_i^u ≤ r`; per message `Σ_u d_i^u ≥ r`; summing gives only the
trivial `m ≤ 49`. The rank-tight theorem upgrades this to: at least one vertex must be slack.
On explicit full-rank m=10 classical frames for r=2..6 the script verifies `Fo=0`, frame residual 0,
the clique defect sum `= 9 Tr ρ`, and rank-budget saturation counts.

## 8. Landscape numerics (negative evidence ledger)

`outputs/negative_evidence_ledger.json` lists every seed/outcome. Method: complex and real Stiefel
Adam (`lowrank_search.py`), rank-one-per-site frame ansatz `W_i=Q_i diag(λ)`, objective
`Fo = 2 Σ_{i<j} ||M∘(W_i W_j^*)||_F²`. Warm starts use a feasible m=10 classical frame plus a random
11th frame. Deterministic seeds as in ledger.

| r | complex random min Fo | complex warm min Fo | real random min Fo | real warm min Fo |
|--:|--:|--:|--:|--:|
| 2 | 0.987605 | **0.750017** | 1.115391 | 0.750102 |
| 3 | 0.676045 | **0.444480** | 0.721027 | 0.450139 |
| 4 | 0.497303 | **0.312527** | — | — |

All minima are bounded away from 0. **These are nonconvex local minima only**; they do not exclude
m=11 at any r and no certified global lower bound on Fo was obtained. (For r=2 the full-rank-effect
lemma reduces general-PSD m=11 to this ansatz, so the r=2 numerics do cover all general-PSD effects
up to the rank ≤1 reduction; still only numerical.)

## 9. Files / reproduction

Scripts (run from this directory):
```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/obstruction_theory.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/lowrank_search.py --r 2 --seeds 12 --steps 2500 --warm --out outputs/search_r2_complex.json
# likewise --r 3 / --r 4 and --real (see outputs/*.log and negative_evidence_ledger.json)
```
Outputs: `outputs/obstruction_theory.json`, `outputs/theta_GU_certificate.json`,
`outputs/negative_evidence_ledger.json`, `outputs/search_r{2,3,4}_complex.json`,
`outputs/search_r23_real.json` (+ `.log` files).

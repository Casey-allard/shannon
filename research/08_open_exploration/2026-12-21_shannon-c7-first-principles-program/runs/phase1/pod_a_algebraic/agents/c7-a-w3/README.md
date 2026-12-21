# c7-a-w3 Phase 1 — Θ_box power-law obstruction / lower-bound side

**Worker:** `c7-a-w3` (Pod A, algebraic), parent `c7-pod-a`, tree-6be26c8968d658d3, task-54.
**Write scope:** `runs/phase1/pod_a_algebraic/agents/c7-a-w3/`.

**Verdict (one paragraph).** No rigorous lower bound on `r_+(C7^n)` beyond `α(C7^n)−1 = 2,9,32,107`
was obtained, and the rank-constrained SDP for `C7^4` at ranks 107..120 was **not** solved
(recorded below as an open computation, not a certificate). The block-simplex / clique-cover lift
does **not** reach the Θ_box power-law target `r_+(C7^4) ≤ 11²−1 = 120`: the best certified
integral-cover lift gives `r_+(C7^4) ≤ 153` (`Φ_box ≤ 154`), and **even the ideal fractional-cover
version has minimum 127.625 > 120 at n=4**. Asymptotically the lift cannot beat `θ(C7)=3.317667`:
clique-cover rate is ≥ `(7/2)` (fractional clique cover `= (7/2)^k`), and the lift bound is a
weighted geometric mean of clique-cover and strict-rank rates, so it cannot lower the liminf
below the better ingredient; `Θ_box` and the power-law target remain OPEN.

---

## 1. Object and exact definitions

For a finite graph `G` on `N` vertices:
`r_+(G) = min { rank X : X ⪰ 0, X_uu > 0 (all u), X_uv < 0 (all non-edges uv) }`
(PSD sign-rank with strict negative non-edges; equal to the minimum dimension of a strict vector
coloring of `\overline G`).
`Φ_box(G) = 1 + r_+(G)`, `Θ_box(G) = liminf_n Φ_box(G^{⊠n})^{1/n}`.
Known/proved: `α(G) ≤ 1 + r_+(G)`, so `Θ_box(G) ≥ Θ(G)` and `r_+(C7^n) ≥ α(C7^n)−1`.

### 1.1 Clique-cover / block-simplex lift (Stage-18 Thm G4B.1, restated and re-verified)

Let `H` have a partition into `m` cliques `Q_1,…,Q_m` and let `G` have a strict vector coloring
`w: V(G)→S^{s−1}` with `⟨w_u,w_v⟩ < 0` on non-edges (`s = r_+(G)`; take `s=0` if `G` is a
clique). With `ε = −max_{uv∉E(G)}⟨w_u,w_v⟩ > 0`, a regular `(m−1)`-simplex `S_1,…,S_m` in
`R^{m−1}` (`S_a·S_b = −1/(m−1)`), and `0<β²<ε/(1+ε)`, set
`U(u,q) = (√(1−β²) w_u in block q, β S_q)`.
Then for non-edges of `G⊠H`: same clique block gives `−(1−β²)ε + β² < 0`; different blocks give
`−β²/(m−1) < 0`. Hence

  **r_+(G⊠H) ≤ m·(s+1) − 1.**   (equivalently the lead's `m*s + (m−1)`)

For `G=C7^k`, `H=C7^j`: `r_+(C7^{k+j}) ≤ m_k·(r_+(C7^j)+1) − 1`, where `m_k` is the clique
cover number of `C7^k` (covering by cliques of size ≤ `2^k`, i.e. translates of `{0,1}^k`).

---

## 2. Certified numbers (outputs/lift_and_cover_bounds.json, run log)

Run `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/lift_and_cover_bounds.py`.

### 2.1 Clique covers `m_k` of `C7^k`

| k | fractional LP `χ̄_f(C7^k)` | slice lower bound | certified upper | status |
|---:|---:|---:|---:|---|
| 1 | 3.5 | 4 | **4** (MILP optimal) | exact `m_1=4` |
| 2 | 12.25 | 14 | **14** (MILP optimal) | exact `m_2=14` |
| 3 | 42.875 | 49 | **56** (explicit product cover `14×4`, verified; MILP time-limited 120 s incumbent also 56) | `49 ≤ m_3 ≤ 56`, not decided |

The slice lower bound is the Stage-18 argument: each of 7 slices of `C7^k` needs at least
`m_{k−1}` cliques and a clique meets at most 2 slices, so `m_k ≥ ceil(7 m_{k−1}/2)`.

### 2.2 Explicit strict-rank witnesses re-verified

* **C7² rank-10 witness** (prior read-only `signrank_c7sq_r10_V.npy`, 49×10): rank 10,
  diag deviation `4.4e−16`, all 637 non-edge dots negative (`max = −0.0074816`), so
  `r_+(C7²) ≤ 10`.
* **C7³ rank-41 witness**, reconstructed here from a MILP 14-clique cover of C7² × heptagon
  vectors in R² × 13-simplex: dimension/rank **41**, 54,194 non-edges, max non-edge dot
  `−0.01317255 < 0`, integer ×10000 certificate max `< 0` (verified). So `r_+(C7³) ≤ 41`.

### 2.3 Lift upper bounds (certified integral covers, `m_3≤56`)

| n | `r_+(C7^n)` upper | `Φ_box` upper | root `Φ_box^{1/n}` | `< θ`? |
|---:|---:|---:|---:|---|
| 1 | 2 | 3 | 3.000000 | yes (finite) |
| 2 | 10 | 11 | 3.3166247904 | yes (finite only, `√11<θ`) |
| 3 | 41 | 42 | 3.476027 | no |
| 4 | **153** (split 2+2: `14·11−1`) | 154 | 3.522737 | no |
| 5 | 587 (split 2+3: `14·42−1`) | 588 | 3.579938 | no |
| 6 | 2155 (split 2+4: `14·154−1`) | 2156 | 3.594249 | no |

At `n=4` the other splits give `(3,1): m_3·3−1 = 167` with `m_3≤56` (would be 146 at the
unproved hopeful value `m_3=49`), and `(1,3): 4·42−1 = 167`. So the best certified lift value is
**153**, well above the power-law target `r_+ ≤ 120`.

### 2.4 Fractional/overlap idealization: why even fractional covers cannot reach 120

If one replaces integral covers by the fractional clique-cover lower bound `(7/2)^k` (the most
favorable possible "fractional/overlap clique cover" idealization), the lift value at n=4 is
`(7/2)^k·(s_j+1) − 1`:

| split `(k,j)` | value |
|---|---:|
| `(3,1)` | `42.875·3 − 1 = 127.625` |
| `(2,2)` | `12.25·11 − 1 = 133.75` |
| `(1,3)` | `3.5·42 − 1 = 146` |

Minimum = **127.625 > 120**. Thus no algebraic improvement of the clique-cover/simplex-balance
type can certify the target `r_+(C7^4) ≤ 120`; a genuinely different construction (or a lower
bound proving impossibility) is needed.

### 2.5 Asymptotic impossibility of the lift beating θ

Let `m_k` be clique covers and `s_j=r_+(C7^j)`. Since `χ̄_f(C7^k) = (7/2)^k` and an integral
clique cover is a fractional cover, `m_k^{1/k} ≥ 7/2 = 3.5 > θ(C7)=3.317667`. For every split
`n=k+j`, the lift upper bound satisfies

  `Φ_box(C7^n)^{1/n} ≤ [ m_k·(s_j+1) ]^{1/n} = (m_k^{1/k})^{k/n}·((s_j+1)^{1/j})^{j/n}`,

a weighted geometric mean of a number `≥3.5` and the base strict-rank root. Taking `k,j→∞`:

* if the base root liminf is `≥θ`, the lift liminf is `≥θ` (indeed `≥ min(3.5, base)`);
* if the base liminf were `<θ`, then the lift value is larger than the base value at the smaller
  index `j` (it is pulled toward 3.5), so the lift produces no new sub-θ rate — it merely
  propagates an already-existing sub-θ base.

Either way the block-simplex/clique-cover lift **cannot by itself create a sub-θ family**. Its
liminf is at least `min(3.5, liminf_j (s_j+1)^{1/j})`, hence no acceleration below θ from a
θ-level or worse base. The only way to break θ by lifting is to first have a base `C7^j` strict
rank witness with `(1+r_+)^{1/j}<θ` at some large j (e.g. the n=2 fluke `√11`), and then to use it
with cover exponents cancelling to zero; that still leaves the unknown all-n existence of such
witnesses.

---

## 3. Lower bounds on `r_+(C7^n)` (script `psd_lower_bound_screen.py`)

`outputs/psd_lower_bound_screen.json`:

| n | N=7^n | α | strong lower `α−1` | inertia of `A(C7^n)` (n+,n0,−) | Forster bound of natural sign matrix | θ^n | certified upper |
|---:|---:|---:|---:|---|---:|---:|---:|
| 1 | 7 | 3 | 2 | (3,0,4) | 1.558 | 3.3177 | 2 |
| 2 | 49 | 10 | 9 | (21,0,28) | 1.581 | 11.0069 | 10 |
| 3 | 343 | 33 | 32 | (117,0,226) | 1.187 | 36.5173 | 41 |
| 4 | 2401 | 108 | **107** | see output | 1.072 | 121.206 | 153 |

* **α−1**: proved lower bound `r_+(G) ≥ α(G)−1` (negative-obtuse/PSD M-matrix: an independent
  set of size α spans a Gram matrix of rank ≥α−1). Gives 2,9,32,107. This is the only strong bound.
* **Forster/Gaussian sign-rank**: the natural sign matrix `M=2(I+A_G)−J` has spectral norm
  `=|2·3^n−7^n|` (trivial eigenvalue) and Forster gives `N/||M|| ≈1.0–1.6`, useless; negative
  entries dominate so no low-norm signing helps.
* **Inertia/eigenvalue**: adjacency inertia `(n_+,n_0,n_-)` gives the classical independence
  *upper* bound `n_0+min(n_+,n_-)`, not a lower bound on `r_+`; all natural trace/eigenvalue
  inequalities for PSD sign matrices failed to yield a bound stronger than `α−1` (the trace
  Cauchy–Schwarz bound `r ≥ N²/tr(X²) ≥ 1` is trivial because `tr(X²)≤N²`).
* **Fractional/vector chromatic**: clique bound `ω(\overline{G})=α(G)` gives again `α−1`;
  fractional clique cover of `\overline G` has total `N/α(G)` for vertex-transitive `G`, and
  `N ≤ (N/α)(r+1)` gives the same `α−1`. No improvement.
* **Trace/PSD-rank inequalities**: no valid inequality exceeding `α−1` found.

### 3.1 Rank-constrained SDP at C7^4 (r = 107..120): status

* Vertex count 2401; non-edges `≈ 2.78·10^6`; variables of a full rank-`r` PSD factorization
  `V∈R^{2401×r}` are `2401·r ≈ 2.6–2.9·10^5` with millions of strict-sign constraints.
* **Status: NOT RUN.** No infeasibility certificate and no witness at rank ≤120 was obtained;
  this is recorded as an open heavy computation, not a negative result. The only rigorous
  bracket is `107 ≤ r_+(C7^4) ≤ 153`; the target `r_+(C7^4) ≤ 120` is therefore NEITHER
  falsified NOR certified.
* A dual/inertia-type certificate at ranks 107..120 was not found from the standard inequalities
  above; the Forster dual values are ~1.2, far below 107.

---

## 4. Conclusions on the Θ_box power law / falsifier

* Power-law target from Phase 0: `Θ_box(C7) ≤ √11 < θ` requires
  `r_+(C7^{2k}) ≤ 11^k − 1`, i.e. at `k=2`, **`r_+(C7^4) ≤ 120`**.
* It is NOT achieved by any known construction: certified upper is 153; even the fractional-cover
  idealization minimum is 127.625 > 120. It is NOT falsified either: the only rigorous lower bound
  is 107. Hence `Θ_box(C7)` remains in `[Θ(C7), √11]`? More precisely the finite term at n=2 is
  `√11`, and `liminf (1+r_+)^{1/n}` is open; no proof of `liminf ≥ θ` exists.
* **Sharp missing lemma (power-law obstruction):** either
  (i) exhibit an explicit all-n family with `r_+(C7^{2k}) ≤ 11^k−1` for infinitely many k
  (or any `c<θ` with `1+r_+(C7^{2k})≤c^{2k}`), or
  (ii) prove for some k, `r_+(C7^{2k}) > 11^k−1` (k=2: `r_+(C7^4) ≥ 121`), or stronger
  `liminf (1+r_+(C7^n))^{1/n} ≥ θ`.
  The block-simplex/clique-cover lift cannot supply (i): its clique-cover factor has rate ≥3.5>θ.

---

## 5. Reproduce / artifacts

```
cd scripts
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lift_and_cover_bounds.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error psd_lower_bound_screen.py
```

Artifacts: `outputs/lift_and_cover_bounds.json`, `outputs/lift_and_cover_bounds.run.log`,
`outputs/psd_lower_bound_screen.json`, `outputs/psd_lower_bound_screen.run.log`.
No finite-level number is claimed as a Θ(C7) bound.

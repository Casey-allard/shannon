# W10 — spectral/graph-theoretic reformulation and SDP bounds for α*(C7⊠²)

**Agent:** `lq-p4l-w10` (seat W10, Lower half of Pod 4) · **Lead:** `lq-pod4-lower`
**Tree/task:** `tree-cf3b9aaf4be9b9c1` / `lq-pod4` (`task-26`) · **Pod:** `pod4_lower`
**Scope:** only files under `lower/agents/lq-p4l-w10/`. CPU only, no spawn, no git.
All Python runs: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ...`.

## 0. Headline

1. **No spectral relaxation studied excludes m=11.** With CLARABEL,
   `θ(C7⊠²) = 11.0069157246978` (`status=optimal`), closed form
   `(7cos(π/7)/(1+cos(π/7)))² = 11.0069156990181`. Hence the Beigi/Lovász bound
   only gives `α* ≤ floor(θ) = 11`. **Schrijver's θ' equals θ here**
   (`11.0069157013` with `X≥0`), and the optimal θ matrix is already entrywise
   nonnegative, so that strengthener does not help at m=11 either.
2. **Exact Aut(G)/D4 association-scheme reduction.** Aut(C7⊠²) has order 392,
   stabiliser D4 of order 8; there are **10 vertex-pair orbits** (sizes
   `1,4,4,4,4,8,8,4,8,4`). Aut-invariant 49×49 matrices are exactly the
   10-dimensional commutative orbital/circulant Hecke algebra (orbit-product
   closure residual `3.6e-14`), diagonalised by the 10×10 Fourier character
   table. The θ SDP collapses to a **10-variable LP** (Delsarte LP) matching
   the closed form to `1.2e-14`.
3. **Operator-valid clique inequality (new relative to the degree-3 NPA used on
   2026-12-20):** for *every clique* `Q`,
   `R_Q := ρ − Σ_i Σ_{u∈Q} β_i^u ≥ 0`, with `Σ_Q Tr R_Q = 49 − 4m` over the 49
   maximal 2×2 cliques. Its degree-1 localizer `L_{R_Q}[b,c]=τ(A_b R_Q A_c)` is
   a PSD constraint on the *same* degree-3 moments. On the saved SCS
   `m=11, p=0.0005` pseudo-moment its smallest eigenvalue is
   **`−4.858e−7`** (versus the pseudo-moment's own solver-level floor
   `−1.9e−9`; vertex localizer `−1.93e−8`), i.e. the pseudo-moment violates this
   valid operator inequality by ~250× its PSD residual. This is a **diagnostic
   only**; solving the strengthened reduced SDP is the natural next step
   (`s05` gives the probe, no certificate yet).
4. **Fixed-r spectral identities / relaxations.**
   - Explicit feasible one-vector-per-site ensembles at `m=10` for
     `r=1,2,3,4,5,6,10`, residual exactly `0.0` (shared
     `common.verify_ensemble`).
   - Exact trace identities for the rank-one-per-site frame ansatz
     `W_i∈C^{49×r}`, `W_i^*W_i=ρ`, `M∘(W_iW_j^*)=0`:
     `Σ_{i,j}‖W_iW_j^*‖_F² = m²Trρ²`, diagonal `= mTrρ²`, and
     `Σ_{i<j}‖(I−M)∘(W_iW_j^*)‖_F² = Σ_{i<j}‖W_iW_j^*‖_F² = (m(m−1)/2)Trρ²`
     (verified to `≤8.9e−16`). Since `Trρ² ≥ 1/r`, cross energy is at least
     `m(m−1)/(2r)`.
   - Rank constraints at vertices/cliques: `Σ_i rank β_i^u ≤ r` and
     `Σ_i rank(Σ_{u∈Q}β_i^u) ≤ r`; `r=1` is classical (`m≤α=10`, proved).
   - **The naive averaged PSD/Gram completion relaxation is feasible for every
     m** (`P=I/49`, `B=0`); the missing ingredients are nonconvex rank/frame
     constraints. **No SDP dual certificate for `min Fo>0` at any `r≥2` was
     obtained.**
5. **State-weighted orthogonal packing (single POVM) vs α*.** For both
   orientations (`Tr(ρE_gE_h)=0` on non-confusable pairs or on confusable
   pairs), a single vertex-indexed POVM on C^D with `D=11` (and even `D=49`,
   all outcomes) is feasible with orthogonal rank-one effects (`E_g=|g⟩⟨g|`;
   residual `0.0`). The single-POVM object has no message index, is trivial in
   high dimension, and **does not upper-bound α***; the preview's chain
   `α_q ≤ α_p ≤ β* ≤ α_*^frac ≤ θ` and `α_q ≤ α* ≤ α_*^frac ≤ θ` gives no
   inequality between `α*` and `β*`. So **m=11 is feasible in this different
   problem**, which says nothing about the two-index α* code.
6. **No m=11 β-ensemble candidate was produced.** Therefore no
   `common.save_candidate` call and no residual <1e-12 message to the lead.

## 1. Graph, orbit reduction, θ (script `scripts/s01_theta_and_orbits.py`)

Outputs: `outputs/s01_theta_and_orbits.json`, `.log`.

- `G = C7⊠C7`: 49 vertices, 196 edges, degree 8, mask `M` has 441 ones,
  `α(G)=10` (HiGHS MILP, explicit independent set in the JSON).
- D4 = stabiliser of a vertex (sign flips × coordinate swap), order 8.
  D4-orbits of differences (10): `(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),
  (2,2),(2,3),(3,3)`; sizes `1,4,4,4,4,8,8,4,8,4`. Confusable relations are
  the classes `(0,0),(0,1),(1,1)`.
- Mask Fourier eigenvalues on the 10 character orbits:
  `9, 6.740939, 1.664874, −2.405813, 5.048917, 1.24698, −1.801938, 0.307979,
  −0.445042, 0.643104`.
- Orbital algebra: 10-dimensional, commutative, closed (max residual
  `3.55e−14`); rank of Fourier table 10.
- θ values:

| computation | solver | value | status |
|---|---|---:|---|
| full 49×49 SDP | CLARABEL | 11.006915724697796 | optimal, `min eig X=-9.66e−11` |
| full 49×49 SDP (cross-check only) | SCS | 11.006915657252925 | optimal |
| reduced 10-var LP | HiGHS | 11.006915699018126 | optimal |
| closed form θ(C7)² | — | 11.006915699018139 | exact |
| Schrijver θ' full SDP (`X≥0`) | CLARABEL | 11.006915701298640 | optimal |
| Schrijver θ' reduced LP (`f_r≥0`) | HiGHS | 11.006915699018123 | optimal |

  The reduced LP's optimal orbital values are all `≥0` (primal θ matrix
  entrywise nonnegative), which is why `θ'=θ`. `θ−11 = +0.0069157 > 0`, so the
  θ relaxation admits m=11 and cannot exclude it. SCS is reported only as a
  cross-check; no claim rests on SCS.

## 2. Operator inequalities, identities, fixed r (script `scripts/s02_operator_identities_and_fixedr.py`)

Outputs: `outputs/s02_operator_identities_and_fixedr.json`, `.log`.

**General ensemble facts (proved; general PSD β, any rank):**
`Σ_u β_i^u=ρ`, `Trρ=1`, `0≤β_i^u≤ρ`; for every clique `Q` (including
singletons) `R_Q:=ρ−Σ_iΣ_{u∈Q}β_i^u ≥0`. Proof: `B_i(Q)=Σ_{u∈Q}β_i^u` has
pairwise orthogonal ranges for `i≠j` (clique zero products), `B_i(Q)≤ρ`, so
`Σ_i B_i ≤ ΠρΠ ≤ ρ` with `Π` the orthogonal projection onto their span. Over
the 49 maximal 2×2 cliques, `Σ_Q Tr R_Q = 49−4m` (each vertex is in 4 blocks);
for m=10 the calibration gives `Tr R_Q ∈ {0,1}` with sum 9, and `R_Q≥0`
numerically (min eig `≈0`).

**Rank counts:** at every vertex `Σ_i rank β_i^u ≤ r`; for every clique `Σ_i
rank B_i(Q) ≤ r`; each message has `Σ_u rank β_i^u ≥ r`.

**Frame ansatz identities (one-vector-per-site):** verified on explicit
feasible m=10 codes for `r=1,2,3,4,5,6,10` (residuals `0.0`; `Trρ²=1/r`):
- `Σ_{i,j}‖W_iW_j^*‖_F² = m²Trρ²`;
- diagonal `Σ_i‖W_iW_i^*‖_F² = mTrρ²`;
- cross `Σ_{i<j}‖W_iW_j^*‖_F² = m(m−1)/2·Trρ²`;
- for feasible codes `M∘(W_iW_j^*)=0`, so all cross energy sits on
  non-confusable pairs:
  `Σ_{i<j}‖(I−M)∘(W_iW_j^*)‖_F² = m(m−1)/2·Trρ²`;
- `Trρ²≥1/r` ⇒ cross energy `≥ m(m−1)/(2r)`.

**`r=1` exclusion (classical):** supports of distinct messages have no
confusable pair; a transversal gives an independent set, so `m≤α=10`.

**Level-0 averaged PSD/Gram-completion relaxation:** with Aut-invariant
`P` (diagonal blocks) and `B` (off-diagonal blocks), constraints are
`b_r=0` on the 3 confusable classes, `Tr P=1`, `P−B≥0`, `P+(m−1)B≥0`.
The explicit point `P=I/49`, `B=0` satisfies all of them for **every** m.
Hence this SDP completion cannot exclude m=11; the obstruction is the
nonconvex rank/frame structure (`Σ_i rank≤r`, fixed spectrum of `ρ`, and
`W_i^*W_i=ρ` for all i).

## 3. State-weighted orthogonal packing vs α* (script `scripts/s03_state_weighted_packing.py`)

Outputs: `outputs/s03_state_weighted_packing.json`, `.log`.

Single-POVM models (one index `g∈V(49)`, state `ρ`, POVM `{E_g}`):
- SWOP-nonedge: `Tr(ρE_gE_h)=0` for all 980 distinct non-confusable pairs;
- SWOP-edge: `Tr(ρE_gE_h)=0` for all 196 edges.

For both, `D=49, ρ=I/49, E_g=|g⟩⟨g|` is feasible with
`povm_sum_err=0.0`, required traces `=0.0`, and `D=11` restricted POVMs
(11 active outcomes) are feasible at m=11. The two-index α* ensemble is
different: it has two indices (message `i`, vertex `u`), `Σ_uβ_i^u=ρ`,
and cross-message zero products at confusable pairs; the classical m=10
example in the JSON satisfies those (sum residual `0`, cross product `0`).
Because a single-POVM packing is trivially realisable by orthogonal effects
in arbitrary dimension, it cannot bound m for α*; `β*≠α*` (preview Prop. 1:
`α_q ≤ α_p ≤ β* ≤ α_*^frac ≤ θ`, `α_q ≤ α* ≤ α_*^frac ≤ θ`, no comparison
between α* and β*). The CLARABEL θ SDP is again `11.0069157247`, optimal.

## 4. Clique-localizer probe on the prior m=11 pseudo-moment (script `scripts/s05_clique_localizer_probe.py`)

Outputs: `outputs/s05_clique_localizer_probe.json`, `.log`. Reads only the
prior campaign's `2026-12-20_alpha-star-c7-sq-close/results/npa2_sdp.json`
x-vector (`m=11, fixed p=0.0005`, SCS) and its read-only `npa2_sdp.py` helper.

Using `R_Q = Σ_{i,u} r_u A_{i,u}` (`r_u=(1−m·1_{u∈Q})/m`), rebuild the full
540×540 localizers `L_{R_Q}` by symmetry from the site localizer
`L_{A_{0,0}}`:
- `min eig L_{R_Q} = −4.858350640423951e−7` (trace = `5p = 0.0025`);
- vertex `R_u`: `min eig = −1.9256363117423483e−8` (trace `38p = 0.019`);
- pseudo-moment's own site localizer floor: `−1.92035e−9`;
- `L_ρ` (=Σ translations of `L_{A_{0,0}}`): min eig `−9.70e−9`.

So the valid clique inequality is violated well beyond the pseudo-moment's
PSD tolerance. **Status: diagnostic, no solved strengthened SDP and no
certificate.** Adding `L_{R_Q}` (S_m-reduced to 50×50 + 49×49 blocks, or
further C2-reduced) to the degree-3 SDP is the concrete follow-up.

## 5. Claims ledger / status

| Claim | Status | Evidence |
|---|---|---|
| `θ(C7⊠²)=11.006915699...`, `θ'=θ`, `α=10` | exact closed form + verified numerical SDP/LP | `s01` |
| 10-orbital Aut/D4 reduction of invariant matrices/θ | exact + verified | `s01` |
| Vertex/clique operator inequality `R_Q≥0`; defect sum `49−4m` | proved here (general PSD β), verified on m=10 codes | README §2, `s02` |
| Frame trace identities and rank floors | proved for rank-one-per-site, verified numerically | `s02` |
| Fixed-r SDP dual certificate for `min Fo>0`, `r≥2` | **not obtained** | naive completion feasible all m |
| m=11 feasible in single-POVM SWOP (both orientations) | verified numerically (exact rational diagonal) | `s03` |
| Prior m=11 pseudo-moment violates `L_{R_Q}≥0` | numerical diagnostic | `s05` |
| m=11 α* code / α*=10 proof | **not obtained** | this work only bounds/relaxes |

**Falsifiers.** A feasible m=11 β-ensemble with all residuals `<1e-12`
(would refute any claim that these relaxations are tight and would be a
candidate code; must be stored and independently verified); an infeasible
CLARABEL dual certificate for the degree-3 SDP *with* the `L_{R_Q}` blocks
would upgrade `s05` to a proof of `α*≤10`; a value of θ below 11 would
falsify the θ computation (closed form gives 11.0069…).

**Closed-bucket avoidance.** This is the allowed Pod-4 finite quantum
decision `α*(C7⊠²)∈{10,11}`; it does not re-propose any of the closed
classical upper-bound buckets 1–37 for `Θ(C7)` and touches no protected path.

## 6. Reproduction

From this directory:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s01_theta_and_orbits.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s02_operator_identities_and_fixedr.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s03_state_weighted_packing.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s05_clique_localizer_probe.py
```
All four exit 0 under the mandated environment. `s01` takes ~20 s, `s02`
~10 s, `s03` ~10 s, `s05` ~15 s on CPU.

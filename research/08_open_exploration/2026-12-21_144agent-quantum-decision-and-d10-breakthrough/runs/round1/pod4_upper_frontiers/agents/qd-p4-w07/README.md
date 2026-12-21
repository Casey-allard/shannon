# qd-p4-w07 — Non-Lovász CVZ quantum functionals on C7⊠² (49 vertices)

**Verdict: KILL.** No θ on the order-3 CVZ quantum-functional grid gives a value below θ(C7)²=11.006915699, and the mechanism is closed by the existing clique-fitting-tensor / fractional-Haemers barriers (Buckets 14, 24, 28, 30, 31, 41). It does not break the closed assumption; it lands inside it.

## What was computed

* **Object (definition).** Order-3 Christandl–Vrana–Zuiddam (CVZ) quantum functional
  `F_theta(T) = 2^{max_{X0,X1,X2 in GL} sum_i theta_i H(rho_i((X0⊗X1⊗X2)T))}`
  for θ in the 2-simplex. For order 3, upper and lower CVZ functionals coincide and F_theta is a spectral point of tensors (normalized, multiplicative under ⊗, additive under ⊕, restriction-monotone). This is the repo-standard `cvz_quantum_functional` used in `research/01_spectral_and_upper_atlas/c7_new_math/cycle36/option1_cvz_3tensor_quantum.py` and cycle38.
* **Graph tensor.** For a graph G (49 vertices for C7⊠²), the functorial **clique 3-tensor** `A_G[i,j,k]=1` iff `{i,j,k}` is a clique of G (repetitions allowed), else 0; it satisfies `A[i,i,i]=1` and vanishes off the clique support (verified in output: `diag_entries_ok=true`). It is invariant under `Aut(C7⊠²) = D7 wr S2` (order 392), under coordinate swap, and under S3 (full symmetry). The diagonal tensor `<49>` is the other extremal functorial fitting tensor.
* **Symmetry reduction used.** The canonical clique tensor is S3-symmetric, so at `X=I` all three reduced marginals ρ_i are identical; hence `F_theta(A_G) >= 2^{H(ρ_1)}` for **every** θ at once (explicit orbit point X=I, a rigorous lower bound on the supremum). Vertex transitivity/Aut-invariance makes this bound independent of θ. The quantum-Sinkhorn (BFGOWW) iterations from identity converge in ≤12 iterations to the full flattening-rank value.

## Key numbers (captured in `outputs/quantum_functional_c7sq.json`, `outputs/summary.json`, `outputs/run.log`)

Thresholds: `theta(C7)^2 = 11.006915699018139`; certified lower baseline squared `(3.2588407547461085)^2 = 10.620043064794185`; `alpha(C7⊠²)=10`.

| Graph G | vertices | flattening rank mod 2,3,5,7 | θ-grid (15 points) min/max F_theta lower bound | heavy points (4 incl. centroid, vertices) |
|---|---:|---|---|---|
| C5 | 5 | 5,5,5,5 | 5.000000000000 / 5.000000000000 | 5.000000000000 |
| C5⊠² | 25 | 25,25,25,25 | 25.000000000000 / 25.000000000000 | 25.000000000000 |
| C7 | 7 | 7,7,7,7 | 7.000000000000 / 7.000000000000 | 7.000000000000 |
| **C7⊠²** | **49** | **49,49,49,49** | **49.000000000000 / 49.000000000000** | **49.000000000000** |

* For C7⊠² at `X=I`: all three marginal entropies are `H=3.1666899162722633`, giving the explicit **orbit lower bound `F_theta >= 23.728809871262758` for every θ**. This alone exceeds θ(C7)² by a factor 2.15, α(C7⊠²)=10, and the certified lower baseline squared 10.6200430648.
* Exact flattening rank of the 49×2401 flattening: rank mod 2 = 49; since the matrix has only 49 rows, rank=49 exactly over Q (so at the simplex vertices `F_{e_i}=49`).
* Quantum Sinkhorn from identity converges to `49.000000000000` on all 15 grid points and all four heavy θ points (e.g. θ=(1,0,0), (1/3,1/3,1/3), (1/2,1/4,1/4), (4/5,1/10,1/10)). Values are float64 numerical orbit lower bounds; no claim of an interval/global-optimality certificate is made beyond the exact vertex rank and the explicit X=I orbit bound.
* **Benchmarks passed:** `<r>` identity tensors give exact r (`r=2,3,5`); W-state gives `1.8898815748423097` matching the exact `3/4^(1/3)=1.88988157484231`; `K2` complete-graph clique tensor gives 1 (exact spectral value), `K̄2` diagonal tensor gives 2. The C5 and C5⊠² calibrations give 5 and 25 (both above α, consistent with the barrier; they are NOT 5 on C5⊠² — the canonical clique tensor is loose, as expected: H_f(C5)²=25/4=6.25, and 25 is a valid weak upper bound).
* **Direction:** For a fixed fitting tensor A, `F_theta(A)` is a lower bound on the tensor asymptotic rank (and `>= alpha(G)`). When the tensor assignment is functorial (clique tensor: `T_{G⊠H}=T_G⊗T_H`, `T_{G⊔H}=T_G⊕T_H`, and homomorphism/restriction-monotone), `F_theta(G):=F_theta(T_G)` is a **graph spectral point**, hence an **upper bound on Θ(G)** (Θ=min over spectral points). A value in `[10.6200, 11.0069)` would improve the upper bound on Θ(C7) to `sqrt(value) < θ(C7)`; a value below 10.6200 would contradict the certified lower bound and certify invalidity/error. None occurred.

## Why this is a rigorous kill (closed buckets)

1. **Mergen 2026 collapse theorem (prior art, read-only):** every upper CVZ quantum functional on every clique-fitting complex tensor of a graph G is at least the regularized Haemers minrank rate; on odd cycles it locks at n/2. For C7⊠² with multiplicative fractional Haemers `H_f^C(C7)=7/2` (repo Bucket 2/16/28: Bukh–Cox multiplicativity; also `minrk(C7⊠²) >= 12.25 -> >=13`), any clique-fitting tensor satisfies `F_theta >= (7/2)^2 = 12.25 > 11.006915699` for all θ. Source: G. Mergen, *Collapse of Clique-Fitting Tensor Ranks and Upper Quantum Functionals to Haemers Minrank...* (Dec 6 2026 preprint; https://www.gokhanmergen.com/agentic-information-theory/papers/haemers-quantum-functional-barrier.html), plus the repo's independent Stage 41 `Thm CS41-All-s-PR` / Bucket 30 diagonal-slice minrank embedding and Bucket 24 non-self-dual cone closure.
2. **Repo closures:** Bucket 14 (Clique 3-tensor functor F=7 on C7, 5 on C5), Bucket 24 (`F_theta` and Strassen support tensor functors collapse to >= H_f), Bucket 28 (fractional Haemers multiplicative; minrk(C7⊠²)>=13), Bucket 30 (diagonal slice minrank in every flattening), Bucket 31 (degree-3/4 factorization gauge), Bucket 41 (all-order partition/slice rank collapse, `F_theta >= asymptotic slice rank >= partition rank >= H_f`).
3. **Exact closed assumption that would be broken by a live sub-θ(C7)² point:** the closure assumption that every clique-fitting tensor/CVZ quantum-functional rate is `>= H_f^C(G)` (equivalently, that all known graph spectral points are `>= θ`). A valid spectral point `F` with `F(C7⊠²) < θ(C7)² = F_theta(C7)^2` would, by multiplicativity `F(C7⊠²)=F(C7)^2`, give `F(C7) < θ(C7)`: a new asymptotic-spectrum point in the W32.3 window, refuting Buckets 24/30/41 and the Mergen collapse and proving `Θ(C7) < θ(C7)`. Our data give no such point; even the weakest orbit value is 23.73 (and optimized Sinkhorn gives 49).
4. **Residual honest limitations:** (i) computations are float64 Sinkhorn/orbit evaluations, not an interval-certified global max; (ii) the `F_theta = |V|` values on the canonical clique tensor are the expected loose collapse and are not a new bound; (iii) external Mergen preprint is not peer-reviewed but matches the repo's Lean/Stage 41 closures; (iv) no all-fitting-tensor minimization was done beyond the canonical functorial tensors — the kill for all fitting tensors rests on the cited barrier (not on our numerics).

## Files

* `scripts/quantum_functional_c7sq.py` — runnable: clique tensor construction, symmetry reduction, exact rank mod p, θ-grid evaluation (identity orbit bound + damped quantum Sinkhorn + optional diagonal L-BFGS for n≤7), benchmarks, JSON output.
* `outputs/quantum_functional_c7sq.json` — full captured results (all grid evaluations, heavy points, benchmarks, constants).
* `outputs/summary.json` — compact key-number summary.
* `outputs/run.log` — captured stdout of the final run (34.7 s).
* `submission.json` — machine-readable submission.

Reproduce:
```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w07
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/quantum_functional_c7sq.py --out outputs/quantum_functional_c7sq.json
```

# Pod E — Phase 31 brief (goal round 30): H-periodic coset-simplex optimization of R2/Rphi at n9 best-R2 plane

**Program:** Shannon C7 first-principles program · **Phase:** 31 (goal round 30)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-161` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase31/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

For the **n9 best-R2 hitting plane K** (Pod S shear rows
`(4,5,0,2,5,1,1,0,0)`, `(5,3,4,5,5,6,6,1,1)`, `(0,0,0,0,0,0,1,2,3)`; K⊥=H
size `7^6=117649`, quotient `G/H≅F7^3` size343):
1. Scan **all 342 pairwise coset mixtures** `q=(1−t)δ_0+tδ_g`, nonzero
   `g∈G/H`, over t∈[0,1]; compute R2 and R_phi; seek `R2≤0`/`R_phi≤0`.
2. Optimize R2/Rphi over the full 343-simplex q∈Δ343 (multi-start
   SLSQP/projected gradient), where `p_q(x)=q([x])/|H|` is H-periodic.
Deliver PHASE31_RESULTS/blocker/ledger. No unconditional Theta claim; EOH
out of scope.

## H-periodic family / quotient reduction (derive/verify)

- `H=K⊥` (all `x` with 3 linear constraints `Kx=0`); cosets of H indexed by
  syndrome `s=Kx∈F7^3` (343 cosets). H-periodic distribution p constant on H
  cosets: `p_q(x)=q([x])/|H|`, `q∈Δ343`. Fourier support ⊂H⊥=K⊂A9 ⇒
  `p_q∈P9` face for every q. q=δ_s is uniform on affine coset s+H (size
  117649), all translates of H; W translation-invariant so **all vertices
  q=δ_s have same R2/Rphi as uniform H** (verify).
- For x∈any coset, compatible y=x+d with `d∈D9={0,±1}^9` (3^9=19683
  offsets). `p_y=q([d])/|H|`; `m=(1/|H|)Σ_{d∈D9}q([d])W_d=(Z)/|H|`,
  `Z=Σ q([d])W_d`; conditional row weights over d:
  `K_x(x+d)=q([d])W_d/Z`. By translation invariance of p, collision sequence
  `C_i` is the same for every x; compute once over trie of d∈D9 with leaf
  weights `q([d])W_d/Z`. Note `[d]=Kd mod7` is a quotient coset; usually only
  subset of cosets represented by small d. Then
  `R2=Σ_i E[−ln C_i]−target`, `Rphi=Σ_i E[φ(C_i)]−target`,
  `target=E[a]ln1/u=Σ_d (q([d])W_d/Z) wt(d) ln1/u`,
  `E[a]=Σ_d q([d])W_d wt(d)/Z`; actual H−L = `H(q)+6ln7−9lnθ` (verify;
  ≥ `.882103906111`).
- For mixture `q=(1−t)δ_{s0}+tδ_{sg}`, only offsets d with syndrome in
  {s0,sg} carry weight; choose s0=0 identity coset H. By coordinate/affine
  symmetry check whether g classes matter; scan all342 g.
- **Baselines:** uniform H R2 `+.006290758767`, R_phi `+.429682791149`,
  R_J `−.0208225701`, R_full `.003175785`; H−L `.882103906111`; R_J/R_full
  positivity already refuted, only R2/Rphi live. Phase30 n6/n9/n12/n15 scans
  all R2/Rphi positive; n9 minima smallest.

## Phase-31 tasks

1. **w1:** implement quotient trie evaluator for H-periodic p_q on n9 best K
   (D9 offsets→syndromes); verify vertices q=δ_s reproduce uniform-H values
   for all343 cosets; verify q uniform gives uniform F7^9; compute known
   mixture endpoints/feasibility; report cost, sparsity of syndrome support,
   exact formulas.
2. **w2:** scan all 342 pairwise coset mixtures q=(1−t)δ_0+tδ_g over dense
   t grid and optimize t (1D) per g; compute R2/Rphi minima/maxima; seek
   R2≤0/Rphi≤0; report per-g best table/min, any violation.
3. **w3:** theory: prove p_q∈P9, quotient trie reduction, symmetry classes of
   g cosets, mixture convexity/concavity behavior, whether pairwise mixtures
   can lower R2/Rphi below vertices; characterize/optimize analytically if
   possible; obstruction to negative.
4. **w4:** full 343-simplex optimization: multi-start SLSQP/projected
   gradient/dirichlet random/edges/faces, optimize R2 and Rphi; seek ≤0;
   report best q/min values/coverage/convergence. Coordinate with w2 to avoid
   duplicate pairwise scan (focus on full-simplex/dense perturbations).
5. **w5:** PTC audit: independent quotient evaluator, vertex values, sampled
   mixtures and optimization minima; audit w1–w4 counterexample/minimum
   claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE31_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.

# c7-e-w3 — Phase 37: convex mixtures of distinct n9 hitting-plane crystals; exact row law, convexity/Jensen theory

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-179`) |
| Phase-37 target | convexity/concavity/Jensen behavior of R2/Rphi along convex mixtures of uniform n9 crystals; relation to R_J/Rfull; prove mixtures cannot beat vertex or identify mechanism/candidate; exact formulas/symmetry |
| Status | `partial` — exact mixture theory and row law derived/verified; no pairwise/full mixture optimization in this theory member (w1/w2/w4). Convex mixtures `p=Σλ_j p_j` of face crystals stay in P9, `m=θ^{-9}` constant, `H−L=H(p)−9lnθ≥.882103906111` (concave entropy; equality only same H/coset). For every x and crystal k, `μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0` (`Z0=Nθ^{-9}=2.4159773526`) is a probability on box offsets (verified numerically for random x); mixture row `K_x(x+d)=Σ_kλ_k μ_{k,x}(d)`, `p_x=Σ_kλ_k1_{x∈H_k}/N`; intersection m formula collapses to `p_i^TWp_j=θ^{-9}` for all pairs. **No general convexity/concavity theorem for R2/Rphi along distinct-crystal mixtures**: C_i is a nonlinear collision of convex-combined rows, Rphi uses concave φ but C nonlinear, target rational; R_J/Rfull can be negative. Same-K coset mixtures (Phase31) had interiors above vertex; distinct-K mixtures could in principle lower R2 by reducing Jensen gaps/target—no proof either way; no negative found here. Endpoint values verified; no overclaim. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Exact mixture formulas (`scripts/01_mixture_theory.py` → `outputs/01_mixture_theory.json`)

`p_j=uniform(H_j)/N`, `H_j=K_j⊥`, `N=7^6=117,649`; `p=Σ_jλ_jp_j`.

- **Face:** each `p_j∈P9` (`Wp_j=θ^{-9}1`); P9 is convex, so `p∈P9` for all λ. In fact `Wp=θ^{-9}1` for every face point, hence `m=p^TWp=θ^{-9}` **constant** (independent of λ and component overlaps).
- **Row law:** `p_y=Σ_k λ_k 1_{y∈H_k}/N`; for `d∈box={0,±1}^9`,
  `K_x(x+d)=p_{x+d}W_d/m = Σ_k λ_k W_d1_{x+d∈H_k}/(N m) = Σ_k λ_k μ_{k,x}(d)` with
  `μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0`, `Z0=N m=Nθ^{-9}=2.4159773526`.
  For every x and each crystal k, `Σ_{d∈box} μ_{k,x}(d)=1`: `Σ_{x+d∈H_k}W_d=Z0`, because `Wp_k=θ^{-9}1` at all x. Verified numerically for several random x at K1,K2 (min/max `2.41597735261586`). Thus each component induces a probability measure on box offsets at every x, and the mixture row is their λ-convex combination. X distribution `p_x=Σ_kλ_k1_{x∈H_k}/N`; only x∈union supports contribute.
- **Pair overlap:** for K1 (n9bestR2) and K2 (n9bestRphi), `rank(K1+K2)=5` (shared line row), `H1∩H2` dimension4 size `7^4=2401`; general pair intersection size `7^{9−rank(K_i+K_j)}`. `m` formula with `W_ij`: `p_i^TWp_j=θ^{-9}` for all i,j (since `Wp_i=θ^{-9}1`), so `m=θ^{-9}Σ_i,jλ_iλ_j=θ^{-9}`.
- **Entropy/gap:** `H(p)≥Σλ_jH(p_j)=Σλ_j ln N=ln N` (concavity), so `H−L=H(p)−9lnθ≥.882103906111`, equality only if all H_j same coset (H uniform on same subspace). Actual entropy gap is concave along mixtures; R2/Rphi are not equal to it.

---

## 2. Convexity/Jensen and relation to R_J/R_full

- `R2=Σ_i E[−ln C_i]−target`, `Rphi=Σ_iEφ(C_i)−target`, `R_J=Σ_i−ln(E C_i)−target`, `Rfull=−ln E[C_full]−target`. At a mixture, each `C_i` is the collision of the sequential conditional built from the convex-combined row `Σλ_kμ_{k,x}`; `C_i` is nonlinear (quadratic/rational) in λ, and the prefix conditional at level >1 depends on the mixed row at previous levels. `φ` is concave in C but C nonlinear; target is rational in p. Hence **no general convexity or concavity theorem** for R2/Rphi along distinct-crystal mixtures; sign of second variation is not fixed a priori.
- `R_J` applies Jensen before log; `R_full` applies full-row collision/Jensen. Both already fail positivity at crystals (n9best R_J `−.020822570`, Rfull `.003176`; n9 Rphi-min R_J `.202630`, Rfull `−.047144`). Mixing changes mean conditional collisions and their variances; a mixture could in principle **reduce Jensen gaps** `R2−R_J=Σg_i` (by averaging row distributions) and lower R2 below component values, or raise target; opposite effect (entropy/gap concavity) also possible. No monotonicity theorem; no proof mixtures cannot beat vertices and no explicit candidate found here.
- Empirical: Phase31 coset mixtures at the fixed n9best K (all vertices translates of H) had **all interiors above vertex R2/Rphi** (min at vertices); that is a same-H orbit subfamily, not a proof for distinct H_j. Phase35 local neighbors of n9bestR2 did not lower R2; n9best and n9bestRphi are distinct local minima/basins. Distinct-crystal pair/triple optimization is w1/w2/w4; no negative/drop result in this member.
- **Candidate mechanism for lowering:** mixing n9best (R2 `.00629`, R_J `−.02082`, large Jensen gap `.02711`) with another crystal can reduce the Jensen gap toward `−R_J` or alter target; if R2 were quasi-concave, vertex would win; not proved. Rphi uses exact φ and is more robust but not proven concave. Any mixture is P9 face, so a mixture with R2≤0 would be a genuine counterexample to R2 positivity; none found.
- **Symmetry:** endpoints invariant under row operations and coordinate permutations/signs separately, but R2/Rphi/RJ/Rfull are order-dependent under coordinate permutations; mixture values depend on relative orientation and coordinate order. If H_i=H_j, mixture equals that endpoint. Distinct H_j have no common coset translation unless intersection special; no general symmetry classification. K1,K2 share line row so rank sum5/intersection2401 (special non-generic pair, suitable for exact mixture audit).

---

## 3. Status and no-overclaim

Exact formulas, constant m/Z0 identities, row-mixture law and intersection rank verified. No mixture optimization/minimizer proof in this theory member; w1/w2/w4 scan pairs/triples/full simplex. No R2/Rphi≤0 or below-minimum mixture found here; no proof mixtures cannot beat vertices. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase37/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_mixture_theory.py` → `outputs/01_mixture_theory.json`, `outputs/01_run.log` | exact convex-face/mixture row law, Z0 shift-weight verification for random x at K1/K2, ranks/intersections, endpoint baselines, convexity/obstruction theory notes |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase28–36 results/synthesis, phase37 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Convex mixture of P9 crystals lies in P9; m=θ^{-9} constant; H−L≥.882103906111 (concave entropy); p_i^TWp_j=θ^{-9} all pairs | proof | §1 |
| Exact row law K_x(x+d)=Σ_kλ_k μ_{k,x}(d), μ=W_d1_{x+d∈H_k}/Z0, Z0=Nθ^{-9}=2.4159773526; shift weight=Z0 verified random x K1/K2; K1,K2 rank sum5/intersection2401 | derivation+numeric | §1; `01_mixture_theory.json` |
| No general convexity/concavity theorem for R2/Rphi along distinct-crystal mixtures; R_J/Rfull may be negative at endpoints; same-H coset mixtures interiors above vertex empirically; no proof vertex min | theory/obstruction | §2 |
| Distinct-crystal mixture optimization/minima (w1/w2/w4); no negative found here; no proof mixtures cannot beat vertices | **OPEN** | §2–3; blocker |
| Any Θ(C7) corridor movement | none | — |

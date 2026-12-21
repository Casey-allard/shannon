# W03 — SDP-guided candidate extraction / noncommutative Gram relaxation and rounding

| Field | Value |
| :--- | :--- |
| Agent | `lq-p4l-w03` (direct worker, Lower half of Pod 4, lead `lq-pod4-lower`) |
| Campaign tree | `tree-cf3b9aaf4be9b9c1` |
| Pod label | `pod4_lower` |
| Status | **numerical** — no m=11 witness, no exclusion of m=11, no SDP-guided candidate beat the baseline |
| Environment | CPU only; every Python invocation `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` |

**Headline.** I built and tested two reduced SDP relaxations of the m-message
entanglement-assisted zero-error condition on $C_7^{\boxtimes 2}$, and an
efficient exact-general block-frame optimisation engine. The noncommutative
Hilbert–Schmidt Gram relaxation is feasible at m=9,10,11 and infeasible at
m=12 (CLARABEL, `optimal` / `infeasible`) — it reproduces the Lovász-theta
floor `11` and therefore does **not** exclude m=11. The twirled-Shor /
row-Gram relaxation (general block-frame, K rows per site) is feasible at
m=11 as expected (B=0 trivial feasible point) and was solved for four
linear objectives to produce structured points for rounding. No candidate
with orthogonality residual < 1e-12 was found; the limited dev-time rounding
checks did not beat the published baseline `Fo = 0.312592` (K=1, r=4, 700
Adam steps, prior campaign). The wrap-up directive stopped further runs
before a complete best-Fo-per-rank sweep; this is stated honestly below.

All artifacts are under this agent directory only. No protected path, no
`common/`, no other agent/pod output was modified or read as evidence.

---

## 1. Files

Scripts (`scripts/`):

| Script | Role | Exit-0 runnable? |
| :--- | :--- | :--- |
| `block_frame.py` | Efficient general block-frame engine: $K$ rows/site, `MK = M ⊗ ones(K,K)`, blockwise `Fo`, Riemannian Stiefel gradient, Adam, beta/rho conversion, `save_npz`. Validated by the script below. | `python3 block_frame.py` smoke prints Fo (pure numpy) |
| `validate_block_frame.py` | 18-check validation: mask/graph, block-vs-dense objective for K=1,2,3 × r=2,3,4, finite-difference gradient, agreement with `common/c7sq.py` conventions, exact m=10 classical control (Fo=0). | **yes**, exit 0 (captured) |
| `explore_sdp.py` | First exploratory CVXPY/CLARABEL reduced SDPs (Aut-invariant twirled-Shor and HS-Gram) for m=9..20; demonstrates feasibility. | completed exit 0 in background (~3–4 min); no JSON saved |
| `probe_sdp_solution.py` | Solves the Aut×S_m invariant twirled-Shor row-Gram relaxation (K=1, N=49) at m=11 for 4 objectives, reconstructs full Z, saves orbits/eigenvalues/ranks. | **yes**, exit 0 (captured) |
| `probe_hsgram_norm.py` | Solves the normalized (Tr P=1) Hilbert–Schmidt Gram relaxation for m=9,10,11,12 (Aut×S_m invariant, 20 variables, 2 49×49 PSD blocks). | **yes** for m=9..12 (captured through m=12) |
| `sdp_guide.py` | Library: R1 reduced twirled-Shor SDP for general K (S_m×Aut×S_K invariant, 34 variables, six 49×49 PSD blocks, CVXPY/CLARABEL), R2 HS-Gram SDP, reconstruction, `gaussian_round_from_solution` (gauss/haar/top), `frame_project` (polar → shared-lam frame initialisation), PSD sqrt. `__main__` is a non-solver orbit sanity check. | library; `__main__` exits 0 |

Outputs (`outputs/`): `probe_sdp_solution.json` + `.log`,
`probe_hsgram_norm.json` + `.log`, `validate_block_frame.json` + `.log`.
No `.npz` candidate arrays exist because no feasible/near-feasible candidate
with residual below the witness threshold was produced before wrap-up.

---

## 2. Exact problem and general block-frame reduction

Exact CLMW/Li–Zuiddam ensemble: PSD $\rho\succeq0$ ($\operatorname{Tr}\rho=1$) and PSD
$\beta_i^u$ ($i=1..m$, $u\in V(C_7^{\boxtimes2})$, 49 vertices) with
$\sum_u\beta_i^u=\rho$ for every $i$ and $\beta_i^u\beta_j^v=0$ for $i\ne j$
and confusable $(u,v)$ ($u=v$ or $u\sim v$; closed neighbourhood 9,
$M$ is the 49×49 confusability mask with 441 ones).

Following the lead's exact reformulation, writing
$\beta_i^u=\sum_{k=1}^{K} w_{i,u,k}w_{i,u,k}^*$ with $K=r$ (spectral
decomposition in the Schmidt basis; $W_i\in\mathbb C^{49K\times r}$ with
rows $w_{i,u,k}^*$) gives **exactly**

$$W_i^*W_i=\rho\ \ \forall i,\qquad W_i=Q_i\operatorname{diag}(\lambda),\quad Q_i^*Q_i=I_r,$$
$$\mathrm{MK}\circ(W_iW_j^*)=0\quad(i\ne j),\qquad \mathrm{MK}=M\otimes \mathbf 1_{K\times K}.$$

$K=1$ is the restricted one-vector-per-site ansatz (prior baseline);
$K=r$ is the exact general PSD-$\beta$ ensemble at Schmidt rank $r$.
The blockwise form (implemented in `block_frame.py`) is
$$T_i^u=(X_i^u)^*X_i^u,\quad S_i^u=\sum_{v\sim u}T_i^v,\quad A^u=\sum_jS_j^u,$$
$$F_o=\sum_{i,u}\operatorname{Tr}\big(T_i^u(A^u-S_i^u)\big)
=2\sum_{i<j}\|\mathrm{MK}\circ(W_iW_j^*)\|_F^2
=2\sum_{i<j}\sum_{u,v}M_{uv}\operatorname{Tr}(T_i^uT_j^v),$$
$$G_i^u=\partial F_o/\partial W_i^u=2X_i^u(A^u-S_i^u),$$
computed in $O(m\cdot49\cdot K r^2)$ instead of dense $(49K)^3$ products.
`validate_block_frame.py` confirms (all 18 checks pass, `outputs/validate_block_frame.json`):
block objective equals dense formula for K=1,2,3 and r=2,3,4
(max absdiff `1.11e-15`), finite-difference directional derivative relative
error `3.47e-10` (K=2,r=3), residual conventions identical to
`common/c7sq.py` (`verify_ensemble`), and the explicit m=10 classical
control has `Fo = 0` exactly, `sum_residual = 0`, `cross_product_fro_max = 0`.
Performance in dev-time timing: K=r=3 ~0.076 s/Adam step; r=6 ~0.23 s/step;
r=12 ~0.65 s/step (batched SVD polar retraction dominates).

---

## 3. R1 — Twirled Shor / row-Gram relaxation (general K)

Shor lift $X=\mathrm{vec}(W)\mathrm{vec}(W)^*$ of the quadratic frame/zero
equations. The constraints are invariant under the right $U(r)$ action
$W_i\mapsto W_iU$; averaging gives $X=I_r\otimes Z$ (up to scale), where
$Z$ is the $Nm\times Nm$ ($N=49K$) PSD block matrix with diagonal blocks $A$
and off-diagonal blocks $B$,
$$M\circ B=0\ \text{(under the vertex mask, all }k,l\text{)},\qquad
Z=\begin{pmatrix}A&B&\cdots\\B&A&\cdots\\ \vdots&&\ddots\end{pmatrix}\succeq0.$$
Because the trace is homogeneous, the relaxation is a cone; its feasibility
is trivial ($B=0$, $A\succeq0$) for every m and K. Hence it is used only as
a **structured init generator**, not as an exclusion certificate.

Averaging further over $S_m$, $\operatorname{Aut}(C_7^{\boxtimes2})$ and
$S_K$ (row permutations inside each vertex block; all constraints are
invariant) gives 34 real variables: 10 pair-orbits
$(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)$ with
confusable orbits $\{(0,0),(0,1),(1,1)\}$, and
$A=X_A\otimes I_K+Y_A\otimes J_K$, $B=U_B\otimes I_K+V_B\otimes J_K$;
PSD reduces to six 49×49 blocks
$X_A,\ X_A+KY_A,\ X_A-U_B,\ (X_A-U_B)+K(Y_A-V_B),\
X_A+(m-1)U_B,\ (X_A+(m-1)U_B)+K(Y_A+(m-1)V_B)$.
`probe_sdp_solution.py` used the K=1 version (2 orbit variables each, two
49×49 blocks, trace A=1/m; the cone is homogeneous so this scale is
irrelevant) at m=11 and solved with **CLARABEL only**:

| objective | status | value | min eig Y | rank(Y) | time |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `feas` | optimal | 0.0 | `+1.481e-3` | 539 | 4.62 s |
| `max_sumB` | optimal | `0.0909090955` | `-9.455e-11` | 529 | 4.05 s |
| `min_sumB` | optimal | `-0.00909091247` | `-6.889e-10` | 538 | 4.59 s |
| `max_abs_off` | optimal | `0.0909090909` | `+1.481e-3` | 539 | 3.88 s |

(saved in `outputs/probe_sdp_solution.json/.log`; Y is the full 539×539
reconstruction; tiny negative min-eigs are solver-tolerance residuals, not
claims of feasibility). The `max_sumB` / `min_sumB` solutions have
non-trivial off-diagonal 49×49 blocks B (entries ~1e-4) and are the only
candidates for rounding structure; `feas`/`max_abs_off` reduce to the
symmetric near-diagonal solution.

**General-K reduced SDP (implemented in `sdp_guide.py`, not completed for
K≥2 before wrap-up).** The same S_m×Aut×S_K reduction is coded as
`solve_twirled_shor(m, K, objective)` with CLARABEL. An initial K=2 run via
CVXPY took 91 s and raised a `UserWarning: Solution may be inaccurate`
(which under `-W error` is recorded as status
`EXCEPTION:UserWarning...` by the wrapper); this is recorded honestly and
was not used for any claim. For K=1 at higher rank the model is still the
restricted ansatz; K=r is the exact general ensemble.

---

## 4. R2 — Noncommutative Hilbert–Schmidt Gram relaxation

For general PSD $\beta_i^u$ define the Gram matrix
$G_{(i,u),(j,v)}=\operatorname{Tr}(\beta_i^u\beta_j^v)\succeq0$.
Facts used (all exact): entries are $\ge0$; cross entries vanish for
confusable $(u,v)$, $i\ne j$; summing over $u$ gives
$\sum_u G_{(i,u),(k,w)}=\langle\rho,\beta_k^w\rangle$ independent of $i$;
$G$ is $S_m\times\operatorname{Aut}$-invariant after averaging. With
diagonal block $P$ and off-diagonal block $Q$ (49×49, both 10-orbit
invariant), normalization $\operatorname{Tr}P=1$ (valid since any nonzero
ensemble has $\operatorname{Tr}P>0$ and can be rescaled), the relaxation is:

$$P-Q\succeq0,\quad P+(m-1)Q\succeq0,\quad Q\equiv0\text{ on confusable pairs},\quad P,Q\ge0\ \text{entrywise},\quad (P-Q)\mathbf 1=0.$$

It has only 20 variables and two 49×49 PSD constraints. `probe_hsgram_norm.py`
solved it with **CLARABEL only** (no SCS):

| m | status | time | min eig(P−Q) | min eig(P+(m−1)Q) |
|---:|:---|---:|---:|---:|
| 9 | `optimal` | 12.99 s | `-1.07e-16` | `+2.249e-3` |
| 10 | `optimal` | 14.94 s | `-1.91e-16` | `+7.959e-4` |
| 11 | `optimal` | 18.86 s | `+3.80e-15` | `+4.259e-6` |
| 12 | `infeasible` | 20.62 s | — | — |

At m=11 the solution is on the boundary: $P$ is essentially diagonal
($P_{(0,0)}=0.0204038$, all off-diagonal orbits $\le3\times10^{-7}$,
$\operatorname{Tr}P=1$), $Q$ has non-zero non-confusable orbit entries
$0.000335$–$0.000968$, and the smallest eigenvalue of $P+(m-1)Q$ is only
$4.26\times10^{-6}$. The feasibility threshold is therefore exactly
$m\le11$, i.e. the same floor as $\lfloor\vartheta(C_7)^2\rfloor
=\lfloor11.0069\rfloor=11$. **Conclusion: this first-order HS/noncommutative
Gram relaxation cannot exclude m=11**; excluding 11 requires additional
nonlinear (higher-moment / degree-4) constraints beyond pairwise Gram data.
Orbit values are saved in `outputs/probe_hsgram_norm.json`; log in
`outputs/probe_hsgram_norm.log`. (The `m=13` tail of the original run was
interrupted by the harness restart; the script now loops only m=9..12.)

---

## 5. SDP-guided rounding and candidate extraction

Implemented in `sdp_guide.py`:

* `factor_blocks_from_solution`: reconstructs $M_1=A+(m-1)B$,
  $M_2=A-B$ from an orbit solution (so $Z=I_m\otimes M_2+J_m\otimes M_1$).
* `gaussian_round_from_solution(sol, m, K, r, seed, mode)`:
  draws $G\in\mathbb C^{m\times N\times r}$ i.i.d. complex Gaussian and sets
  $W_i=(M_1^{1/2}\bar G+M_2^{1/2}(G_i-\bar G))$, so that
  $\mathbb E[W_iW_j^*]=Y_{ij}$ — the exact SDP row-Gram. Modes: `gauss`,
  `haar` (per-message orthogonalised Gaussian columns), `top` (leading
  eigenmodes of $M_1,M_2$).
* `frame_project(W)`: polar projection $Q_i=\mathrm{polar}(W_i)$ onto the
  complex Stiefel manifold, then $\lambda$ from the eigenbasis of the
  averaged frame operator $\bar H=\frac1m\sum_i V_h{}^*\mathrm{diag}(s_i)V_h$,
  returning a frame-exact initial point $(Q,\lambda)$ for Adam in the
  general block form ($K$ rows/site).
* Lift for arbitrary K: the K=1 twirled-Shor matrices $A_1,B_1$ give a
  feasible K-relaxation point $A=A_1\otimes I_K$, $B=B_1\otimes I_K$ (all
  PSD blocks reduce to the K=1 ones), used as the SDP-derived seed.

Dev-time (transcript-only, **not** saved to JSON; wrap-up stopped further
runs) check at m=11 with the validated efficient engine, 60 Adam steps,
lr=0.02 cosine:
- r=4, K=4, SDP-lift seed (`max_sumB`): best `Fo` ≈ `1.2242` (dense
  recomputation `1.2198`), seed = 123; second seed ≈ `1.2578`.
- r=4, K=4, random-init control: best `Fo` ≈ `1.2134`.
- r=3, K=3, random-init control: best `Fo` ≈ `1.4126`.
At this small step budget the SDP-guided initialisation does **not** improve
on random initialisation. The published baseline `Fo = 0.312592` (K=1, r=4,
warm start from the classical m=10 code plus a random 11th frame, 700 Adam
steps, prior campaign `2026-12-20_alpha-star-c7-sq/checks/povm_search.py`)
was not beaten by any candidate I produced; no candidate had residual
< 1e-12. A complete best-Fo-per-rank table for r=3..12 was **not** obtained
before the lead's wrap-up directive; do not interpret the numbers above as
a rank sweep.

---

## 6. Honest limitations / falsifiers

* No 11-message POVM code or beta ensemble with residual < 1e-12 was found;
  no saved `.npz` candidate arrays exist. If any future candidate reaches
  residual < 1e-12 it must be saved with `common.save_candidate`, verified
  with `common.verify_ensemble` and the shared
  `checks/verify_lower_and_quantum.py` (`povm_code`, `m=11`, sites all 49
  vertices, effects = beta ensemble summing to rho), and reported to the
  lead immediately.
* R1 is trivially feasible (B=0) — it is not a certificate. R2 is a valid
  relaxation of general PSD beta ensembles; its m=12 infeasibility is a
  genuine numerical CLARABEL status with tight residuals (the m=11 solution
  is at the boundary, min eig `4.26e-6`), but m=11 is **feasible** so it
  proves nothing about excluding 11. Exact rational / interval dual
  certification of the m=12 infeasibility was not attempted.
* The K≥2 reduced SDP solve in `sdp_guide.py` had a 91 s CVXPY run and a
  `UserWarning` at K=2; the general-K SDP was therefore not swept. The
  general block-frame engine itself is validated exactly (18/18 checks) and
  is the efficient basis for any follow-up.
* `explore_sdp.py` output is transcript-only (it prints results but writes
  no JSON); it was an exploratory script, superseded by the two probe
  scripts whose outputs are saved.
* Closed-bucket avoidance: this work targets the quantum
  $\alpha^*(C_7^{\boxtimes2})$ lower-bound problem only; it does not
  propose/retry any closed classical upper-bound bucket 1–37, uses no
  SCS-only claim, and writes only inside this agent directory.

## 7. Reproduction commands (from this directory)

```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/validate_block_frame.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/probe_sdp_solution.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/probe_hsgram_norm.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/sdp_guide.py
```

# Phase 4 submission — `c7-s-w1`: spectral relaxations on `Q_H`

**Target.** `Q = Q_H = Q_{<(1,2,3)>}`, the normal Cayley graph on `Z7^2` with
connection set `S_H=pi({-1,0,1}^3 \ {0})`,
`pi(x1,x2,x3)=(x2-2x1, x3-3x1) mod 7`; 49 vertices, 637 edges, 26-regular,
vertex-transitive, Aut order 294, rank-11 translation scheme. Reconstructed
independently in `scripts/qlib.py` (same quotient formula as
`runs/phase2/pod_l_lower/members/c7-l-w1/scripts/qh_common.py`, read-only).
Inputs `PHASE2_SYNTHESIS.md`, `PHASE3_SYNTHESIS.md` read-only.

**Headline.** On `Q`:
- `theta(Q)=5.216754752740535`, `theta'(Q)=theta(Q)` (verified, and explained
  by an explicit nonnegative optimal circulant matrix).
- **Lasserre level 2 gives `rho_2(Q)=4=alpha(Q)` numerically**, so
  `rho_2(Q) < theta(Q)` with gap `1.21675475`. This is the first relaxation in
  the record that separates `Q` from theta at finite level. It is finite-level
  only and **not** a `Theta(C7)` bound.
- Conditional on the open H3 bound `rho_2(G⊠H)<=C rho_2(G)rho_2(H)` with
  `C<theta(Q)/4=1.3041886882` (e.g. `C=5/4`), one gets
  `F_2(Q)=lim_n rho_2(Q^n)^{1/n}<=4C<=5<theta(Q)` — an all-n upper bound for
  `Q`, not for `C7`.

---

## 1. Graph reconstruction and basic invariants

`scripts/01_q_basic.py` → `outputs/01_q_basic.json`.

| property | value |
| :--- | :--- |
| vertices / edges / degree | 49 / 637 / 26 (all vertices) |
| connected | yes |
| `alpha(Q)` | **4** exact (HiGHS MILP, status 0, dual bound 4) |
| `omega(Q)` | **8** exact (HiGHS MILP, status 0, dual bound 8) |
| fractional clique cover `N/omega` | `49/8=6.125` |
| adjacency distinct eigenvalues | 11 values: `-6.40581321, -2.33512560, -2, -1.51572947, -1.24697960, -0.82908481, 0.44504187, 1.80193774, 2.74093881, 10.34481428, 26` |
| inertia `n0,n+,n-`; `B(Q)=n0+min(n+,n-)` | `0,21,28`; **21** (weak) |

The 11 distinct adjacency eigenvalues reflect the rank-11 translation scheme
(equivalently the 11 orbits of the stabilizer action on connection-set
directions).

## 2. Theta, Schrijver theta', and why `theta'=theta`

`01_q_basic.json`:

- Full Lovasz theta SDP (`max <J,X>: X>=0, tr X=1, X_ij=0 on edges`, 49x49):
  - CLARABEL `5.2167547527837` (optimal, 6.5 s);
  - SCS `5.2167547531248` (optimal, 3.6 s);
  - exact cubic-field value `theta(C7)^3/7=5.216754752740535`;
  - `theta(Q^2)=theta(Q)^2=27.214530150240957` (spectral-point multiplicativity;
    matches Phase-3 record; no new solve).
- Full Schrijver theta' SDP (add `X>=0`):
  - CLARABEL `5.2167547527505` (9.8 s);
  - SCS `5.2167547296054` (4.0 s);
  - equals theta within solver tolerance.
- **Exact translation-invariant circulant LP.** For an abelian Cayley graph,
  averaging over translations gives `X_{u,v}=f(v-u)` with `f_0=1/49`,
  `f_d=0` on the 26 edge directions `S`, symmetry `f_d=f_{-d}`, and PSD iff
  all Fourier eigenvalues `lambda_a=sum_d f_d exp(2πi a·d/7)>=0` (real by
  symmetry). Maximizing `49 sum_d f_d` gives:
  - theta LP: `5.216754752740533` (HiGHS status 0);
  - theta' LP (add `f_d>=0`): **same** `5.216754752740533`, with minimum entry
    `-0.0`.
  Thus there is an explicit **nonnegative** optimal translation-invariant
  matrix `X`, which is feasible for Schrijver's `theta'`; hence
  `theta'(Q)>=theta(Q)` together with `theta'<=theta` gives `theta'=theta`.
  This is the structural reason there is no Schrijver gap on `Q`: the theta
  optimum can be chosen entrywise nonnegative. (The same LP is the Delsarte
  LP in the translation association scheme; record: `Delsarte=theta`.)
- Calibration: C5 `theta=sqrt5`; G27 `alpha=6`, `theta=9`, `H_f<=rank(I-A)=7`.

## 3. Lasserre-2 `rho_2(Q)` — strict finite-level gap

Definition (same as Phase 1): basis `B={S⊂V(Q): S independent, |S|<=2}` (size
`1+49+539=589`), variables `mu_U` for independent `|U|<=4` with
`mu_empty=1`, moment matrix `M_{S,T}=mu_{S∪T}` (0 on edges), `M>=0`,
`rho_2(Q)=max sum_v mu_{ {v} }`.

### 3.1 Translation-scheme reduction

`scripts/rho2_build.py`, `scripts/02_rho2_q.py` → `outputs/02_rho2_q.json`.

Because the objective and the feasible set are invariant under
`Aut(Q)⊃Z7^2`, an optimal pseudo-distribution can be averaged to be
translation-invariant. The `Z7^2`-orbits of independent sets are:

| `|U|` | independent sets | translation orbits | variable count |
| ---: | ---: | ---: | ---: |
| 1 | 49 | 1 | 1 |
| 2 | 539 | 11 | 11 |
| 3 | 1372 | 28 | 28 |
| 4 | 735 | 15 | 15 |

Total **55 real orbit variables** (empty fixed to 1). The moment matrix
commutes with translations; Fourier transform on `Z7^2` block-diagonalizes it
into:
- character 0: a 13x13 real symmetric block (empty orbit + singleton orbit +
  11 pair orbits);
- each of the 48 nonzero characters: a 12x12 complex Hermitian block
  (singleton + 11 pair orbits); pairing `a` with `-a` gives 24 real symmetric
  24x24 blocks.

Total dimension `13+48*12=589`; the real block system is
`13 + 24*24=589`. We construct every block directly from the orbit-union
lookup: `B_a[j,k]=sum_{t in Z7^2} chi_a(t) mu(rep_j ∪ (rep_k+t))` for regular
orbits, with the trivial empty orbit normalized (`B_0[0,0]=1`,
`B_0[0,k]=7 mu_orbit(k)`). The SDP has 55 variables and 25 small PSD blocks.

### 3.2 Values and certificate

- CLARABEL: **`3.999999989480988`** (status `optimal_inaccurate`, 26.4 s).
- SCS: **`4.000000162725427`** (status `optimal`, 83.5 s).
- Reconstruction: from the SCS optimum we rebuilt the full 589x589 moment
  matrix (integer coefficients) and checked
  `min eig(M)=-1.8336e-8` (PSD within solver tolerance),
  `sum_{v in V} mu_v=4.000000162725427`. This is a genuine feasible
  pseudo-distribution (up to solver tolerance) with objective 4.00000016, so
  `rho_2(Q)>=4` is confirmed both by the exact `alpha(Q)=4` MILP and by this
  feasible reconstruction.
- **Exact lower bound:** `rho_2(Q)>=alpha(Q)=4` (valid for every graph;
  `alpha(Q)=4` exact MILP, status 0, dual bound 4).
- Dual certificate (`03_rho2_dual_cert.py` → `outputs/03_rho2_dual_cert.json`):
  - CVXPY dual blocks have minimum eigenvalue `-7.1e-7` (solver noise around
    PSD), dual objective `4.0000000041`, max stationarity residual
    `4.63e-5`, sum residual `3.87e-4`.
  - Rational rounding of the dual blocks (denominator `D=10^6`, then tiny
    diagonal shift for strict PD) has minimum eigenvalue `+8.24e-6`, dual
    objective `4.00001`, stationarity residual sum `0.006556`. Using the
    feasible-moment bound `|mu_U|<=1` for independent `|U|<=4`, the residual
    bound is
    `rho_2(Q) <= 4.00001 + 0.006556 = 4.006566 < 5.21675475 = theta(Q)`.
  - Caveat: the Fourier block coefficients are floating-point cosines
    (`2πk/7`), so this residual bound is a **numerical** dual certificate, not
    an exact rational PSD proof in the original integer moment SDP. The exact
    statement is `4=alpha(Q)<=rho_2(Q)`; the two SDP solvers and the full
    moment reconstruction give `rho_2(Q)=4.000000...` (CLARABEL slightly below
    4 only by solver tolerance) and the rounded dual puts an upper numerical
    bound `4.0066<theta`.
- **Verdict:** `rho_2(Q)=4=alpha(Q)` numerically; `rho_2(Q)<theta(Q)` is a
  strict **finite-level** separation of gap `1.21675475`. It is not a
  multiplicative/closure bound and is **not** a Theta bound.

### 3.3 Conditional all-n consequence (H3)

Phase-1 w2 proved H2 (cohomomorphism monotonicity) and supermultiplicativity
`rho_2(G⊠H)>=rho_2(G)rho_2(H)`, and `rho_2(C5^2)=5>4` forces any upper H3
constant `C>=5/4`. H3,
```
rho_2(G boxtimes H) <= C rho_2(G) rho_2(H)   for all finite G,H,
```
remains **open**. If H3 holds with a constant `C`, then by induction
`rho_2(Q^{⊠n})<=C^{n-1}rho_2(Q)^n`, so
```
Theta(Q) <= F_2(Q) := lim_n rho_2(Q^{⊠n})^{1/n} <= C rho_2(Q) = 4C.
```
Since `theta(Q)=5.216754752740535`, any `C < 5.21675475274/4 = 1.30418868818`
suffices. In particular `C=5/4` gives
```
Theta(Q) <= F_2(Q) <= 5 < theta(Q)=5.21675475274.
```
The observed supremum ratio in Phase 1 was `1.25`, but H3 is not proved.
This is an all-n upper bound below theta for **Q_H** only. It does **not** give
`Theta(C7)<theta(C7)`; the Phase-3 conditional implication was
`Theta(Q)=theta(Q) => Theta(C7)=theta`, equivalently
`Theta(C7)<theta => Theta(Q)<theta(Q)`. Proving `Theta(Q)<theta(Q)` would
refute the equality route through `Q_H`, not prove a C7 upper bound.

## 4. Other relaxations

- **ESH level k=3** (exact induced 3-subgraph constraints on theta) on Q:
  **not computed** in the wrap budget; no result/claim.
- **Terwilliger / 3-point SDP**: not computed.
- **Lovasz theta of derived graphs**: not computed.
- **PSD box `Phi_box(Q)`**: not computed here; assigned to w3 nonconic track
  to avoid duplication.
- **Fractional Haemers / minrank**: Phase-2/Pod-L record reports Haemers probes
  find no rank `<=5` on Q; not recomputed here. (`H_f^F(Q)` not computed.)
- **Inertia bound**: `B(Q)=n0+min(n+,n-)=0+21=21` (weak, `>>theta`).
- **Fractional clique cover**: `49/8=6.125 > theta` (not separating).

## 5. Files and reproduction

- `scripts/qlib.py` — Q construction (own code), translation orbits,
  independent-set enumeration.
- `scripts/01_q_basic.py` — graph invariants, exact alpha/omega MILP, full
  theta/theta' SDPs (CLARABEL+SCS), circulant theta/theta' LP, inertia.
- `scripts/rho2_build.py` — translation-Fourier block builder for rho_2(Q).
- `scripts/02_rho2_q.py` — solves rho_2(Q) with CLARABEL and SCS, reconstructs
  full 589x589 moment matrix.
- `scripts/03_rho2_dual_cert.py` — extracts/checks dual blocks, rational
  rounding residual bound.
- `scripts/04_make_summary.py` — builds `outputs/summary.json`.
- Outputs: `outputs/01_q_basic.json`, `02_rho2_q.json`,
  `03_rho2_dual_cert.json`, `summary.json`.

Reproduce:

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w1_spectral_relaxations/scripts
for s in 01_q_basic.py 02_rho2_q.py 03_rho2_dual_cert.py 04_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

No files outside the write scope were modified; no git, no installs, no
compiled artifacts, no `__pycache__`.

### Status summary

| statement | status |
| :--- | :--- |
| Q: 49 vertices,637 edges,26-regular; alpha=4, omega=8 | verified exact MILP |
| theta(Q)=5.21675475274; theta'=theta via nonnegative circulant LP | verified two solvers + exact LP |
| **rho_2(Q)=4=alpha(Q)<theta(Q)** | **numerical two-solver SDP + feasible full moment reconstruction + rounded dual residual bound (<4.0066); not exact rational certificate** |
| H3 all-n bound `F_2(Q)<=4C` (C=5/4 ⇒ ≤5<theta) | conditional on open H3 (`C>=5/4` forced) |
| ESH k=3 / Terwilliger / derived-graph theta / Phi_box | not computed (wrap; Phi_box w3) |
| Theta(C7) bound | **none**; Q result does not imply Θ(C7)<θ |

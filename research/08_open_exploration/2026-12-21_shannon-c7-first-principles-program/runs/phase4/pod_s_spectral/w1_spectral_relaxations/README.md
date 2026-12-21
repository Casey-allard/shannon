# Phase 4 / Pod S / worker `c7-s-w1` — spectral relaxations on `Q_H`

**Write scope:** only this directory (`runs/phase4/pod_s_spectral/w1_spectral_relaxations/`).
Rules unchanged: pinned compute command, no git/installs/`__pycache__`/protected or
other-pod writes; prior outputs read-only. Coordinate note: PSD-box / nonconic `Q`
bounds are left to w3; no duplication.

## Bottom line

1. **`Q_H` reconstructed and calibrated** (own code `scripts/qlib.py`; same quotient
   formula as `qh_common.py`): 49 vertices, **637 edges**, 26-regular, connected;
   `alpha(Q)=4` exact (HiGHS MILP gap 0), `omega(Q)=8`, fractional clique cover
   `49/8=6.125`. Adjacency spectrum (translation Fourier) has **11 distinct
   eigenvalues** (`-6.4058,-2.3351,-2,-1.5157,-1.2470,-0.8291,0.4450,1.8019,
   2.7409,10.3448,26`), `n0=0`, `n+=21`, `n-=28`, so the inertia bound
   `B(Q)=n0+min(n+,n-)=21` (weak).
2. **Theta and Schrijver theta':** full 49x49 SDP CLARABEL `5.216754752784`
   (SCS `5.216754753125`); exact formula `theta(C7)^3/7=5.216754752740535`.
   `theta'(Q)=theta(Q)` verified by full SDP (`X>=0`) and by the exact
   translation-invariant circulant LP: introducing `f_d = X_{u,u+d}`,
   `f_0=1/49`, `f_d=0` on edges, Fourier PSD `sum_d f_d exp(2πi a·d/7)>=0`,
   the theta LP optimum is `5.216754752740533`, and adding `f_d>=0` gives the
   **same** optimum. Hence there is an explicit nonnegative optimal X and
   `theta'=theta`; there is no Schrijver gap on Q.
3. **MAIN RESULT: `rho_2(Q)=4=alpha(Q)` numerically**, a **strict finite-level
   gap** from `theta(Q)=5.216754752740535` (`theta-rho_2=1.21675475`).
   - Translation-scheme reduction: basis 589 independent subsets `|S|<=2` =
     `13` (trivial block) `+ 48*12`; translation-invariant moment variables are
     55 orbits (1 singleton orbit + 11 pair orbits + 28 triple + 15 quadruple
     orbits); Fourier on `Z7^2` gives 25 real symmetric PSD blocks
     (one 13x13 and twenty-four 24x24).
   - CLARABEL `3.9999999895` (`optimal_inaccurate`), SCS `4.0000001627`
     (`optimal`); reconstruction of the full 589x589 moment matrix from the SCS
     optimum gives objective `4.0000001627` and `min eig=-1.83e-8` (PSD within
     solver tolerance), confirming a genuine feasible pseudo-distribution with
     objective ~4.
   - Exact lower bound: `rho_2(Q)>=alpha(Q)=4` from the MILP. Dual certificate:
     CVXPY dual blocks PSD to `-7e-7` (solver noise), stationarity residual
     `4.6e-5`, dual objective `4.000000004`; rational rounded dual (denom 1e6)
     has PSD min eig `8e-6`, dual objective `4.00001`, residual sum `0.00656`,
     giving the residual bound `<=4.00657<theta` (using `|mu_U|<=1` for feasible
     moments). The block coefficients are floating cosines, so this is a
     **numerical** dual certificate, not an exact rational one.
   - Status: finite-level only; not a Theta bound. It shows Q separates at
     Lasserre level 2 whereas theta/theta'/Delsarte do not.
4. **Conditional all-n statement.** Phase-1 w2 proved H2 and supermultiplicativity
   of `rho_2`; H3 (`rho_2(G⊠H)<=C rho_2(G)rho_2(H)`) remains open (`C>=5/4`
   forced by `rho_2(C5^2)=5`). If H3 held with any
   `C<theta(Q)/rho_2(Q)=5.21675475/4=1.3041886882` (in particular `C=5/4`),
   then `F_2(Q)=lim_n rho_2(Q^n)^{1/n}<=C*4<theta(Q)` (C=5/4 gives
   `F_2(Q)<=5<theta(Q)`). This would give an all-n upper bound below theta for
   **Q_H**, i.e. refute the conditional equality route `Theta(Q)=theta(Q) =>`
   `Theta(C7)=theta`; it does **not** give `Theta(C7)<theta(C7)`.
5. **Other relaxations:** ESH level k=3 on Q, Terwilliger 3-point SDP, theta of
   derived graphs, PSD box `Phi_box(Q)` were **not computed** (wrap budget; PSD
   box belongs to w3). Haemers/minrank was probed in Phase 2/Pod L (no rank <=5;
   not recomputed). Inertia bound 21, fractional clique cover 6.125 (both >4).
   Calibration: C5 `theta=sqrt5`, G27 `alpha=6`, `theta=9`, `H_f<=7`.

## Ledger

| id | item | status | evidence |
| :--- | :--- | :--- | :--- |
| Q1 | reconstruct Q; graph invariants; alpha/omega | verified exact MILP / graph | `outputs/01_q_basic.json` |
| Q2 | theta=5.21675475274; theta'=theta; circulant LP | verified two solvers + LP | `outputs/01_q_basic.json` |
| Q3 | **rho_2(Q)=4=alpha < theta** | **verified numerically (two SDP solvers + full moment reconstruction + dual residual bound)** | `outputs/02_rho2_q.json`, `03_rho2_dual_cert.json` |
| Q4 | H3-conditional all-n bound `F_2(Q)<=4C`; C=5/4 gives 5<theta | conditional (H3 open) | `outputs/summary.json` |
| Q5 | ESH k=3, Terwilliger, derived-graph theta, Phi_box | not computed (wrap) | — |
| Q6 | inertia bound 21; fractional clique cover 6.125 | computed | `outputs/01_q_basic.json` |

## Files

| file | purpose |
| :--- | :--- |
| `scripts/qlib.py` | Q_H construction, translation orbits, independent-set enumeration |
| `scripts/01_q_basic.py` | graph invariants, MILP alpha/omega, full theta/theta' SDPs, circulant theta/theta' LP, inertia |
| `scripts/rho2_build.py` | translation-Fourier block builder for Lasserre-2 on Q |
| `scripts/02_rho2_q.py` | solve rho_2(Q) with CLARABEL + SCS and full moment reconstruction |
| `scripts/03_rho2_dual_cert.py` | extract/check dual blocks, rational rounding residual bound |
| `scripts/04_make_summary.py` | aggregate `outputs/summary.json` |
| `outputs/01_q_basic.json`, `02_rho2_q.json`, `03_rho2_dual_cert.json`, `summary.json` | machine-readable results |

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w1_spectral_relaxations/scripts
for s in 01_q_basic.py 02_rho2_q.py 03_rho2_dual_cert.py 04_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

`01` ~30 s; `02` ~2 min (SCS 83 s); `03` ~1 min (CLARABEL dual). No `__pycache__`.

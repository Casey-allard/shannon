# Phase 2 / Pod S / worker `c7-s-w1` — weighted-type / type-adaptive spectral points beyond θ

**Write scope:** only this directory (`runs/phase2/pod_s_spectral/w1_weighted_type/`).
Rules unchanged: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no git, no package installs,
no `__pycache__`, no protected-path or other-pod writes. Phase-1 outputs read-only.

## Bottom line

1. **Formal Vrana analysis (Task 1).** For `f∈Δ`, `F_f(G,P)=lim (1/n)log f(G^n[T_P^n])`
   satisfies P1–P4 and `f(G)=max_P e^{F_f(G,P)}`; conversely any `F` satisfying P1–P4
   reconstructs `f_F(G)=max_P e^{F(G,P)}∈Δ`. A strict weighted-C5 gap
   `C(C5,p*)<λ(C5,p*)` gives, by the G-join formula and Zuiddam applied to the finite
   blow-up `C5[q]`, a spectral point `f` with `f(C5[q])<θ(C5[q])` — a new point for
   the **weighted blow-up category** — but **no conclusion `f(C7)<θ(C7)` follows**.
   `C(G,P)=min_f F_f(G,P)` is a pointwise infimum, not itself a P1–P4 refinement;
   the minimizer can depend on the graph. Exact crossing example:
   `θ(C5)=√5<5/2=H_f(C5)` while `H_f(G27)≤rank_Q(I-A)=7<9=θ(G27)` (exact rational
   rank 7 witnessed), and `H_f(C7)=7/2>θ(C7)`. Any spectral point `f≤θ` pointwise
   satisfies `f(C7)=θ(C7)` by W32.3, so θ-strengthenings cannot be strict C7 engines.
   The weighted-type route at best solves the weighted category.
2. **Exhaustive exact types n≤4 (Task 2).** All 120 exact C5 types (15+35+70):
   exact `alpha(H_n(P))` = `θ(H_n(P))` = Schrijver `θ'(H_n(P))` to `≤2.0e-10`;
   θ is alpha-tight, no finite-level relaxation drop. `θ(H_n(P))≤e^{nλ(P)}` with
   finite deficits `log θ/n − λ` in `[-0.3466, 0]` (ratios `θ/e^{nλ} ∈[0.375,1]`);
   these are finite-level convergence to the Marton limit (Vrana Prop 3.4),
   **not** asymptotic upper bounds below λ. Fractional clique cover `N/ω ≥ θ`
   on all these types; no valid asymptotic bound `<λ` found.
3. **Named types (Task 2).**
   - `P=(1,1,1,1,1)/5`: `α=25` exact (HiGHS MILP gap 0), `θ=30.0000000` (SCS orbital),
     `λ=log√5=0.8047189562`, `e^{5λ}=55.9017`; **Schrijver `θ'=29.0018117 < θ`**
     (first strict type-class separation found; still `>α`).
   - `P=(2,1,1,1,1)/6`: `α=45` exact, `θ=45.000308` (SCS; Track-W 45.00031),
     `θ'≈45.0000` (SCS), `λ=0.7803552045`, `e^{6λ}=108.0000`.
   - `P=(2,2,1,1,1)/7`: `λ=0.7599959553`, `e^{7λ}=204.3781`; exact α not closed
     by the 90 s MILP (best 67, dual bound 105); θ not recomputed in wrap (Track-W
     SCS 104.99952). `P=(3,1,1,1,1)/7`: `λ=0.7375381555`, `e^{7λ}=174.6471`;
     **α=63 exact** (HiGHS gap 0); θ not computed in wrap. See
     `outputs/03b_named_n7.json`, `03c_n7_alpha.json`. Finite values are not
     asymptotic bounds.
4. **One new type-adaptive candidate (Task 3): `F_{θ'}` — the Schrijver theta-prime
   refinement.** Definition: `F_{θ'}(C5,P)=limsup_{n,P_n→P}(1/n)log θ'(H_n(P_n))`,
   where `θ'(H)=max{<J,X>: X≽0, tr X=1, X_ij=0 on edges, X≥0}`.
   - Proved: `α≤θ'≤θ`; `C(C5,P)≤F_{θ'}(C5,P)≤λ(C5,P)`, hence exact uniform pin
     `F_{θ'}(C5,U)=log√5` by squeeze; **graph-level cohomomorphism monotonicity**
     of `θ'` proved by pushforward `Y=PXP^T` (fibers are cliques; trace and objective
     preserved; zeros on H-edges preserved); finite separation `θ'(H_5(U))=29.0018117
     <30=θ(H_5(U))` with exact `α=25`.
   - Not proved / failed: P1–P4 for `F_{θ'}` are not established (`θ'` is not shown to be
     a spectral point; concavity and tensor subadditivity are open); **G27 positive
     control fails** (`θ'(G27)=9=θ(G27)>7`); no asymptotic gap below λ at any
     non-uniform type. Exact missing lemma: uniform-in-n
     `θ'(H_n(P_n))≤exp(n(λ(P)−ε))` for some `P` (candidate `p*`), plus P2/additivity
     if one wants a spectral point. Phase-0 `F_pin=min(F_θ,F_Hf)` remains valid/pinned
     and monotone but the min does not inherit Vrana (P2) and is θ-dominated (W32.3).
5. **No spectral point with `f(C7)<θ(C7)` is produced.** The weighted-type route is
   explicitly restricted to the weighted-category statement; the C7 reduction remains
   broken as found in Phase 0.

## Ledger

| id | item | status | evidence |
| :--- | :--- | :--- | :--- |
| V1 | strict C5 type gap ⇒ new spectral point on `C5[q]` (weighted category) | **proved** | `submission.md` §1 |
| V2 | strict C5 type gap ⇒ `Θ(C7)<θ(C7)` or spectral point on C7 | **NOT valid / open** | `submission.md` §1; Phase-0 audit; W32.3 |
| V3 | `C=min_f F_f` is not a P1–P4 refinement; minimizers cross | **proved/illustrated** | `outputs/01_vrana_obstruction.json` |
| T1 | all 120 exact types n≤4: `α=θ=θ'`, finite deficits | **verified** | `outputs/02_small_types_n4.json` |
| T2 | named n=5,6 types; θ'<θ at n=5 uniform | **verified (SCS stable; α exact)** | `outputs/03_named_types.json` |
| T3 | named n=7 types | **λ verified; α partial; θ not computed (wrap)** | `outputs/03b_named_n7.json`, `03c_n7_alpha.json` |
| C1 | new candidate `F_{θ'}` | **LIVE finite-level**, G27 gate fails, P1–P4/asymptotic gap open | `submission.md` §3 |
| C2 | `F_pin` (Phase 0) | valid upper/pin/monotone; fails P2/min and θ-dominated | Phase-0 dir; `submission.md` §3 |
| A1 | weighted-C5 gap as C7 strict upper bound | **obstruction (broken reduction, W32.3)** | `submission.md` §1 |

## Files

| file | purpose |
| :--- | :--- |
| `scripts/typelib.py` | type-class graphs, exact alpha MILP, full/θ' SDP, orbital θ/θ', Marton λ, fractional clique cover |
| `scripts/01_vrana_obstruction.py` | exact rank-7 G27 Haemers witness; θ/H_f crossing facts |
| `scripts/02_small_types_n4.py` | all exact n=2,3,4 C5 types: α,θ,θ',λ,χ̄_f, finite deficits |
| `scripts/03_named_types.py` | n=5 uniform, n=6 (2,1,1,1,1): λ, θ, θ', exact α |
| `scripts/03b_named_n7.py` | n=7 (2,2,1,1,1), (3,1,1,1,1): λ (CLARABEL+SCS); theta attempt recorded not completed |
| `scripts/03c_n7_alpha.py` | time-limited exact MILP for the two n=7 type alpha |
| `scripts/04_make_summary.py` | aggregate `outputs/summary.json` |
| `scripts/05_crosscheck_h5u.py` | full SDP cross-check of θ,θ' on H_5(U) |
| `outputs/01..03*.json`, `05_crosscheck_h5u.json`, `outputs/summary.json` | machine-readable results |

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_s_spectral/w1_weighted_type/scripts
for s in 01_vrana_obstruction.py 02_small_types_n4.py 03_named_types.py 03b_named_n7.py 03c_n7_alpha.py 04_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

`02` ~30 s; `03` ~2 min; `03b` is quick λ-only after wrap; `03c` uses 90 s
time-limited MILP. No `__pycache__` was created.

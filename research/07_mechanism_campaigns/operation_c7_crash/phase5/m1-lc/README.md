# OPERATION C₇ CRASH — Phase 5 · seat `m1-lc` (task-73): CS criterion, interaction decomposition, corrected

**Seat:** m1-lc · 2026-12-16 · anchor origin/main `4ab9c35` · wick, CPU only, no commits.  
**Status: CORRECTED after red-team5's audit.** The first version of this README claimed `E[r|X]=0` and `Var=2Var(h)+2⟨u,Ku⟩+Var(r)`; both are false. §0 retracts them; the corrected identity and conclusions below replace them.  
**Read:** PHASE5_BRIEF; PHASE4_SYNTHESIS; phase4/m1-lc README; phase3/m1-lc README; red-team5 message.  
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954. Tags [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. Erratum + corrected results

**Retracted [Refuted].** For `r:=a−h(X)−h(Y)+E`, `E_q[r|X]=E−(Kh)(x) ≠ 0` (not 0). Numerically at n=2 .60: max|Kh−E|=.2953 (Kh∈[.0628,.5952]); Cov(h(X),r)=Cov(h(Y),r)=−Kuu=−.04886; true Var_q(r)=.22652 (not .03108). The reported `Var(r)=Var−2Var(h)−2Kuu` was the residual of the false identity. The 'two-inequality' route `(I)+(II)` and its Var(r) column are withdrawn.

**Correct identity [Proved + verified].** Cov(u(X),r)=Cov(u(Y),r)=−Kuu, hence
   **Var_q(a) = 2Var_p(h) − 2⟨u,Ku⟩_p + Var_q(r)**,   `VE = 2Var_p(h)(1−ρ) + δ`,  with `ρ:=⟨u,Ku⟩/Var_p(h)`, `δ:=Var_q(r)−E_q(a)`.
Check: RHS equals Var to 3e−15 (n=2) / 8e−15 (n=5); at .60: 2(.09367)−2(.04886)+.22652=.31615=Var ✓. (This is just the covariance bookkeeping of `u(X)+u(Y)+r`, not an orthogonal ANOVA.)

**What survives (corrected).**
- **CS** (`2Var_p(h)² ≥ VE·⟨u,Ku⟩`, sufficient for Φ_n≥0=−(s²(log m)″) via Cauchy–Schwarz) ⇔ `δ ≤ 2Var_p(h)(1−ρ+ρ²)/ρ` for ρ∈(0,1] (equivalently `δ ≤ 2Var_p(h)·(1/ρ−1+ρ)`); since `(1−ρ)²≥0 ⇒ (1−ρ+ρ²)/ρ ≥ 1`, a **simple sufficient condition is `δ:=Var_q(r)−E_q(a) ≤ 2Var_p(h)`**, and its special case **`Var_q(r)≤E_q(a)` (δ≤0) implies CS** with no ρ condition.
   Proof of the special case: δ≤0 ⇒ VE≤2Var(h)(1−ρ) ⇒ VE·Kuu≤2Var(h)²ρ(1−ρ)≤2Var(h)². (No (II) needed.)
- **`δ≤2Var(h)` holds at every KKT point we have** (table below): n=2 rows δ=−.109/−.088/−.073 vs 2Var(h)=.192/.182/.187 (min 2Var(h)−δ=.261); n=3 u₁ 20 random KKT: min 2Var(h)−δ=.696; n=5 dir1 δ=−.098 vs .522, sparse500 δ=+.181 vs .609 (margin .429).
- **`Var_q(r)≤E` (δ≤0) now holds at n=2** only with margins E−Var(r)=.109/.088/.073 (not .236–.269), holds at dir1 (.098), and **FAILS at sparse500** (E−Var(r)=−.1807, not +.5258). So δ≤0 is not universal; δ≤2Var(h) is the surviving numeric sufficient condition.
- `ρ` numbers are unchanged (audit-confirmed): n=2 .3482/.4468/.5216; n=3 u₁ max .3752; dir1 .5603; sparse500 .5799. `ρ≤(√5−1)/2` is now only a numerical observation, no longer part of a proof route.

## 1. Corrected table (KKT points)

| point | s | E | Var_p(h) | ⟨u,Ku⟩ | ρ | Var_q(r) | δ=Var(r)−E | 2Var(h)−δ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| n=2 u₁ | .55496 | .38807 | .09585 | .03338 | .3482 | .27935 | −.10872 | .30042 |
| n=2 .58 | .58 | .32937 | .09103 | .04067 | .4468 | .24172 | −.08765 | .26971 |
| n=2 .60 | .60 | .29981 | .09367 | .04886 | .5216 | .22652 | −.07328 | .26062 |
| n=3 u₁ KKT (20) | .55496 | — | — | — | ≤.3752 | — | — | min .6956 |
| n=5 dir1 plateau | .60 | 1.02051 | .26108 | .14628 | .5603 | .92231 | −.09820 | .62036 |
| n=5 sparse500 plateau | .60 | .97540 | .30458 | .17662 | .5799 | 1.15604 | +.18065 | .42851 |

n=2 400-pt grid: max ρ=.52161, min(E−Var(r))=.07328 (at .60). n=5 plateau points are Phase-4 near-KKT points (on-support ≤2e−15; dual slack −7e−7/−2.4e−6). `Var_q(r)` column is exact: `Var−2Var(h)+2Kuu` (checked directly from r).

## 2. Stress tests (unchanged; KKT is essential)

CS ratio = 2Var_p(h)²/(VE·⟨u,Ku⟩), n=2:

| ensemble | u₁ fails | .58 fails | .60 fails | worst ratio |
|---|---:|---:|---:|---:|
| dense Dirichlet, 1000/s | 0 | 0 | 0 | 2.20 / 2.12 / 2.44 |
| sparse random (2–11 states), 1000/s | 95 | 76 | 62 | .0065 / .0251 / .0036 |
| sparse + ε·uniform (ε=1e−8..1e−2) | still fails | | | |

(I) δ≤0 fails sparse random 359/1000 at .58 (min E−Var(r)=−.250) and dense Dirichlet 5/500 (min −.036), and sparse500; (II) ρ≤.618 fails dense random (max ρ=1.066 at u₁). So no inequality here is a pure probabilistic statement; KKT/SONC is essential.

## 3. What remains / what was tried

- No proof of CS, δ≤2Var(h), Θ_n, Φ_n, or P1; no counterexample (T-LC-5/7 from Phase 4 stand).
- The corrected route is: `δ≤2Var(h) ⇒ CS ⇒ LC`; and `Θ_n≥0 ⇒ CS ⇒ LC` (`Θ⇒CS` since ⟨u,Ku⟩≤Var(h)). `Θ` is still the cleanest single sufficient condition.
- Why CS is hard: it is genuinely KKT-specific (§2); at n=2 all quantities are rational on both phases so an exact Sturm proof of CS (or δ≤2Var(h)) is in principle finite; not done (the Var(h) symbolic elimination was too slow in Phase 3).
- P1 (block saturation) remains the alternative all-n amplifier; second order automatic; no counterexample n≤7.

## 4. Repro

`/tmp/m1lc/p5_verify.py` (red-team5 identity check: Cov, Kh, Var(r)), `p5_verify2.py` (corrected n=5/n=3), `p5_probe1.py` (CS on random), `p5_probe2.py` (smoothing), `p5_probe5.py`, `p5_probe6.py` (grids).  
**Bottom line for the lead:** the Phase-5 ANOVA claim is retracted; the correct covariance identity is `Var_q(a)=2Var_p(h)−2⟨u,Ku⟩+Var_q(r)`; the valid new sufficient condition is `δ:=Var_q(r)−E_q(a)≤2Var_p(h) ⇒ CS ⇒ LC` (holds at all KKT points; δ≤0 fails at n=5 sparse500); no proof, no counterexample, no corridor move.

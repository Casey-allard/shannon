# c7-e-w3 — Phase 54: two-basis `g=α(−lnC)+β(1−C)≤φ`; LP dual/concave envelope; why `G<R_phi` and no pointwise lower bound can give `G>R_phi`

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-230`) |
| Phase-54 target | theory rigorous pointwise `g≤φ` proof/obstruction; LP dual/concave envelope; derive Rphi bound from g/Cauchy/target; positivity conditions; candidate αβ analysis; no overclaim |
| Status | `partial` — theory + high-resolution numerical/LP analysis; **no rigorous interval proof of `g≤φ`** (dense-grid evidence only). Candidate `α=−.8025,β=2.4934`: on 200001-pt grid + breakpoints/near endpoints, `φ−g>0` for `C<1`; interior minimum **`1.2435e−5` at `C≈.55062`**; at `C=1` equality0; near1 `φ~.5δln(4/δ)` dominates linear `g=(α+β)δ`; `β_max(α0)≈2.49342767` at `C≈.55061`, candidate β below by `2.77e−5` ⇒ feasible on grid, tangent-near boundary. **LP max-min-G optimum** on five known crystals: `α=−.80291589,β=2.49397998,t=.40986710`; candidate rounded gives `G(n9C1)=.40982594` vs lead-rounded LP `.409867`; both well below Rphi `.429682791`. **Correction:** true `Elog=ΣE[−lnC_i]=R2+target=1.969911415927`, not `Σ−ln(E C_i)` and not prior `.45707`; `α<0` and Elog≥Σ−lnEC imply using Jan/−lnEC **overestimates** G. **Obstruction/no-free-lunch:** for any pointwise `g≤φ`, `G=ΣE[g(C_i)]−target≤ΣE[φ(C_i)]−target=Rphi`; equality only if `g(C_i)=φ(C_i)` a.s. on supported states. Candidate touches only near C≈.5506 and is strict elsewhere, so `G<Rphi` on all five tested crystals (slacks `.019857,.092492,.175157,.129820,.135135`). Richer basis/concave minorant/interpolation can approach or at a given crystal equal Rphi tautologically, but **cannot give G>Rphi**; concave minorant strictly below φ where φ nonconcave. Candidate G stays positive on tested crystals (`G>0` conditions below) but is a weaker certificate; uniform positivity not proved. No new best/negative; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Pointwise candidate (`scripts/01_gphi_theory.py` → `outputs/01_gphi_theory.json`)

`φ(C)=min{H(q):Σq_i²=C}` as before; `g(C)=α(−lnC)+β(1−C)`, `α=−.8025,β=2.4934`.

For fixed α<0, feasibility is `β≤β_max(α)=inf_{C<1}[φ(C)−α(−lnC)]/(1−C)`. Dense 200001-pt grid plus breakpoints `C=1/m`, `m=1..7`, and near endpoints:
- `min_{C<1}(φ−g)=**1.24350e−5**` at `C≈.5506214` (refined local min `1.24350e−5` at `.5506229`);
- `C=1`: `φ=g=0`; near1 `φ(C)~.5(1−C)ln(4/(1−C))` dominates linear `g≈(α+β)(1−C)`, so margin→0+; at `C=1/7` margin `≈1.37030`;
- `β_max(α0)` on grid `≈2.493427671` at `C≈.5506086`; candidate β `.2.4934` is **below** by `2.767e−5`, so candidate is feasible on the grid and sits near the lower-boundary tangency. No violation found.
- **Not a rigorous proof:** finite dense-grid + local refinement is high-precision numerical evidence. φ is piecewise-smooth with square-root branches/kinks at `1/m`; a rigorous certificate needs interval arithmetic/derivative root isolation for each finite branch, or a proven inequality on subintervals; endpoints can be handled analytically. No claim of rigorous pointwise proof is made here. `φ` is not globally concave/convex (Phase47).

---

## 2. LP dual / optimum αβ / candidate status

Two variables, inequalities `α h(C_j)+β(1−C_j)≤φ(C_j)` (`h=−lnC`). Raw objectives `α`, `β`, `α+β` are **unbounded**: feasible ray `α→+∞,β→−cα` with `c≥max h/(1−C)=ln7/(6/7)=2.2703`; and `α→−∞,β→c|α|` with `c≤min h/(1−C)=1` (near C→1). So no meaningful unconstrained max/min of α/β; LP needs normalization or a bounded aggregate objective.

- **Maximize worst-case G** over five known crystals (`n9C1,n9bestR2,D171 witness A,D149 witness B,D149 base`), constraints on the dense grid. LP optimum (HiGHS): `α=−.80291589,β=2.49397998,t=.40986710` (worst G at n9C1); candidate `(−.8025,2.4934)` is the rounded/approximate version, giving `G(n9C1)=.40982594` (lead rounded LP value `.409867`). Candidate is close to LP optimum, not exactly it.
- LP dual: nonnegative weights μ on active C constraints; with 2 variables an extreme optimum is supported on ≤2 active constraints/tangent points (here near C≈.5506) plus data objective; dual gives upper bound on aggregate G. No dual certificate of a positive lower bound uniform across all crystals/all n; the LP only maximizes G for chosen finite crystal set.

---

## 3. Exact Elog correction and G vs Rphi

`Elog=Σ_i E[−ln C_i]=R2+target` exactly (since `R2=ΣE[−lnC_i]−target`). For n9C1: `R2=.261451487652`, `target=1.708459928276` ⇒ **`Elog=1.969911415927`** (lead correction `1.969911`), **not** `.45707`. The quantity `Σ−ln(E C_i)=R_J+target` is different; for the Phase28 EC list it is `1.9110895`, not `.45707`; any prior `.45707` is invalid/not the true Elog. Since `E[−lnC_i]≥−ln(E C_i)`, `Elog≥Σ−lnEC`; with `α<0`, `α Elog≤αΣ−lnEC`, so replacing true Elog by the Jan sum **overestimates** G. Correct:
```
Rphi=Σ E φ(C_i)−target,
G=α Elog+β B−target,   B=Σ(1−E C_i)=n−ΣE C_i,
Rphi−G=Σ E[φ(C_i)−g(C_i)]≥0.
```
Candidate results (EC arrays from prior Phase45–47/52 outputs):

| crystal | R2 | target | Elog | B | G candidate | Rphi | Rphi−G |
|---|---:|---:|---:|---:|---:|---:|---:|
| n9C1 | .261451488 | 1.708459928 | 1.969911416 | 1.483572543 | **.409825940** | .429682791 | .019856851 |
| n9bestR2 | .006290759 | 1.649547815 | 1.655838574 | 1.364521558 | .423939782 | .516431575 | .092491793 |
| D171 witness A | −.091654325 | 2.430890491 | 2.339236166 | 1.910706059 | .456026973 | .631184167 | .175157193 |
| D149 witness B | −.012314902 | 2.315123286 | 2.302808384 | 1.881585411 | .528418049 | .658238108 | .129820059 |
| D149 base | .040428934 | 2.263053644 | 2.303482577 | 1.860296191 | .526864110 | .661998980 | .135134870 |

With LP-opt weights, G values are `.40986710,.42404252,.45616226,.52855160,.52698503`; candidate and optimum both far below Rphi on every row. At n9C1 the slack `.019857` is the expected difference `E[φ−g]`; g touches φ near C≈.5506 and is strict at other observed conditional states. (The EC list are `E[C_i]` values, not individual conditional C states; summation of pointwise margins at EC values is only illustrative, not the true expectation decomposition.)

---

## 4. Rich basis/concave envelope: why no valid pointwise lower bound gives G>Rphi

**Pointwise inequality theorem:** for any functions g with `g(C)≤φ(C)` for all `C∈[1/7,1]`, and any crystal p,
```
G_g = Σ_i E[g(C_i)] − target ≤ Σ_i E[φ(C_i)] − target = Rphi.
```
Equality iff `g(C_i)=φ(C_i)` with probability1 over all supported conditional collision states. Thus **no valid pointwise lower bound can yield G>Rphi**; the best possible is equality. Candidate g is not φ: it is a two-dimensional tangent family; even the best choice cannot equal non-affine φ at all observed states. Numerically Rphi−G>0 (`.019857` at n9C1).
- Adding richer basis (hinges/piecewise-linear segments, powers C²,√ branches, or the concave minorant of φ) shrinks the gap (sup over all lower functions is φ itself) but cannot exceed Rphi; a concave minorant is strictly below φ on nonconcave regions (φ not concave), so equality only on contact intervals/states.
- Per-crystal interpolation: choosing a basis of bumps at every observed C state and interpolating φ makes G=Rphi exactly for that crystal—tautological, no positivity gain, and basis depends on crystal. No finite fixed basis is exact for all hitting crystals/all n; even an infinite/dense basis limit only reaches φ, i.e. Rphi. So the program "find a valid richer g with G>Rphi" is **impossible in principle**; prove positivity via g only by showing G_g>0, which is a weaker lower bound than Rphi.
- Candidate still useful: if one can prove `g≤φ` rigorously and `G_g>0` uniformly for all n/hitting planes, then `Rphi≥G_g>0`; candidate certifies G≈.4098–.4099 on tested crystals (positive), but not a uniform positivity proof. Deriving `G_g>0` requires upper control of target and Elog/B (`G=α Elog+βB−target`, α<0), i.e. bounds on R2/target/EC; none available uniformly. Cauchy/Jensen direction: `E[−lnC]≥−ln(E C)` gives a lower bound on Elog, which with α<0 gives an **upper** bound on αElog, not a lower bound on G; so that route cannot directly prove G>0 without other lower bounds on B/upper target. No obstruction to G>0 for tested crystals; no proof all-n. No new best/negative; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase54/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_gphi_theory.py` → `outputs/01_gphi_theory.json`, `outputs/01_run.log` | φ candidate dense-grid/local margin & β_max tangency, LP max-min-G optimum, exact Elog correction, G/Rphi/margins for five known crystals, pointwise-bound obstruction/rich-basis/concave-envelope/positivity theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase45–47 witness EC/target values, phase53 synthesis, phase54 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Candidate α−.8025,β2.4934 feasible on dense grid (min interior margin1.2435e−5 at C≈.55062; equality only at C=1; β below β_max by2.77e−5); rigorous interval proof incomplete | high-precision numerical evidence | §1; JSON |
| LP raw α/β unbounded; max-min-G optimum over five crystals α−.80291589,β2.49397998,t.40986710; candidate rounded near optimum (G .40982594 n9C1 vs .40986710 LP) | LP computation | §2; JSON |
| Elog=ΣE[−lnC_i]=R2+target=1.969911415927 for n9C1 (not .45707); α<0 means Jan/−lnEC overestimates G; G candidate n9C1 .40982594<Rphi .429682791 slack .01985685 | exact identity+arithmetic | §3; JSON |
| For any pointwise g≤φ, G≤Rphi; equality only g=φ a.s. on supported states; richer basis/concave minorant/interpolation cannot give G>Rphi; per-crystal interpolation tautological; candidate strict so G<Rphi on all tested crystals | proof/obstruction | §4 |
| Positivity conditions G>0 iff βB>(1−α)target−αR2; candidate G positive tested; uniform proof needs uniform control of Elog/B/target unavailable; no obstruction to tested positivity | theory/open | §4; blocker |
| Any Θ(C7) corridor movement | none | — |

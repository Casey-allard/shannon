# c7-e-w3 — Phase 48: H-periodic `q∈Δ343` theory; exact coset row law, convexity/smoothness/KKT, bounds vs crystal minima

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-212`) |
| Phase-48 target | theory H-periodic q∈Δ343, exact R_phi formula/cosets; convexity/concavity/smoothness; uniform/boundary KKT; lower bound/obstruction vs crystal minima; relation to n9 baseline; no overclaim |
| Status | `partial` — theory/identities completed. `p_q(x)=q_{Kx}/|H|`, `H=K⊥` size7^6=117649, quotient `F7^9/H≅F7^3` size **343**; every `q∈Δ343` gives a P9 face point (`Wp_q=θ^{-9}1`, `m=θ^{-9}` constant). **Convention correction:** the uniform crystal on `H` is **`q=δ_0` (point mass at zero syndrome)**, not `q=uniform(1/343)`. `q=δ0` recovers C1 baseline `Rphi=.429682791149`; `q=uniform` gives `p=uniform on all F7^9`, with computed `R2=Rphi=9ln7−target_full=**14.725263806**` (target_full `2.787927536`, E[a]=4.734427876, Zfull828.680231947) — NOT the crystal. Exact coset row law `K_x(x+d)=q_{s+Kd}W_d/Z0`, `Z0=|H|m=|H|θ^{-9}=2.4159773526` (verified for every syndrome; `q=δ0` reduces to D41 with targetD1.708459928; `q=uniform` gives uniform global). `φ` is not concave (Phase47); `C_i` are quadratic-over-linear in q; no convexity/global KKT sufficiency; boundary KKT one-sided conditions only. Bounds: `Rphi≥R2≥RJ`, `Rphi≥−target(q)`, `Rphi≤H−L≤.882103906`; no sharp positive lower bound or obstruction to `Rphi≤0`; crystal `.429682791149` remains tested n9 minimum. No q optimization/evaluation in this theory member (w1/w2/w4); no new best/negative; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. H-periodic family and convention (`scripts/01_coset_theory.py` → `outputs/01_coset_theory.json`)

`K` n9 dim3 hitting; `H=K⊥` size `7^6=117649`; quotient `G/H≅im K=F7^3` size343. `p_q(x)=q_{Kx}/|H|`, `q∈Δ343`.

- **Every q gives a P9 face point:** Fourier support of `p_q` is contained in `K`; every nonzero `k∈K` has a coordinate in `{3,4}` so `W` kills it; hence `Wp_q=θ^{-9}1` for all q and `m=p_q^TWp_q=θ^{-9}` is constant. H-periodic family is 342-dimensional inside P9 (vars117649, rank15625, dim102024).
- **`q=δ_0` (mass at zero syndrome) = uniform crystal** `p=1_H/|H|`, the D41 C1 baseline `R2=.261451487651,Rphi=.429682791149,RJ=.202629573138,Rfull=−.047144442521`.
- **`q=uniform=1/343` = uniform on all of F7^9**, not the crystal. Computed: `Zfull=Σ_box W_d=828.680231947`, `E[a]=4.734427876`,`target=2.787927536`; `C_i=1/7` all i ⇒ `Rphi=R2=9ln7−target=**14.725263806**`. So the brief phrase "uniform q recovers crystal `.429682791149`" is false under the usual quotient-uniform meaning; use `q=δ0` for the crystal and `q=uniform` for the global uniform face point.
- Other q are genuine mixtures of coset translates; all are valid P9 face points.

---

## 2. Exact coset row law

`p_y=q_{α(y)}/|H|`, `α(y)=Ky`. For current syndrome `s=α(x)` and offset `d∈{0,±1}^9`:
```
K_x(x+d) = p_{x+d} W_d / m = q_{s+Kd} W_d / (|H| m) = q_{s+Kd} W_d / Z0,
Z0 = |H| θ^{-9} = 7^6 θ^{-9} = 2.41597735261586.
```
Normalization holds because `Wp_q=θ^{-9}1`: for every syndrome s, `Σ_d W_d q_{s+Kd}=|H|θ^{-9}=Z0` (verified at the crystal: `Z_D=2.41597735261586`, D41). This is a **q-dependent random-walk kernel on the 343 syndromes**: transitions add `Kd` with weight `q_{new}W_d/Z0`.

- `q=δ0`: only `d` with `Kd=0` survive ⇒ D-trie D41; `E[a]=2.901287858`, `target=Ea ln1/u=1.708459928`, `Rphi=.429682791149`.
- `q=uniform`: q factor cancels ⇒ `K_x(x+d)=W_d/Zfull` independent of s, uniform global point.
- Sequential `C_i(q)` are computed from the prefix distribution of this kernel; `X` distribution `p_x=q_{Kx}/|H|`. `E[a]` (hence target `E[a]ln1/u`) is q-dependent in general, while `m=θ^{-9}` is constant. `Rphi(q)=Σ_iEφ(C_i(q))−target(q)` is the exact evaluator formula.

---

## 3. Convexity/concavity/smoothness and KKT

- `p_q` and row kernel are **linear** in q; prefix probabilities are linear/quadratic polynomials in q; each conditional collision `C_i` is a ratio of quadratic-over-linear (normalized prefix) functions in q. `Rphi` is a sum of expectations of `φ(C_i(q))` minus `target(q)`.
- `φ` is continuous piecewise smooth with square-root branches and is **not concave** (Phase47: second differences both signs); `−lnC`/`−lnEC` are convex in C, but C is nonlinear in q and E over X also q-dependent. **No global convexity, concavity, or smoothness proof for Rphi(q)**; it is non-smooth at φ branch breakpoints/where conditional support changes, may have nonconvex landscape and multiple local minima.
- **KKT on simplex Δ343:** at a minimizer, for active positive coordinates `q_s>0`, `∂Rphi/∂q_s=λ` (stationarity); for `q_s=0`, one-sided `∂Rphi/∂q_s≥λ` (adding mass cannot lower first order); complementary slackness. Boundary derivatives are one-sided, C_i piecewise; gradients can be nonsmooth. `q=δ0` is a simplex vertex (boundary); `q=uniform` is interior. SLSQP/projected-gradient multipliers/gaps are diagnostics, **not proof of global minimum**; no convexity sufficiency. Phase31 same-K coset mixtures had interiors above vertex (empirical local min of δ0 for that K), not global proof.

---

## 4. Lower bounds/obstruction vs crystal minima; relation to n9 baseline

- `Rphi(q)≥R2(q)≥RJ(q)` (φ≥−lnC pointwise); `Rphi(q)≤H−L=H(p_q)−9lnθ≤6ln7−9lnθ=.882103906` (since `H(p_q)=6ln7−H(q)` and entropy of q≥0); `φ≥0` gives trivial `Rphi(q)≥−target(q)` (roughly −1.7 at δ0, −2.79 at uniform q). No sharper q-independent positive lower bound known.
- `Rphi(q)≤0` would require `Σ_iEφ(C_i(q))≤target(q)`; q=δ0 has sum `=Rphi+target=2.138142719` vs target1.708459928 (margin .429682791); uniform q huge positive. Since target(q) and collision sequence vary with q, **no obstruction theorem and no counterexample** to a lower value/negative; q landscape nonconvex; search needed (w1/w2/w4).
- n9 crystal baseline `Rphi=.429682791149` (δ0 at C1 plane) remains the lowest tested n9 Rphi; other q may in principle lower it, but Phase31 coset-mixture experiments raised it, and no q search/evaluation is performed in this theory member. No inflated claim; no invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase48/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_coset_theory.py` → `outputs/01_coset_theory.json`, `outputs/01_run.log` | C1 plane D41/δ0 target, full-box Z/Ea/target and uniform-q R2=Rphi; H-periodic face proof, coset row law, convexity/smoothness/KKT/bounds theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase47 synthesis, phase29/31/47 Rphi-min values, phase48 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| H-periodic family q∈Δ343; all q give P9 face (`Wp_q=θ^{-9}1`, m constant); δ0=uniform crystal, uniform q=uniform global with R2=Rphi14.725263806 | proof + exact computation | §1; JSON |
| Exact row law K_x(x+d)=q_{s+Kd}W_d/Z0, Z0=|H|θ^{-9}=2.41597735261586; δ0→D41 target1.708459928, uniform→global; m constant, Ea/target q-dependent | derivation + numeric normalization | §2 |
| Rphi(q) nonconvex/nonsmooth in general (φ not concave, C quadratic-over-linear, q-dependent expectations); boundary KKT one-sided conditions only, no global sufficiency | theory | §3 |
| Bounds Rphi≥R2≥RJ, Rphi≥−target(q), Rphi≤H−L≤.882103906; no sharp positive lower bound/obstruction; crystal .429682791149 lowest tested n9, q search open | theory/open | §4; blocker |
| q optimization minima/negative | **OPEN**, w1/w2/w4 | §4; blocker |
| Any Θ(C7) corridor movement | none | — |

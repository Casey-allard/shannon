# c7-e-w4 — Phase 11: target M(p) refuted at uniform global minimizers; M table and h1 comparison

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 11; same roster) |
| Target | `M(p)=Σ_x p_x h_bin(p_x/m_n) − nΛ_n ln(1/s)` and `c_p=M/n` for all candidates; check `M>0`; compare `h_1(t)=−t ln t`; global search on true floors |
| Status | **TARGET FALSE — refuted for every c>0 at exact uniform global minimizers at s=u1 for all n≥2.** `M_bin(u1, uniform n=2)=−.086832451`, `n=3 −.590250355`, `n=4 −1.039214211`; `c_p→−.3097697` as n→∞ (h_bin(r_n)/n→0). Also negative at uniform n=4/5 K^⊥ and H×H n=6, and at nonuniform p1^4 (n=4, M=−.022906638). This does **not** refute the true `H−L` gap or TRMI: uniform n=3 has `H−L=2.239944784>0` and Δ=.74665. Binary-h conditional-entropy lower bound is too weak to prove any positive c. EOH out of scope; corridor unchanged. |

## 1. Main result: M_bin ≤ 0 at exact global minimizers

At `s=u1`, every `p∈P_n=ker R_n∩Δ` is an exact global minimizer with
`m_n=θ^{-n}`. The uniform distribution `p=1/7^n` is in `P_n` for all n. For it
`r=p/m=(θ/7)^n=1/(1+2u1)^n`, `E=n·2u1/(1+2u1)`, so
`M_bin = h_bin(r) − n[2u1/(1+2u1)]ln(1/u1)`.
`scripts/02_M_counterexamples.py` gives (exact global at u1):
| point | n | support | r=p/m | E | h_bin(r) | E ln(1/u1) | M_bin | c=M/n |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform n1 | 1 | 7 | .473952 | .526050 | .692? | .309770 | +.382019891 | +.382019891 |
| **uniform n2** | 2 | 49 | .224631 | 1.05210 | .5327 | .6195 | **−.086832451** | −.043416226 |
| **uniform n3** | 3 | 343 | .106464 | 1.57815 | .3461 | .9295 | **−.590250355** | −.196750118 |
| **uniform n4** | 4 | 2401 | .050459 | 2.10420 | .2046 | 1.2392 | **−1.039214211** | −.259803553 |
| uniform n5 | 5 | 16807 | .023915 | 2.63025 | .1189 | 1.5486 | −1.435940525 | −.287188105 |
| uniform n6 | 6 | 117649 | .011335 | 3.15630 | .0647 | 1.8581 | −1.796570127 | −.299428355 |
| uniform n8 | 8 | 5764801 | .002546 | 4.20840 | .0175 | 2.4779 | −2.460406511 | −.307550814 |
| **uniform limit** | n→∞ | — | →0 | — | h/n→0 | — | — | **→ −.309769726** |
Thus for **every n≥2 the uniform global minimizer has M_bin<0**; no positive
constant c can satisfy `M≥c n`, and the proposed target is FALSE. (n1 uniform
has M=+.38202, so n=1 is exceptional.) Also:
| other exact global points at u1 | n | M_bin | c |
|---|---:|---:|---:|
| K^⊥ n=4 (K=343, uniform subgroup) | 4 | −.40453350 | −.10113337 |
| K^⊥ n=5 (K=2401) | 5 | −.97400924 | −.19480185 |
| H×H direct sum n=6 | 6 | −.21307754 | −.03551292 |
| **p1^4 (nonuniform product)** | 4 | **−.022906638** | **−.005726659** |

The p1^4 negative row shows the failure is not confined to uniform-on-support
distributions. All these points are exact global minimizers at u1 (`m=θ^{-n}`,
`p∈ker R_n∩Δ`). The negative margins are large (except p1^4, still robustly
negative by direct computation).

**What is NOT refuted:** the true entropy gap `H(p)−L_n` and TRMI. For uniform
u1 n=3, `H=ln343=5.837730`, `L=3lnθ=3.597786`, so `H−L=2.239944784>0`,
`c=(H−L)/n=.74665`; `M_bin=−.59025` is only the binary-entropy lower bound on
`H(Y|X)`, and `H(Y|X)=H−L+E ln(1/u1)` is much larger than `Σp h_bin(r)` there.
So the phase-10 target `M>0` was too strong; the true weak floors remain open
and unrefuted.

## 2. Full M table (`outputs/M_table.json`)

36 window rows (plus outside crystals) computed: H, H×H, K^⊥ n=4,n=5, p1,p2,
p1⊗p1,p1⊗p2,p2⊗p2,p1^3,p1^2⊗p2,uniform n=1..3 at u1 and s=.6, n1 exact window,
n2 exact window, n3 p*, refined .56–.59, S62,S65,pH s=.60, n4 S20², plus
outside n2 crystals. **29/36 window rows have M_bin>0; 7 have M_bin≤0**
(uniform n2/n3 at u1, uniform n2/n3 at s=.6 stationary reference, K^⊥ n4,n5,
H×H). Positive-point minimum:
* **min positive c over all positive rows: `.013957156` at p1^2⊗p2 (n=4,u1)**
  — nonuniform; next p2⊗p2 `.031352168`, H `.039151954` (uniform),
  p1^3 `.046665622`, pH `.049988738`, n4 S20² `.056854204`, refined .57
  `.062721271`, p1⊗p2 `.065911833`, p* `.067033763`.
* **min positive c over nonuniform points: `.013957156`** (same p1^2⊗p2).
* **most negative c: uniform n3 u1 −.196750118** in the 36-row table; extended
  uniform n→∞ limit −.309769726.
* H (the former tightest point): M_bin=+.11745586, c=.039151954; p* M_bin?
  c=.067033763; S62/S65/pH etc positive.
* Outside n2 crystals: M_bin negative (global candidates outside window); s=1
  codes M=0-ish; included for reference.

### h_1 vs h_bin (task 3)
`h_1(t)=−t ln t` is strictly weaker: at H, `Σp h_1(p/m)=.21912951` vs
`Σp h_bin(p/m)=.56749291`; `M_h1(H)=−.23090754<0`. Across the 36 window rows,
**M_h1 fails at 24/36** (all except n1 branch/H/(nonuniform small supports where
r≤1/2?); list in `M_table.json["M_h1_fails"]`). Main target binary h is correct;
h1 fails already at H and cannot be used.

## 3. Global search / remaining weak-floor check (task 2)

No new counterexample to the **true** weak floors (`H−L`, entropy-gap
`H≥L_n+c n`, collision/PZ, TRMI) was found: Phase-8/9/10 searches (n2
multistart .5552–.6, n3 targeted/random multistart, structured subgroup/products)
all have positive `H−L`, gap17, gap23, PZ margins; all known window candidates
pass. The refuted M target itself is settled negatively by exact uniform/u1
global minimizers above; no new long run was made. No exact rational
counterexample to the true floors; no finite-only Θ claim; EOH out of scope.

## 4. Missing lemma / status

* **Refuted target:** `Σp h_bin(p/m) ≥ nΛ ln(1/s)+c n` for all window global
  minimizers and some c>0 — false at uniform n≥2 at u1 (and p1^4); c must be
  ≤lim −.30977... if uniform n→∞ included, so no positive c.
* **Still open true floors:** `H(p)≥L_n+c n` (any c>0), `H≥(17/16)L_n`,
  collision/PZ `q_x≤m^{1/16}`, TRMI(beta>0). All known window candidates pass;
  no certified-global violation; uniform n3 has H−L=2.239944784>0.
* **Proof gap:** need a sharper lower bound on full `H(Y|X)` (refinement gap
  beyond binary-h), or a genuinely nonlinear entropy/collision theorem; binary-h
  reduction is not viable.

## 5. Artifacts

* `scripts/01_M_table.py` → `outputs/M_table.json`, `outputs/M_table.log`
* `scripts/02_M_counterexamples.py` → `outputs/M_counterexamples.json`, `.log`
Read-only inputs: phase0/1/5/6/7 outputs, prior briefs/syntheses. Only this
member dir written; no pycache; no git.

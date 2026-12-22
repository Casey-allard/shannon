# Phase 54 / Pod S / c7-s-w2 — exact φ7(C), concavity/cusps, valid lower bounds

**Write scope:** this directory only (`runs/phase54/pod_s_spectral/w2_envelope_theory/`).
No git/installs/pycache/other-pod writes.

## Exact φ7(C) (support m=1..7)

For C∈[1/m,1/(m−1)] (m=2..7), the minimizing law of H(p) at collision C uses
support m with **m−1 equal large probabilities and one small**:
```
d = sqrt((mC−1)/(m−1))
b = (1+d)/m     (multiplicity m−1)
a = (1−(m−1)d)/m
φ(C)= −(m−1)b ln b − a ln a
```
At C=1: φ=0.  At C=1/m both a=b=1/m, φ=ln m.  Verified against brute minimum
over all m=2..7,k=1..m−1 candidates on 1201-point grid: max abs error
**6.66e−16**.  Binary (m=2, C∈[1/2,1]) is H2((1+√(2C−1))/2), curved.

## Derivative / concavity / cusps

- Lagrange/envelope:
  **φ'(C)=−ln(b/a)/(2(b−a))**.  At C=1/m right limit **−m/2**; as
  C→1/(m−1)^−, a→0, derivative→**−∞**.  Formula vs finite diff max err
  3.2e−8 (interior).
- On each open branch (1/m,1/(m−1)): **φ strictly concave** (interior second
  differences negative: m=2 −0.67..−247, m=3 −6.57..−489, ..., m=7
  −150..−1376; see JSON).
- At cusps C=1/m (m=2..6): left derivative −∞, right derivative −m/2:
  **upward derivative jump, convex kink**.  Therefore **φ is NOT globally
  concave**; it is piecewise strictly concave with convex upward cusps.

## Valid lower bounds — and tangent correction

For any b(C)≤φ(C) on [1/7,1], Σ_i E[b(C_i)]−target ≤ Rphi.  Important:
at smooth points of a concave branch, the tangent line lies **above** φ
(φ(C)≤φ(C0)+φ'(C0)(C−C0)); it is **not a valid lower bound**.  Lead/w4 confirm
tangents overshoot (e.g. candidate at C0=1/3 gives margin −94.34; other tangents
overshoot); no tangent/chord gave a valid bound >Rphi.
Valid lower bounds:
- **Rényi collision:** φ(C)≥−ln C; worst margin w4 −.025739 (indeed our selected
  n12 negative-R2 D171 gives margin −.091654, equal to its R2).
- **linear:** φ(C)≥1−C; w4 worst −.570053 (our selected margins negative).
- **C² invalid** (not a lower bound; min φ−C²=−1 at C=1).
- **lnC invalid/not positive** (lnC≤0).
- **Cusp lower support lines:** through (1/m,ln m) with slope s_m chosen from
  right secants; numerically valid (min line−φ margin ≈0/−8e−5).  Slopes:
  m2 −1.3863, m3 −2.4325, m4 −3.4516, m5 −4.4629, m6 −5.4671, m7 −6.4716.
- **Branch chords:** chord between branch endpoints (1/m,ln m) and
  (1/(m−1),ln(m−1)) lies below φ on that branch (strict concavity); chords only
  valid on their branch interval.

The pointwise max of valid bounds (0,1−C,−lnC,cusp lines) is valid; on our five
selected crystals it gives margins .22–.70 (below actual Rphi .43–.86).  Across
the wider known set w4 found **no valid scalar bound > Rphi**; worst scalar
margins: −lnC −.025739, 1−C −.570053, C² invalid, lnC −8.51.  w3 4-basis LP
rho=.416840955 < C1 Rphi=.429682 (positive all known, below φ); two-basis
.409867.  So scalar pointwise/convex-envelope relaxations cap below actual Rphi
and cannot certify positivity uniformly.

## Selected-crystal margins (`01_phi_theory.json`)

Rphi_true validated vs known values: n9 bestRphi .429682791149, D141 .569253308209,
n12 negative-R2 D171 .631184166760, n15 product .726530195490, n18 n9phi²
.859365582298.  Rényi margins: .261451 (=R2), .341589=R2, −.091654=R2(negative!),
.433406=R2, .522903=R2.  1−C margins: −.224887,−.298725,−.520184,−.340753,
−.449775.  cusp-max margins (positive): .352194,.465897,.222937,.594290,
.704389.  Full values in JSON.

## Proof-route discussion / caveats
Pointwise bounds b(C) alone lose the joint/EC-distribution structure; at
negative-R2 D171 every simple Rényi/linear scalar bound goes negative, while
actual Rphi stays positive; cusp-max improves on selected but remains below Rphi
and w4 reports no valid scalar bound >Rphi.  Needed: constraints on joint
distribution of (C_1,...,C_n)/potential/multilevel entropy inequalities rather
than a single scalar b(C).  No all-n proof; no finite-only Theta(C7) claim; all
numeric double; no exact rational certificate.

## Files
- `scripts/01_phi_theory.py`
- `outputs/01_phi_theory.json`, `02_summary.json`, `run.log`

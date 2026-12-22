# Phase 54 submission — exact φ7, concavity/cusp analysis, lower bounds

**Worker:** c7-s-w2 (task-231, tree-6be26c8968d658d3).

## Exact φ
For C∈[1/m,1/(m−1)], m=2..7: d=sqrt((mC−1)/(m−1)), b=(1+d)/m,
a=(1−(m−1)d)/m, φ(C)=−(m−1)b ln b−a ln a; φ(1)=0.  Min law has m−1 equal
large b and one small a.  Verified over all m,k candidates: max abs err
6.66e−16 (1201 grid).  Binary H2 for m2; curved.

## Derivative/concavity/cusps
φ'(C)=−ln(b/a)/(2(b−a)); at C=1/m right limit −m/2; as C→1/(m−1)^− →−∞.
Strictly concave on each open branch (second diffs negative; m2 −.67..−247,
m3 −6.57..−489, m7 −150..−1376).  At cusps C=1/m: left derivative −∞, right
−m/2 ⇒ upward jump/convex kink.  **φ not globally concave**; piecewise concave
with upward cusps.  Smooth tangent lines are above graph (upper bounds), NOT
valid lower bounds; w4 tangents overshoot except candidate1/3 margin−94.34.

## Valid lower bounds
Rényi φ≥−lnC; φ≥1−C; C² invalid (min φ−C²=−1); lnC invalid.  Cusp lower lines
slopes m2..7 = −1.3863,−2.4325,−3.4516,−4.4629,−5.4671,−6.4716 (valid; margins≈0);
branch chords valid on each branch.  Pointwise max valid but margins .22–.70 on
selected crystals, below Rphi .43–.86.  Wider w4: no valid scalar bound >Rphi
(worst −lnC −.025739,1−C −.570053,C² invalid,lnC −8.51).  w3 4-basis LP
rho=.416840955<C1Rphi.429682; 2-basis .409867.

## Margins selected
Rphi_true validated: n9 .429682791149,D141 .569253308209,n12negR2 .631184166760,
n15prod .726530195490,n18n9phi² .859365582298. Rényi margins equal R2:
.261451,.341589,−.091654(negative),.433406,.522903.  1−C margins negative
−.224887,−.298725,−.520184,−.340753,−.449775.  cusp-max positive
.352194,.465897,.222937,.594290,.704389.

## Proof route/caveats
Pointwise b(C) loses joint EC-distribution structure; negative-R2 D171 kills
Rényi/linear while actual Rphi positive; no scalar bound >Rphi found (w4).  Need
joint/potential/multilevel constraints; no all-n proof; no finite-only Theta(C7)
claim; all numeric double; no exact rational certificate.

## Files
- `scripts/01_phi_theory.py`
- `outputs/01_phi_theory.json`, `02_summary.json`, `run.log`

# c7-e-w4 — Phase 24: wider P2 B1 search; explicit formula; no rigorous certificate

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 24; same roster) |
| Target | prove/find counterexample `B1=Σ_i(1−E C_i)−target=2−E C_1−E C_2−E[a]ln(1/u1)≥0` on P2; explicit denominators, SOS/interval certificate or rigorous lower bound/dual |
| Status | **No counterexample (old min .178777 improved to .171582642; still >0); no rigorous SOS/interval certificate or rigorous positive lower bound.** p2 remains numeric min B2=.2261146694 / R_J=.2346965315 (B1=.1810922014); p1² B1=.3048044383; uniform .6544726661. 800 LP vertices/300 mixtures/rays all B1>0; min B1=.1715826416 at V125 (support25), whose B2=.256550 >p2. EOH out of scope; corridor unchanged. |

## 1. Explicit formula / denominator structure on P2

On P2 `m=θ^{-2}` (`W_{u1}^{⊗2}p=θ^{-2}1`), so
`q(x,y)=p_xp_yW_xyθ²`, `K_x(y)=p_yW_xyθ²`.
Coordinate-1 collision `C1(x)=Σ_{y1}(Σ_{y2}K_x(y1,y2))²`,
`E C1=Σ_xp_xC1(x)`.
Coordinate-2 prefix mass `M_x(y1)=Σ_{y2}K_x(y1,y2)`,
`C2(x,y1)=Σ_{y2}(K_x(y1,y2)/M_x(y1))²`,
`E C2=Σ_{x,y1}p_xM_x(y1)C2(x,y1)`.
`E[a]=θ²Σ_{x,y}p_xp_yW_xy a(x,y)` and
`B1=2−E C1−E C2−E[a]ln(1/u1)`.
EC_i are rational in `(p,u1)` with denominators powers of `θ²`, and prefix
masses `M_x(y1)`; target is linear in the rational E[a] times
`ln(1/u1)` (transcendental constant but interval-enclosable). Clearing positive
denominators would leave a polynomial/nonnegative-on-P2 inequality with a
coefficient involving ln(1/u1). **No SOS/Handelman/Lasserre Gram or interval
B&B certificate was constructed; no rigorous positive lower bound or dual
certificate was obtained.** `scripts/01_B1_search.py`, `outputs/B1_search.json`.

## 2. Verified values and B1≤B2≤R_J

| point | support | E C_i | z_i | B1 | B2 | R_J | B1≤B2≤R_J |
|---|---:|---|---:|---:|---:|---:|---|
| **p2** | 21 | [.73972229,.85066665] | [.26027771,.14933335] | **.1810922014** | .2261146694 | .2346965315 | yes |
| p1² | 25 | [.70973728,.70973728] | [.29026272,.29026272] | **.3048044383** | .3890568830 | .4099998068 | yes |
| uniform | 49 | [.36299394,.36299394] | [.63700606,.63700606] | **.6544726661** | 1.0602493856 | 1.4071988216 | yes |

All 800 new LP vertices satisfy B1≤B2≤R_J (checked). p2 B1 matches lead
`.18109220`; p1² `.30480444`; uniform `.65447267`.

## 3. Wider P2 search (numeric/lab; not exhaustive)

* **800 distinct random-objective LP vertices** of P2 (49 variables, 48
  real/imag active Fourier equality rows + sum). Support histogram: 21:1,
  22:4, 23:35, 24:130, 25:630. Min B1 **.171582641566 at V125** (support25;
  B2=.256550332, R_J=.287515917 >p2 values). This improves the previous min
  `.17877708` but remains positive; 5 vertices have B1≤p2 B1. No B1≤0.
* **300 random convex mixtures** of vertices: min B1 **.248581728** (M213);
  all positive and above min vertex.
* **Rays** `(1−t)p2+tV` toward 20 random vertices for t∈{.01,.05,.1,.25}:
  min B1 `.186241073` (rayV19_t.01); all above p2 B1; no negative.
* B1 minimizer V125 is **not** a B2/R_J minimum: p2 remains min B2/R_J
  among sampled points (.2261147/.2346965 vs V125 .2565503/.2875159).
  No below-p2 or negative B2/R_J/B1 point found.

## 4. Certificate / proof status (honest)

No rigorous proof that B1≥0 on P2, and no certified counterexample. The best
sampled values are recorded only numerically. A rigorous lower bound would
need either:
(i) an exact rational/algebraic evaluation with a verified positive lower
bound (e.g. interval arithmetic in Q(u1)); or
(ii) clearing denominators and an SOS/Handelman certificate for the resulting
inequality on P2, or an interval B&B over the 24-dimensional affine face.
Neither was achieved; no Farkas dual/separation is available because no
certificate SDP/LP was solved. Vertex enumeration is not exhaustive (random
objective LP sampling; 800 vertices found), and concavity of B1 on P2 is not
proved (100s of random mixtures only observed above vertices). The known
failures B1<0 at H n3/H×H do not apply to P2 and do not refute P2 positivity.
No unconditional Θ claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_B1_search.py` → `outputs/B1_search.json`, `outputs/B1_search.log`
Read-only inputs: phase-6 u1 product arrays, phase-23 P2 values, prior briefs.
Only this member dir written; no pycache; no git.

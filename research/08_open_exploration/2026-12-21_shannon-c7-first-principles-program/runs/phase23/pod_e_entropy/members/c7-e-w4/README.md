# c7-e-w4 — Phase 23: P2 R_J/B2 scan and certificate attempt (no rigorous global certificate)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 23; same roster) |
| Target | exact/analytic positivity of R_J or B2 on n=2 u1 face P2 (dim24); verify p2/p1²/uniform; enumerate LP vertices/mixtures; SOS/interval certificate attempt |
| Status | **No counterexample; no rigorous global SOS/interval certificate obtained.** p2 remains numerical min R_J=.2346965315 / B2=.2261146694; p1² .4099998068/.3890568830; uniform 1.4071988216/1.0602493856. p2 is rediscovered as a P2 LP vertex (`LPvertex108`); among 150 random LP vertices it is the minimum R_J and B2; 100 mixtures and local rays all above p2. New observation: **linear B1=Σz−target>0 on all 250 P2 LP/mixture samples** (min .178777 >0); if provable on P2 it would imply B2≥B1>0; unproved. EOH out of scope; corridor unchanged. |

## 1. Exact expressions / evaluator on P2

On P2, `m=θ^{-2}` is constant, `q(x,y)=p_xp_yW_xy θ²`, `K_x(y)=p_yW_xy θ²`.
For coordinate 1:
`C1(x)=Σ_{y1}(Σ_{y2}K_x(y1,y2))²`, `E C1=Σ_x p_x C1(x)`.
For coordinate 2, prefix mass `M_x(y1)=Σ_{y2}K_x(y1,y2)` and
`C2(x,y1)=Σ_{y2}(K_x(y1,y2)/M_x(y1))²`, `E C2=Σ_{x,y1}p_xM_x(y1)C2(x,y1)`.
`E[a]=m^{-1}Σ_{x,y}p_xp_yW_xy a(x,y)` (rational in p,u1), target
`=E[a]ln(1/u1)`. `z_i=1−E C_i`,
`B2=Σ_i(z_i+z_i²/2)−target`, `R_J=Σ_i−ln(E C_i)−target`.
All EC_i are rational in `(p,u1)`; denominators are powers of m and prefix masses
plus θ; p∈P2 is defined by 49 positivity/sum conditions and box-character
vanishing (`p̂(ξ)=0` for active `ξ∈{0,±1,±2}²\{0}`). `scripts/01_p2_scan.py`.
No exact algebraic/rational interval evaluation was completed; values below are
IEEE double/numeric-lab (labeled).

## 2. Known points verified

| point | support | E C_i | z_i | B1 | R_J | B2 | R2 (phase22) |
|---|---:|---|---:|---:|---:|---:|---:|
| **p2** | 21 | [.73972229,.85066665] | [.26027771,.14933335] | **.18109220** | **.2346965315** | **.2261146694** | .311468746 |
| p1² | 25 | [.70973728,.70973728] | [.29026272,.29026272] | .30480444 | .4099998068 | .3890568830 | .52792605 |
| uniform | 49 | [.36299394,.36299394] | [.63700606,.63700606] | .65447267 | 1.4071988216 | 1.0602493856 | 1.4071988216 |

p2 EC/E_C2/Var match Phase-22; p1² B2=.38905688=2×p1 B2=.19452844;
uniform B2=1.06024939=2×n1 B2=.530125 approx. p2 energy in P2:
m=.090851972282, E[a]=.3880682115, target=.2285188583. p2 is the known
nonlinear vertex support21 (phase0 n2 minimizer); random LP at objective found
it again as `LPvertex108` with identical R_J/B2 to 1e−16 (within float).

## 3. P2 LP vertex / mixture / ray search

* Active constraints for P2: 48 real/imag Fourier rows + sum; 49 variables.
  150 distinct random-objective LP vertices found (`p2_scan.json`).
  Min R_J = **.2346965315** at `LPvertex108` (=p2); min B2=.2261146694 same
  point. No vertex below p2 or ≤0.
* 100 random convex mixtures of LP vertices: min R_J `.55902738`,
  min B2 `.50471093`; all above p2. (Vertex sampling is not exhaustive; LP
  objective sampling can miss vertices.)
* Local rays `(1−t)p2+tq` toward p1², uniform, and 10 LP vertices at
  t=.01,.05,.1: min R_J `.24425550`, min B2 `.23492789` (both above p2);
  no below-p2 direction found.
* **New observation:** linear upper-simplex Taylor bound `B1=Σ_i z_i−target`
  is positive at all 150 vertices and 100 mixtures: min `.17877708`
  (`LPvertex83`), mix min `.35418079`; p2 B1 `.18109220`. If one could prove
  `B1≥0` on P2, then since B2=B1+½Σz_i² it would immediately imply B2>0 and
  R_J≥B2>0. This looks like a simpler potential P2 lemma than B2, but **no
  proof was obtained** (B1 is the linear −ln lower bound; known to fail at H n3
  and H×H, so any proof must use n=2 P2 structure).

## 4. SOS/interval certificate attempt — honest status

* **Not achieved:** no rigorous global lower bound on B2 or R_J over P2, no
  SOS/Handelman/Lasserre certificate, no interval branch-and-bound proof, no
  exact rational/algebraic certificate. Therefore no claim that p2 is the
  exact global minimum; only numerical evidence from the sampled vertices,
  mixtures and local rays.
* **Explicit formulas/denominators** for EC_i, target, B2 are given in §1
  (rational in p and u1 on P2, m=θ^-2 constant). A certificate would need
  either (i) a nonnegative polynomial/SOS or Handelman representation of
  B2−τ on the polytope P2 after clearing positive denominators, or (ii) an
  interval B&B subdivision of the 24-dimensional affine face. Neither was
  constructed; naive degree-2/SOS on P2 was not assembled.
* **Obstructions:** the objective contains −ln(E C_i); B2 is a quadratic
  polynomial in `EC_i` (equivalently rational in p with m constant) but EC_i
  denominators and prefix-mass rational terms are degree≥?; the linear B1
  already fails for n3 smooth boundary but appears positive on P2 samples.
  The n2 face has at least the nonlinear p2 vertex and p1² etc; convexity/
  concavity of B2 along mixtures is not established (mixtures increased in
  100 samples, which hints at concavity-like behavior but is not proof).
* No exact rational p2 coordinates in Q(u1) were certified; the p2 array used
  is the stored phase-0 numeric minimizer (verified for face/KKT/energy to
  floating precision). Any rigorous certificate would need exact membership
  in Q(u1) or rational interval enclosures.

## 5. Status / missing lemma

No counterexample to R_J/B2 positivity on P2. Numerical min remains at p2
(R_J `.2346965315`, B2 `.2261146694`); p1² .410/.389; uniform 1.407/1.060;
min P2 LP vertex B1 `.178777`. A rigorous proof that B1≥0 (or B2>0/R_J>0)
on P2 is missing; no SOS/interval certificate; no unconditional Θ claim; EOH
out of scope; corridor unchanged.

## 6. Artifacts

* `scripts/01_p2_scan.py` → `outputs/p2_scan.json`, `outputs/p2_scan.log`
Read-only inputs: phase-6 u1 product arrays, phase-22 moments table, prior
briefs/syntheses. Only this member dir written; no pycache; no git.

# BLOCKER (Phase 23) — n2 P2: p2 exact values and best sampled; no below-p2/negative; B1 positive on P2 samples; exact global proof open

**Task:** `task-138` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Result

**No P2 point below p2 or negative R_J/B2 found; p2 remains best sampled and
optimized point on n2 u1 face P2 (affine dim24): `R_J=.2346965314568`,
`B2=.2261146694122`.** Exact `p2` in `Q(u1)` verified:
`W_{u1}^{⊗2}p2=θ^{-2}1` all 49 states exact field arithmetic
(`u³−2u²−u+1=0`), nonnegative sum1 support21 nonlinear vertex.
Exact formulas: `EC0=(-77739/49)+(174760/49)u+(-62372/49)u²`,
`EC1=(2799/7)+(-6276/7)u+320u²`; 70-digit `EC0=.7397222877822244`,
`EC1=.8506666526062364`, target `.22851885825988036`, R_J
`.23469653145681188`, B2 `.22611466941223177`, R2 `.311468746`,
z `[.2602777122,.1493333474]`, B1 `.1810922014`, E[a]=`.3880682115385749`,
m `.09085197228222656`.

Known P2 values verified: p1² R_J `.4099998068`, B2 `.3890568830`, R2
`.52792605`; uniform n2 R_J `1.4071988216`, B2 `1.0602493856`
(`=2×.5301246928`), R2 same; p1 R_J `.2049999034`, B2 `.194528442`;
S20 s=.6 `.1933887094/.1897704214`.

## 2. Search/optimization (finite, nonexhaustive; no counterexample)

- **w1:** 1200 unique random-objective LP vertices via HiGHS
  (`p=uniform+By`, dim24); support histogram 21:2,22:2,23:52,24:167,25:977.
  Min = p2 orbit support21 R_J `.234696531456815`/B2 `.226114669412235`;
  next distinct support24 R_J `.271052725`/B2 `.252138412`; no vertex below
  p2, no negative.
- **w4:** 150 random-objective LP vertices, p2 rediscovered as LPvertex108
  min; 100 mixtures min R_J `.55902738`/B2 `.50471093`; rays t=.01,.05,.1
  min R_J `.24425550`/B2 `.23492789`.
- **w3:** 100 random LP vertices min R_J `.278396`/B2 `.253438`; 199 random
  LP-vertex segments and targeted p2↔uniform/p1² are **concave-like**
  (midpoint > endpoint average 199/199; no proof of concavity). Targeted
  p2→uniform t=.01 R_J `.24867076`/B2 `.23907283`; p2→p1² t=.01
  `.24587718`/`.23647355`.
- **w2:** 340 points: 150 random LP vertices min R_J `.27683538`/B2
  `.25710358`; 120 mixtures >p2; 70 deformed p2→q directions all positive
  slopes at p2: R_J `1.10379–1.55735`, B2 `1.02054–1.43369`; SLSQP
  R_J `.2346965494`/B2 `.2261146720`, Powell returns p2. No below-p2/negative.
- **B1 observation (w4/w5):** `B1=Σ_i z_i−target=Σ(1−E C_i)−target` is valid
  `B1≤B2≤R_J≤R2≤R_phi`; fails at H n3 `−.037884` and H×H `−.075768`, but
  positive on all 250 P2 samples: min vertex LPvertex83 `.17877708`, min mix
  `.35418079`, p2 `.18109220`, p1² `.30480444`, uniform `.65447267`, S20
  `.163242`. **If B1≥0 proved on P2 then B2=B1+½Σz²>0 and R_J≥B2>0.** This
  may be simpler than B2, but unproved and cannot be a global H argument.

## 3. Structure / analytic-SOS status / missing lemma

P2 affine dim24; Vfull rank24, kernel25; p2 support21 rankE21 nonlinear
vertex; p1² support25 rankE25 vertex; uniform support49 rankE25<49 nonvertex;
membership/KKT residual<1e−9, forbidden Fourier ~0. EC_i rational, target
quadratic-over-m, R_J log-rational, B2 quadratic in rational z=1−EC_i; no
low-degree polynomial/SOS/tangent/Handelman/Lasserre or interval B&B
certificate (w1/w3/w4 explicitly no exact global certificate); concavity/
min-at-vertices unproved; vertex enumeration incomplete; p2 boundary support21.

**Missing lemma:** exact proof `R_J≥R_J(p2)=.2346965315` (or B2≥`.226114669`
or B1≥0) over all P2 via vertex/concavity theorem or certified SOS/interval
B&B; or certified P2 counterexample below p2/≤0 (none). Even n2 min alone not
all-n/window proof. Invalid support-E L not used. w5 PTC harness **PASS 5/5**
(core.constants; evaluator.known_values; P2.membership_KKT_vertices;
audit.phase23_member_claims; audit.phase23_inventory); independent evaluator
verifies values/membership/KKT/vertex structure, B1 observation, w1–w4 match,
w3 submission present. If uniform R_J≥c n (or B2/B1) proved ⇒ H−L≥c n ⇒
TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7; all conditional/unproved; no
unconditional Theta bound. Global certification unchanged: K1 n=2
`.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; EOH out of scope.

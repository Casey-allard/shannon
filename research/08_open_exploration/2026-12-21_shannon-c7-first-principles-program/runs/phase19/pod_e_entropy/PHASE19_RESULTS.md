# PHASE 19 RESULTS — Pod E: V=1 Bellman contraction FAILS at many prefixes; no R_full counterexample; arbitrary-V route circular

**Program:** Shannon C7 first-principles program · **Phase:** 19 (goal round 18)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-126`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Bottom line

1. **Wildcard three-step Bellman contraction with `V≡1` FAILS at many
   positive-probability prefixes** for non-H candidates (worst normalized
   `M=1.640224`). **H u1 and H×H n6 SATURATE exactly `M=1` at every tested
   prefix** (not a violation; equality). Hdef s=.6 `.918173`; uniform n3
   `.131395` pass. **No `R_full≤0` or positive-probability cycle/path with
   product≥threshold found.** All tested `R_full` remain positive (H min
   `.08125121`).
2. **Exact definitions:** prefix `u=(x,y_1..y_i)` weight under q; `C_j=Σq_j²`;
   `M_i(u)=E_q[C_{i+1}C_{i+2}C_{i+3}|u]`, normalized by
   `T:=exp(−3Λln(1/s)−3c)` with `c=.02708374` (H margin; any c>0 target).
   For n<3 use `bl=min(3,n)` block. At H u1 `T=exp(−.531288258)=.58784718`;
   `M0=.58784718` for all 49 root prefixes; ratio 1. Both A (C-product) and
   B (path-probability) roots equal at H.
3. **V=1 test results (normalized max M; positive-prob prefix counts):**
   H u1 `1.000000` (49/49 saturate, 0>1); H×H n6 `1.000000` (all 24,010
   prefixes saturate); Hdef s=.6 `.918173`; uniform n3 `.131395`. **FAIL:**
   p1 n1 `1.179327` (x=5 weight .301417); p1² `1.390813`; p2 n2 two-step
   `1.152098` (x=18,22 weight .084430); p1³ `1.640224` (7/125 prefixes >1,
   x=285 weight .027384); p1⊗p2 `1.358701` (4/105, prob .1018); S62
   `1.403641` (8/62, prob .2141, x=34 wt .028736); S65 `1.418697` (10/65,
   prob .2598, x=34/142 wt .028765); p* `1.322986` (13/87, prob .3617,
   x=100 wt .028438); S20 `1.174041` (x=34/23 wt .091071); p1⁴ `1.640224`
   (112/2000 prefixes total; w4 i=1 35, i=2 77, prob .1591); p2² `1.327009`
   (168/1554); S20² `1.302272`; p1⁶ `1.640224` (875 prefixes, prob .1591);
   p1²⊗p2 `1.505307`. Worst example prefix x2=x3=x4=5 with C=1 each product1,
   ratio `1.6402238`, weight `.02738429>0`. **No negative M; weighted mean
   M≤1 everywhere; path-probability analogue similar/slightly lower.**
4. **Path/C-path ratios (w2):** C-path ∏C/T: H 1.0; Hdef .91817; uniform
   .13140; H×H 1.0; p1³1.64022; p1×p2 1.48765; p2 1.26144; p*1.32299;
   S62 1.40364; S65 1.41870; S20 1.20894; non-product n6 mixture
   `0.8H×H+0.2H2×H2` (H2=ker((1,2,4)·x)) **1.74768**. K-path (path
   probabilities) ∏q_j/T: H 1.26776; Hdef1.20261; H×H1.60722; non-product
   2.54648; p1³1.64022; p1×p2 1.45400; p*1.32299; S62 1.40364; S65 1.41870;
   S20 1.20154; p2 1.23291; uniform .29247. **Max pathwise >1 even at H/H×H,
   but expectation at root equals C_full/T=1 saturation; max path ≠ expected
   bound.** Non-product n6 mixture has `R_full=.11489899>0`,
   `C_full=.26667963`, `Λ=.34156475`; no violation.
5. **No positive-probability cycle/path violating R_full:** H×H block ratio
   product exactly1 saturation (not >1); p1³ repeated block ratio1.640>1
   per block but expected/root ratio `.586403^m→0`, `R_full=m*.615>0`;
   non-product n6 worst C-path1.74768 still `R_full>0`. All tested R_full
   positive; no negative candidate.

## 1. A vs B distinction (important, w3/w5)

- **Tower with `C_j=Σq_j²` collisions (operator A)** bounds
  `E_q[∏C_j]=E[Z]` ⇒ **R_rep** route, not `C_full`. H/uniform/p1^k/H×H have
  equality E Z=C_full; at p1⊗p2 E Z `.438262418` vs C_full `.435050164`;
  S62 `.612103164/.606900915`; S65 `.594519690/.589799541`; p*
  `.652551313/.645978919`; p2 `.617499500/.612973525`.
- **To bound full-row collision `C_full=E_q[∏ q_j(Y_j)]`** (operator B), the
  multipliers are path conditional probabilities `q_j(Y_j)`; then
  `T_B` root expectation =C_full ⇒ **R_full**. Lead's stated implication
  `C_full≤ρ^n⇒R_full≥c n` requires this B operator (or equivalent potential),
  not the bare C-product tower. Recorded; both tested.
- w3: `W_A(π)=E[∏remaining C|π]` is `T_A`-harmonic (`T_A W_A=W_A`);
  `W_B(π)=Csuf(π)=Σ_suffix K(suffix|π)²=E[∏remaining q_j(Y_j)|π]` is
  `T_B`-harmonic. Scaling `W/ρ^{remaining}` gives `T V=ρ³V` **exactly**.
  Hence a normalized super-solution with terminal≥1 and root≤1 is equivalent
  to `E[Z]≤ρ^n` or `C_full≤ρ^n`; **arbitrary-V Bellman LP/SOS is not an
  independent shortcut**, and natural harmonic potentials are not strict
  contractions. V=1 fails at p1/p1²/p1³/p1⁴/p1⁶/p2/S62/S65/p*/S20/S20²/etc;
  H and H×H saturate at1; no admissible strict potential found. w4: at c=0 p1-family max ratio≈1.512>1, so V=1 fails independent of c; Csuf does not dominate M (max M/Csuf: p1⊗p2 1.126, S62 1.267, S65 1.433, p* 1.404, p1⁴ 2.742, p2² 2.217/1.849, S20² 2.082/1.712); path-prob Q3 same failure pattern.

## 2. Obstruction / missing lemma / audit

- V=1 uniform contraction false (p1^k,products, S62/S65/p*, non-product n6).
  H/H×H saturation means target c=.02708374 is tight at H; any larger c makes
  H fail V=1 too (target smaller). Potential V arbitrary cannot escape the
  harmonic/circularity equivalence above.
- **No counterexample to R_full/R_rep/R2/Rphi found; all positive.** Missing
  lemma remains direct uniform bound `E_q[∏C_j]≤ρ^n` (R_rep) or
  `C_full≤ρ^n` (R_full) with `ρ³≤exp(−3Λln1/s−3c)`, or a normalized Bellman
  potential V with root≤1/terminal≥1, via global cross-coordinate/KKT/
  optimization; or a positive-probability cycle/path product≥threshold that
  violates R_full (none).
- If uniform R_full≥c n (or R_rep≥c n) proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒
  conditional Θ<θ via Phase-7 (H c=.02708374→β≈.02258). All conditional/
  unproved; no unconditional Theta bound. w5 PTC harness **PASS 4/4 checks**
  (independent prefix tree 13 candidates n3,4,6; H exact; V=1 failures
  counts/prob; A/B root distinction; audit w1–w4). w1 16 candidates; w2 11
  points + non-product n6; w4 13 rows; w3 theory. Global certification
  unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4
  global OPEN. Corridor unchanged; EOH out of scope.

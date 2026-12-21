# BLOCKER (Phase 19) — V=1 Bellman contraction false at many prefixes; no R_full counterexample; arbitrary-V route circular

**Task:** `task-126` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Exact Bellman setup and V=1 test

Prefix `u=(x,y_1..y_i)` under q; `C_j=Σq_j²`; `M_i(u)=E_q[C_{i+1}C_{i+2}
C_{i+3}|u]`; target `ρ³=exp(−3Λln(1/s)−3c)` with `c=.02708374` (H margin; any
c>0). At H u1 `ρ³=exp(−.531288258)=.58784718`; `M0=.58784718` all 49 root
prefixes ⇒ ratio 1 saturation. H×H n6 ratio1 at all 24,010 prefixes
saturation; Hdef s=.6 `.918173`; uniform n3 `.131395` pass.

**V=1 FAILS at many positive-probability prefixes (normalized max M):**
p1 n1 `1.179327` (x=5 wt .301417); p1² `1.390813`; p2 n2 two-step `1.152098`
(x=18,22 wt .084430); p1³ `1.640224` (7/125 >1, prob .1591, x=285 wt
.027384); p1⊗p2 `1.358701` (4/105, prob .1018); S62 `1.403641` (8/62, prob
.2141, x=34 wt .028736); S65 `1.418697` (10/65, prob .2598, x=34/142 wt
.028765); p* `1.322986` (13/87, prob .3617, x=100 wt .028438); S20 `1.174041`;
p1⁴ `1.640224` (112/2000, prob .1591); p2² `1.327009` (168/1554); S20²
`1.302272`; p1⁶ `1.640224` (875, prob .1591); p1²⊗p2 `1.505307`. Worst prefix
x2=x3=x4=5 has C=1 each product1, ratio `1.6402238`, positive weight
`.02738429`. No negative prefix; weighted mean M≤1 everywhere; path-probability
analogue similar/slightly lower. w4: at c=0 p1-family max ratio≈1.512>1, so
V=1 fails independent of c.

**Path ratios (w2):** C-path ∏C/T: H1.0,Hdef .91817,uniform .13140,H×H1.0,
p1³1.64022,p1×p2 1.48765,p2 1.26144,p*1.32299,S62 1.40364,S65 1.41870,S20
1.20894, non-product n6 mixture `0.8H×H+0.2H2×H2` **1.74768**. K-path
(path-probability) ∏q_j/T: H1.26776,Hdef1.20261,H×H1.60722,non-product
2.54648,p1³1.64022,p1×p2 1.45400,p*1.32299,S62 1.40364,S65 1.41870,S20
1.20154,p2 1.23291,uniform .29247. K-path pathwise >1 even at H/H×H, but
root expectation=C_full/T=1 saturation; max path≠expected bound. Non-product
n6 mixture has R_full=.11489899>0, C_full=.26667963, Λ=.34156475.

## 2. No R_full counterexample / cycle

No `R_full≤0` or positive-probability cycle/path with product≥threshold found.
H×H block ratio product exactly1 saturation (not violation); p1³ repeated block
ratio1.640>1 per block but expected/root ratio `.586403^m→0` and R_full=m*.615
>0; non-product n6 worst C-path1.74768 still R_full=.11489899>0. All tested
R_full positive; H min `.08125121`, H×H `.16250242`.

## 3. A/B distinction and arbitrary-V circularity

- Tower with `C_j=Σq_j²` collisions (operator A) bounds `E_q[∏C_j]=E[Z]` ⇒
  **R_rep**, not `C_full`. W_A(π)=E[∏remaining C|π] is A-harmonic.
- To bound `C_full=E_q[∏q_j(Y_j)]` (operator B) need multipliers path
  probabilities `q_j(Y_j)`; then `T_B` root expectation=C_full ⇒ **R_full**.
  W_B(π)=Csuf(π)=Σ_suffix K²=E[∏remaining q_j(Y_j)|π] is B-harmonic. Lead
  `C_full≤ρ^n⇒R_full≥c n` requires B (or equivalent potential), not bare
  C-tower.
- w3: scaling `W/ρ^{remaining}` gives `T V=ρ³V` **exactly**; arbitrary-V
  normalized super-solution with terminal≥1/root≤1 is equivalent to
  `E[Z]≤ρ^n` or `C_full≤ρ^n`. Bellman LP/SOS is **not an independent
  shortcut**; natural potentials harmonic, not strict contractions. w4:
  Csuf does not dominate M (max M/Csuf: p1⊗p2 1.126,S62 1.267,S65 1.433,p*
  1.404,p1⁴ 2.742,p2² 2.217/1.849,S20² 2.082/1.712); `V=E remaining product`
  only gives ρ=1 tower identity; no strict potential found. V=1 fails
  independent of c.
- **Missing lemma:** prove direct uniform `E_q[∏C_j]≤ρ^n` (R_rep) or
  `C_full=E_q[∏q_j(Y_j)]≤ρ^n` (R_full), `ρ³≤exp(−3Λln1/s−3c)`, via global
  cross-coordinate/KKT/optimization; or normalized Bellman potential
  V(root)≤1/terminal≥1; or positive-probability cycle/path product≥threshold
  violating R_full (none found). If uniform R_full≥c n or R_rep≥c n proved ⇒
  H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7 (H c=.02708374→β≈
  .02258). All conditional/unproved; no unconditional Theta bound.
- w5 PTC harness **PASS 4/4** (independent prefix tree 13 candidates n3,4,6;
  H exact all49 root; V=1 failures counts/prob; A/B roots; audit w1–w4).
  Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
  (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.

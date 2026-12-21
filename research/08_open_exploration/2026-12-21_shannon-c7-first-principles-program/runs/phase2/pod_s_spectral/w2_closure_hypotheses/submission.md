# Phase 2 submission — c7-s-w2: closure hypotheses beyond Fekete

**Worker:** `c7-s-w2` (Pod S, task-61, tree-6be26c8968d658d3).
**Scope:** genuinely new graph-limit / asymptotic-spectrum closure operations beyond
Fekete closure of a single relaxation.  `rho2` closure is theta-tight and not repeated.
All numerical results are labelled; all exact claims are proved or exact integer
identities verified by the scripts.

---

## 1. Reflexive homomorphism-density monomials (hypothesis (c), lead's corrected family)

### 1.1 Definition and exact structure

For a loopless graph `F` and a graph `G`, let `G^refl` be the reflexive graph with
adjacency matrix `M_G=I+A_G` (loops at every vertex).  Define

```
hom(F,G^refl) = # { phi: V(F)->V(G) : for all uv in E(F), M_G[phi(u),phi(v)]=1 }
t_F(G) = hom(F,G^refl) / |V(G)|^{|V(F)|}.
```

**Theorem 1 (exact multiplicativity / characterization).**
(a) `M_{G boxtimes H} = M_G tensor M_H` (since `I+A_{G boxtimes H}=(I+A_G) tensor
(I+A_H)`).  Homomorphisms from `F` into a categorical/direct product of reflexive
graphs are pairs of homomorphisms, hence

```
hom(F,(G boxtimes H)^refl) = hom(F,G^refl) hom(F,H^refl),
t_F(G boxtimes H) = t_F(G) t_F(H)   exactly.
```

(b) On complete `K_n`: `M=J`; all maps are homs, `t_F(K_n)=1` for every F, hence any
monomial `f(G)=prod_F t_F(G)^{e_F}` has `f(K_n)=1` automatically.
(c) On edgeless `Kbar_m`: `M=I_m`; a map is a hom iff it is constant on each connected
component of F, so `hom(F,Kbar_m)=m^{c(F)}` and
`t_F(Kbar_m)=m^{c(F)-|V(F)|}=m^{-d_F}`, `d_F=|V(F)|-c(F)`.  For connected F, `d_F=|V(F)|-1`.
(d) For disconnected F, `t_{F1 t F2}=t_{F1} t_{F2}` (hom from a disjoint union into any
target is a product), so a monomial over all F reduces to one over connected components.
Edgeless F (isolates) have `t=1`.
(e) A monomial `f(G)=prod_F t_F(G)^{e_F}` is exactly multiplicative and normalized at
all complete graphs.  On edgeless graphs `f(Kbar_m)=m^{-sum_F e_F d_F}`; requiring
`f(Kbar_m)>=m` for all m is the linear condition `-sum_F e_F d_F >= 1`.  All densities lie
in `(0,1]` (loops make the constant maps available), so negative exponents can grow.

### 1.2 Failure of cohomomorphism monotonicity

`t_F` itself is not cohom-monotone.  Exact witness (`scripts/02_validate...json`):
`C5 <=_c C7` (there is a closed 5-walk in `C7bar`, hence a homomorphism `C5bar=C5 ->
C7bar`), but

```
t_{K2}(C5) = (5+2*5)/25 = 3/5 > 3/7 = (7+2*7)/49 = t_{K2}(C7).
```

More generally `t_K2(G)=(n+2|E|)/n^2`.  The LP candidates below also fail monotonicity
on explicit small-graph pairs.  This does not by itself exclude a specially tuned
monomial being monotone, but no tested candidate is.

### 1.3 Exact identity and dual certificate for F with <=5 vertices

**Theorem 2 [Exact, verified on all 31 connected loopless graphs on <=5 vertices].**
For every connected loopless F with `|V(F)|<=5`:

```
hom(F, C7^refl) = (7/6) hom(F, C6^refl),    equivalently t_F(C7) = t_F(C6) (6/7)^{d_F}.
```

The exact integer pairs are listed in `outputs/02_validate_reflexive_candidates.json`
(all 31 satisfy `6*hom_C7 = 7*hom_C6`).

**Corollary (exact dual certificate for the LP).**  Let `f(G)=prod_F t_F(G)^{e_F}` be
any monomial over connected `F` with `<=5` vertices satisfying `f(C6)>=alpha(C6)=3` and
the edgeless growth `-sum e_F d_F >=1`.  Then

```
f(C7) = f(C6) * (6/7)^{sum e_F d_F} >= f(C6) * (7/6) >= (7/6)*3 = 7/2 = 3.5.
```

This is exactly the dual certificate of the LP: the only nonzero dual marginals are
`C6` (weight 1) and the edgeless constraint (weight `ln(7/6)`); they give
`log f(C7) >= log 3 + ln(7/6) = log(7/2)`.  It is an exact rational identity, no floating
point.

**Failure at F=C6 (exact).**  `hom(C6,C6^refl)=858` and `hom(C6,C7^refl)=987`; the
identity would require `(7/6)*858=1001 != 987`.  Equivalently `t_{C6}(C7)/t_{C6}(C6) =
0.4561935...` vs `(6/7)^5=0.4626644...` (`outputs/02_validate...json`).  Thus the dual
certificate is special to small F; enlarging the F set can change the LP optimum.

### 1.4 LP results (independent implementation; includes verified G27)

Graph generators: `g27()` in `scripts/reflexive_lib.py` builds the 27 lines and verifies
SRG(27,10,1,5) (degree 10, λ=1, μ=5, 135 edges) — the lead's earlier construction
(195 edges) is not used.  `alpha(C7^2)=10` from Phase 1 exact MILP; `alpha(G27)=6`;
all small alphas exact by branch & bound.

Testbed: all connected loopless graphs on <=5 vertices (31), plus
`C6,C7,C8,C9,C10,P6,P7,P8,Petersen,G27,C5^2,C7^2,C5xC7,K2,m (m=2..5),K3,3,K4,4`,
plus random connected graphs on 6..10 vertices (20 seeds each) — 161 graphs with exact
alpha.  LP variables `e_F` free; constraints `sum e_F log t_F(G) >= log alpha(G)` for
all testbed graphs, edgeless growth `-sum e_F d_F >=1`; objective minimize
`log f(C7)`.

Results (`outputs/01_reflexive_monomials.json`):

| F-set | LP optimum `f(C7)` | notes |
|---|---|---|
| lead F set `{K2,P3,K3,P4,K1,3,C4,P5,C5,K1,4}` | **3.5** | dual certificate exact (Theorem 2); original lead minimizer had `f(C5)=2.835`, `f(G27)=6`; on our expanded testbed another optimal vertex has huge `f(G27)` (still valid at G27 only as >=6, not window quality) |
| all connected `F`, `|V(F)|<=5` (31; adds K4, diamond, paw, all 5-vertex motifs) | **3.5** | K4/diamond etc. do **not** lower the optimum; exact dual still applies |
| + extras `C6,C7,C8,C9,P6,P7,P8` (38 F) | **sqrt(10)=3.162277660** | forced by exact `alpha(C7^2)=10`: `f(C7)^2=f(C7^2)>=10`; the LP solution has `f(C5)=sqrt5`, `f(G27)=6`, `f(C7^2)=10` |
| extended + known all-n lower bound `f(C7)>=Theta_lo=3.2588407547461085` | **Theta_lo** | `f(C5)=sqrt5`, `f(G27)=6`; this is the largest admissible constraint from known Theta(C7) lower bounds |

The lead's F-set result is therefore independently reproduced with the corrected G27
(and with extra random/large graphs): **no monomial over those F beats 3.5 on C7**, and
extending to all connected <=5-vertex F does not change it.  The exact dual certificate
is Theorem 2 (C6 row + edgeless row).

### 1.5 Falsification of the extended extremal monomials

The extended-F LP minimisers (values `sqrt10` or `Theta_lo`) are **not valid upper
bounds on all graphs** and are **not cohom-monotone**:

- random-graph validity test (100 new random connected graphs n=6..10, different RNG
  stream from the LP testbed): 7 violations for each extended candidate; e.g.
  `rand_n7_2`: `f=1.719... < alpha=4` (`extended_LP`), `f=1.738... <4`
  (`extended+Theta_lo`); worst margins about `-2.28`.
- monotonicity counterexample: on the pool of connected <=5-vertex graphs, for
  `extended_LP` `conn5_4 <=_c conn5_10` (verified hom `Gbar -> Hbar`) but
  `f(conn5_4)=4.11179 > 4.00000=f(conn5_10)`; similarly for `Theta_lo` candidate
  `4.10588>4.0`, and for the lead-F candidate `conn5_2 -> conn5_8` with
  `3.17988>2.59920`.
- the lead-F candidate on our expanded testbed has `f(C7)=3.5` (no window: `>theta`).

**Verdict on (c).**  Exact theorem: monomials over connected F with `<=5` vertices
valid at C6 and with edgeless growth `>=1` cannot beat `7/2>theta(C7)`.  Extending F
with C6/P6/etc. allows finite-testbed monomials below theta (even at `Theta_lo`), but
every such extremal monomial tested fails global validity (`f<alpha` on random graphs)
and monotonicity; no valid multiplicative upper-bound monomial was found.  This is a
strong exact falsification of the small-motif reflexive-monomial hypothesis; a
general no-go for all finite F remains open (identity fails at C6, so the dual mechanism
does not extend automatically).

---

## 2. Target/cover closure (hypothesis (b))

For any `beta: graphs -> R_{>=0}` define

```
f_beta(G) = inf { beta(T) : G <=_c T }   (cohomomorphism targets T: hom Gbar -> Tbar).
```

**Theorem 3.**
1. `f_beta` is cohom-monotone for every beta (if `G<=_c G'`, every target of `G'` is a
   target of `G`, so `f_beta(G)<=f_beta(G')`).
2. If beta is cohom-monotone then `f_beta(G)=beta(G)` (all targets have `beta(T)>=beta(G)`,
   and `T=G` attains it).  Hence for `beta=theta, H_f, chibar_f, alpha, rho_2`
   (cohom-monotone by Phase 0/1) the target closure is trivial.
3. If beta is `boxtimes`-submultiplicative, `beta>=alpha`, and `inf_T beta(T)=1`, then
   `f_beta` is monotone, `>=alpha` (since `alpha(G)<=alpha(T)<=beta(T)`), normalized at
   complete graphs, and submultiplicative:
   `T_G>=G, T_H>=H => T_G boxtimes T_H >= G boxtimes H`, so
   `f_beta(G boxtimes H) <= beta(T_G boxtimes T_H) <= beta(T_G)beta(T_H)`; inf over
   targets gives the inequality.  Thus target closure turns any submultiplicative upper
   bound (even non-monotone) into a monotone submultiplicative upper bound.  (Additivity
   under disjoint union is not automatic; the result is a scalar all-n upper bound.)

**Exact counterexample for `beta=Phi_box=1+r_+`.**  Recorded in Pod A (Phase 0/1):
`Phi_box>=alpha` and `r_+(C7)=2`, so `beta(C7)=3`.  Then
`f_beta(C7)>=alpha(C7)=3` and `<=beta(C7)=3`, so `f_beta(C7)=3`.  If `f_beta` were
submultiplicative, `f_beta(C7^2)<=f_beta(C7)^2=9`; but `f_beta(C7^2)>=alpha(C7^2)=10`
(exact MILP from Phase 1).  Contradiction.  So the target closure of `Phi_box` is **not**
submultiplicative (equivalently, `Phi_box(C7)=3<Theta(C7)` already shows `Phi_box`
cannot be a submultiplicative all-n upper bound).

No concrete non-cohom-monotone submultiplicative `beta>=alpha` was found to produce a
new valid point; the general construction is stated, with the fixed-point cases proved.

---

## 3. Catalytic closure (hypothesis (a))

For `F: graphs->R_+` with `F(K1)=1`, define

```
F_cat_inf(G) = inf_H F(G boxtimes H)/F(H),     F_cat_sup(G) = sup_H F(G boxtimes H)/F(H).
```

**Theorem 4 (general identities).**
- If F is multiplicative, both transforms equal F.
- If F is submultiplicative (`F(G boxtimes H)<=F(G)F(H)`), then `F_cat_sup=F`
  (each term `<=F(G)` and `H=K1` attains it).
- If F is supermultiplicative (`F(G boxtimes H)>=F(G)F(H)`), then `F_cat_inf=F`.
- If F is cohom-monotone, both transforms are cohom-monotone (for inf: `G<=G'` makes
  targets of `G'` a subset of targets of `G`; sup is immediate).
- Power deformation `F_p(G)=F(G)^p`: on `Kbar_m`, `F_p(Kbar_m)=m^p`.  For `p<1` this
  is `<m=alpha(Kbar_m)` (e.g. `theta(C5)^{1/2}=5^{1/4}=1.495<2=alpha(C5)`), violating
  the upper-bound property; `p>1` is worse than F (`F(G)^p>=F(G)`); only `p=1` is
  normalized.  The half-ratio variant
  `F(G boxtimes H)^{1/2}/F(H)^{1/2}=sqrt(F(G boxtimes H)/F(H))` has inf equal to
  `sqrt(F_cat_inf)`, so for `F=theta` at C5 it is `sqrt(sqrt5)=5^{1/4}<2=alpha(C5)`:
  fails validity.

**Examples.**
- `theta`, `chibar_f`, fractional Haemers: multiplicative -> catalysis trivial (`=F`).
- `F=alpha`: supermultiplicative -> `F_cat_inf=alpha`; `F_cat_sup(C5)>=
  alpha(C5^2)/alpha(C5)=5/2=2.5>theta(C5)=2.236`.
- `F=rho_2`: supermultiplicative (Phase 1) -> `F_cat_inf=rho_2`; at C5 this is `2<
  sqrt5=Theta(C5)`, so inf-catalysis cannot repair validity; `F_cat_sup(C5)>=
  rho_2(C5^2)/rho_2(C5)=5/2=2.5>theta(C5)`.
- `F(G)=chi(Gbar)` (submultiplicative, cohom-monotone): `F_cat_sup=chi(Gbar)`;
  `F_cat_inf<=chi(Gbar)`.  We checked `H=K1`, `H=K_m` (complete), `H=Kbar_m`
  (edgeless): ratios equal `chi(Gbar)` in these cases; `C5 or C5` coloring MILP not
  decided here.  The earlier guess `inf=chi_f(Gbar)` is **withdrawn**: a lexicographic
  blow-up by independent fibres has `chi=chi(Gbar)`, not `r*chi_f`.

**Verdict on (a).**  Catalysis collapses to F for all multiplicative/standard points;
for supermultiplicative/submultiplicative bounds the nontrivial direction gives only
the known trivial value or a larger value (`sup` for rho2/alpha at C5 is `>=2.5>theta`),
and the square-root/power variants fail normalization/alpha.  No new monotone
submultiplicative parameter was produced; the `chi(Gbar)` inf-catalysis is left open.

---

## 4. Ordinary (loopless) hom-density monomial no-go (old (c))

For loopless `F` let `t_F(G)=hom(F,G)/n^{|V(F)|}`.  Then:
- `t_F(K_n)=1-...` less than1; in particular for F with an edge `t_F(K1)=0`;
- `t_F(Kbar_m)=0` if F has an edge, `=1` if F is edgeless.

**Theorem 5.**  No finite monomial `M(G)=C n^b prod_i t_{F_i}(G)^{a_i}` over loopless
`F_i` with real exponents is both finite/nonzero normalized at `K1` and a cohom-monotone
upper bound on alpha.  Indeed, for F_i with an edge, `t_{F_i}(K1)=0`; finiteness at K1
forces `a_i=0` for all edge-F_i (edgeless F_i contribute1).  Then `M(G)=C n^b`; `M(K1)=1`
forces `C=1`; upper-bounding `alpha(Kbar_m)=m` for all m forces `b>=1`, while
cohom-monotonicity plus `K_n` equivalent to `K1` forces `M(K_n)=1` for all n, i.e.
`n^b=1`, hence `b=0`, contradiction.  With one offset factor
`(t_{K2}(G)+c)^a`: edgeless gives `m c^a=m` (so `c^a=1`), complete `K_n` gives
`n(t_{K2}(K_n)+c)^a=1`, impossible for constant a as n grows.  Exact small values:
`t_K2(K1)=0, t_K2(K2)=1/2, t_K2(K3)=2/3, t_K2(Kbar2)=0, t_K2(C5)=2/5, t_K2(C7)=2/7`
(`outputs/03_closure_other.json`).

---

## 5. Operator norm (hypothesis (d))

`F(G)=||I+A_G||_op=1+rho(A_G)` is exactly multiplicative since
`I+A_{G boxtimes H}=(I+A_G) tensor (I+A_H)`, but `F(Kbar_m)=1<m=alpha(Kbar_m)` for
`m>1`.  The ratio candidate `|V(G)|/(1+rho(A_G))` fails at C5: `5/3=1.667<alpha(C5)=2`.
No valid upper bound from the operator norm alone.

---

## 6. Calibration and no-overclaim statement

- C5 gate: extended-F LP candidates give `f(C5)=sqrt5` (extended) or a larger value;
  lead-F candidate on our expanded testbed gives `f(C5)=6.635`; all `>=sqrt5`.
- G27 gate: extended-F candidates give `f(G27)=6<=7`; the lead-F candidate on our
  expanded testbed gives a large value (`3318`) because of an arbitrary extreme optimal
  vertex, while the lead's original minimiser gives 6.
- C7 ladder: lead F set / all connected `<=5` F: `f(C7)=3.5>theta(C7)=3.317667`
  (exact for F<=5 via Theorem 2).  Extended F with cycles/paths `>=6`:
  `f(C7)=sqrt10=3.162278<theta` and, with `Theta_lo` added, `f(C7)=Theta_lo<theta`;
  but these are **falsified as global upper bounds** (random graphs `f<alpha`) and
  non-monotone.  No finite-level number is a Θ(C7) bound; the exact all-n statements
  are Theorems 2 and 5.

## 7. Most important blockers / next tests

1. **Reflexive monomials:** exact dual identity holds for F≤5 and explains f(C7)≥3.5;
   it fails at F=C6.  Determine whether any finite monomial over larger F (or any
   positive combination/entropy of reflexive densities) can be globally valid and
   monotone; current evidence is negative (all LP extremes fail random graphs or
   monotonicity).  A proof of a general no-go would need a substitute for Theorem 2
   for all connected F or an F-independent monotonicity obstruction.
2. **Target closure:** characterize submultiplicative `beta>=alpha` without
   cohom-monotonicity; we proved the construction but found none beyond the
   `Phi_box` counterexample.
3. **Catalysis:** settle inf-catalysis of `chi(Gbar)`; it is the only concrete unresolved
   catalysis value encountered.

# c7-s-w2 submission — graph-limit / asymptotic-spectrum / convex-corner constructions

**Worker:** `c7-s-w2` (Pod S, `c7-pod-s`).
**Scope of this file:** (1) first-principles derivation of the Vrana/Zuiddam
convex-corner framework and exact W32.3 pointwise constraints; (2) new candidate
constructions outside VP/TH/fractional-Haemers with domain, laws, evaluation target and
the exact unproved lemma; (3) exact/numerical calibration on C5, G27, C7 and C7^2/C7^3.
**Honesty tags:** [Proved] = proved here or in the cited standard reference from its
stated axioms; [Numerical] = CVXPY/CLARABEL/SCS or MILP output, not a proof; [Open] =
unproved lemma; [Killed] = exact reason why the candidate cannot work.

Notation: graphs are finite simple undirected.  `G <=_c H` means there is a graph
homomorphism `Gbar -> Hbar` (the *cohomomorphism* order used for the graph asymptotic
spectrum; "S3" of Vrana).  Equivalently, a map `V(G)->V(H)` preserving non-edges.  `K_n` is the *complete* graph on n vertices, `Kbar_n` the
edgeless graph on n vertices.  `G^boxtimes n` is the strong power.  `alpha`, `chi_f`,
`chibar_f`, `theta` are independence number, fractional chromatic number, fractional
clique cover number (`chibar_f(G)=chi_f(Gbar)`), and Lovasz theta.

---

## 1. The corner/entropy framework from first principles

### 1.1 Spectral points and the asymptotic spectrum

A **spectral point** is a map `f : finite graphs -> R_{>=0}` with

- (S1) `f(G t H) = f(G) + f(H)` (disjoint union is addition),
- (S2) `f(G boxtimes H) = f(G) f(H)` (strong product is multiplication),
- (S3) `G <=_c H  =>  f(G) <= f(H)` (cohomomorphism monotonicity),
- (S4) `f(K1) = 1`.

The set of spectral points is `Delta(G)`.  By Zuiddam's duality theorem
`Theta(G) = lim_n alpha(G^{boxtimes n})^{1/n} = min_{f in Delta(G)} f(G)`.

Immediate consequences (all [Proved] from S1-S4):

1. `f(Kbar_n) = n`: the edgeless graph `Kbar_n = K1 t ... t K1` (n summands), so S1 with
   S4 gives `n`.
2. `f(K_n) = 1`: `K_n <=_c K1` because `Kbar_n -> K1` is a homomorphism, so S3+S4 give
   `f(K_n) <= 1`; independently `f(G) >= alpha(G)` (below) and `alpha(K_n)=1`.
3. `f(G) >= alpha(G)`: if `I` is an independent set of size `k` in `G`, then the map
   `K_k -> Gbar` onto `I` is a homomorphism (all pairs are edges of `K_k` and images are
   distinct vertices of `I` which are pairwise adjacent in `Gbar`), i.e.
   `Kbar_k <=_c G`; hence `k = f(Kbar_k) <= f(G)` by S1-S4/S3.
4. `f(G) <= chibar_f(G) <= chi_f(Gbar)`: `chibar_f` is the pointwise maximum of
   `Delta(G)` ([Proved], Zuiddam; the vertex-packing corner below).  In particular on
   C7: `f(C7) <= 7/2` and `f(C7bar) <= 7/3`.
5. `f(G) >= Theta(G)`: immediate from Zuiddam's duality.  (Also `Theta(G) >= alpha(G)`.)

### 1.2 Probabilistic refinement

Following Vrana (arXiv:1903.01857), for a spectral point `f` and a probability
distribution `P` on `V(G)`, the *probabilistic refinement* is

```
f(G,P) = lim_{eps->0} limsup_{n->infty} f( G^{boxtimes n}[ T^n_eps(P) ] )^{1/n}
```

where `T^n_eps(P)` is the type class of words with empirical distribution `eps`-close to
`P`, and `G^{boxtimes n}[S]` is the induced subgraph.  The limit exists; `F(G,P)=log
f(G,P)` satisfies

- (P1) `P |-> F(G,P)` is concave;
- (P2) `F(G boxtimes H, P) <= F(G,P_G) + F(H,P_H) <= F(G boxtimes H, P) + I(G:H)_P`;
- (P3) `F(G t H, p P_G + (1-p) P_H) = p F(G,P_G) + (1-p) F(H,P_H) + h(p)`, where
  `h(p)=-p log p-(1-p)log(1-p)`;
- (P4) if `phi : Hbar -> Gbar` is a homomorphism then `F(H,P) <= F(G, phi_* P)`.

Conversely any `F` satisfying (P1)-(P4) (with the normalization implicit in P3 at
`K1`) is the logarithmic refinement of a unique spectral point
`f(G) = max_{P in P(V(G))} exp F(G,P)`.  This is Theorem 1.2 of Vrana; in this sense
the spectral points are parameterized by a convex set of functions.

### 1.3 Convex corners and their entropy

A **convex corner** on a finite set `X` is a compact convex set `A subset R_{>=0}^X`
which is down-closed (`0 <= a' <= a in A => a' in A`) and has nonempty interior.
Its antiblocker is `A* = { b >= 0 : <a,b> <= 1 for all a in A }`, with `(A*)*=A`.
The **entropy** of `P in P(X)` with respect to `A` is

```
H_A(P) = min_{a in A} - sum_x P(x) log a_x        (log 0 = -infty).
```

Facts ([Proved], CKLMS): `H_A` is concave in `P`; `H_A(P) >= H_B(P)` for all `P` iff
`A subset B`; a convex corner is determined by `H_A`; `H_A(P)+H_{A*}(P)=H(P)`.
`A` larger  =>  `H_A` smaller  =>  corner value smaller.

**Vrana Theorem 5.10.** A map `f` is a spectral point iff there is a map `G |-> C_f(G)`
convex corners on `V(G)` with `F(G,P)=H_{C_f(G)}(P)` (`F=log f`) satisfying

- (C1) `C_f(K1)=[0,1]`;
- (C2) `C_f(G) otimes C_f(H) subset C_f(G boxtimes H) subset (C_f(G)* otimes C_f(H)*)*`;
- (C3) `C_f(G t H) = C_f(G) (+) C_f(H)` (direct sum = conv of the two embedded corners);
- (C4) if `phi : Hbar -> Gbar` is a homomorphism then `phi*(C_f(G)) subset C_f(H)`,
  where `phi*(B)={a>=0 : exists b in B, a_x <= b_{phi(x)}}`.

Here `A otimes B` is the smallest convex corner on `X x Y` containing all `a otimes b`,
`a in A, b in B`.

**Uniform formula for vertex-transitive G.**  If `G` is vertex-transitive, then
`P |-> F(G,P)` is concave and invariant under the automorphism group, so its maximum
is attained at the uniform distribution `U`.  Hence

```
log f(G) = H_{C_f(G)}(U) = -log max_{a in C_f(G)} ( prod_{v in V(G)} a_v )^{1/|V(G)|},
f(G) = 1 / max_{a in C_f(G)} geo(a),          geo(a) := (prod_v a_v)^{1/n}.
```

This is the formula used in all numeric corner evaluations below (and it is the direct
bridge to `f(G)>=alpha(G)` calibration: a valid corner must satisfy
`max geo <= 1/alpha(G)`).

### 1.4 The three standard corners (and the traps)

Write `VP(F) = conv{ 1_I : I independent in F }` (down-closed vertex-packing polytope)
and for a graph `F`

```
B(F) = { x in R_{>=0}^{V(F)} : exists unit vectors (u_v) and a unit handle c with
        <u_v,u_w> = 0 for all edges vw of F and x_v <= <u_v,c>^2 }.
```

Then the known spectral points arise as follows.

1. **Fractional clique cover point `chibar_f` [Proved].**
   `C_{chibar_f}(G) = VP(Gbar)`.  (Independent sets of `Gbar` are the cliques of `G`;
   the corner is the fractional clique-cover polytope.)  Entropy: `H_{VP(Gbar)}(P) =
   log chibar_f(G,P)`, the probabilistic refinement.  For vertex-transitive `G`,
   `max geo` over `VP(Gbar)` is `omega(G)/|V(G)| = alpha(Gbar)/|V(G)|` (the uniform
   point is feasible because the uniform average of maximum cliques has constant
   coordinate; concavity of log geo and symmetry make the uniform point a maximizer),
   so `f(G)=|V(G)|/omega(G)=chibar_f(G)`.  On C7: `f(C7)=7/2`.
   *Trap:* `VP(G)` itself (not `VP(Gbar)`) has uniform entropy `log chi_f(G)` (on C7:
   `log(7/3)`), so it is **not** a spectral corner: the resulting "value" `7/3 < 3 =
   alpha(C7)` fails `f>=alpha` and (C3).

2. **Lovász theta point `theta` [Proved].**
   `C_theta(G) = TH(Gbar)` where `TH(F)=B(F)` is the theta body of `F` (orthonormal
   representations of `F`, orthogonality on the edges of `F`); equivalently
   `C_theta(G)` uses orthogonality on the **non-edges** of `G`.  Then
   `H_{C_theta(G)}(P)=log theta(G,P)` (Marton's weighted theta) and, for
   vertex-transitive `G`, `max geo = theta(G)/|V(G)|` (Lovász: `max_{x in B(F)}
   sum_v x_v = theta(F)`, and symmmetrization at the uniform point gives the maximum
   of the geometric mean), whence `f(G)=|V(G)|/theta(G)=theta(G)`.
   On C7: `f(C7)=theta(C7)=3.3176672073940954...`.  On C5: `f(C5)=sqrt5`.
   (Note `B(G)` itself gives `theta(Gbar)`; this is the theta body on the wrong side and
   explains why the lead's convention `C_theta(G)=TH(Gbar)` is the right one.)
   *Trap:* `FRAC(G)={x>=0: x_u+x_v<=1 on edges}` and `QSTAB(G)` give `f(C7)=2<3`
   and cannot satisfy (C1)-(C4); the same is true for `VP(G)` (`f(C7)=7/3<3`).

3. **Fractional Haemers point `H_f^F` over a field F [Proved, cited].**
   `H_f^F(G) = inf{ rank(M)/d : M in M^F_d(G) }`, where `M^F_d(G)` is the family of
   block matrices with `d x d` blocks indexed by `V(G)`, all diagonal blocks `I_d`, and
   `M_{uv}=0` whenever `uv` is a non-edge of `G` (Bukh-Cox, arXiv:1802.00476).  It is a
   spectral point for every field (multiplicative under `boxtimes`, additive under `t`,
   cohom-monotone) and is the entropy function of the fractional-Haemers convex corner
   (Vrana Thm 5.10).  On C7 its value is `H_f^F(C7)=7/2` for every field (recorded
   `MinrankLower` / cycle21 A21.1).  We use this only as a calibration benchmark; no new
   formula for its corner is needed here.

Known-point list (recorded Step 20 synthesis): `theta` at `(x,y)=(3.317667..,2.109916..)`,
`chibar_f` at `(3.5, 7/3)`, fractional Haemers in every characteristic and projective
rank at `x=3.5`, Vrana's log-convex family between them.  **Every known point has
`f(C7) >= theta(C7)`.**

---

## 2. Universal pointwise constraints and the W32.3 window [Proved]

Let `f` be any spectral point and put

```
x = f(C7),     y = f(C7bar),     c = f(C5).
```

### 2.1 The exact constraints

1. `x >= Theta(C7) >= Theta_lo := 3.2588407547461085` (audited lower bound) and
   `x <= chibar_f(C7) = 7/2`.
2. `c >= Theta(C5) = sqrt5` and `c <= chibar_f(C5) = 5/2`, so `c in [sqrt5, 5/2]`.
3. `xy = f(C7) f(C7bar) = f(C7 boxtimes C7bar) >= alpha(C7 boxtimes C7bar) = 7`.
   *Proof:* `D = {(i,i) : i in Z7}` is an independent set of size 7 in
   `C7 boxtimes C7bar`, because two distinct diagonal pairs `(i,i),(j,j)` are adjacent in
   `C7 boxtimes C7bar` only if `i~j` in `C7` or in `C7bar` and in the other factor also
   adjacent-or-equal; both would require `i~j` simultaneously in C7 and C7bar.  Hence
   `alpha >= 7`; by S2 and `f>=alpha`, `xy >= 7`.
4. `y <= c`: the map `i |-> i mod 5` is a homomorphism `C7 -> C5` (check the seven
   edges), hence `C7bar <=_c C5` (cohomomorphism order: hom from the complement of
   `C7bar`, which is C7, into C5), so S3 gives `y=f(C7bar) <= f(C5)=c`.
5. `y <= 7/3`: `f <= chibar_f` pointwise and `chibar_f(C7bar)=7/3` (fractional clique
   cover of C7bar, equivalently fractional chromatic number of C7).

### 2.2 The window

Assume `x < theta(C7) = 3.3176672073940954...` and `c = sqrt5` (G1-tight).  Then

```
7/x > 7/theta(C7) = theta(C7bar) = 2.109916264174742...
```

(because for a vertex-transitive graph `theta(G) theta(Gbar)=|V(G)|`; on C7 this is the
algebraic identity `7/theta(C7) = (1+cos(pi/7))/cos(pi/7)`), and by (3),(4):

```
y in ( 7/x,  min(c,7/3) ] = ( 7/x, sqrt5 ]  subset  ( theta(C7bar), sqrt5 ].
```

Since `x >= Theta_lo`, for every `x in [Theta_lo, theta(C7))` the interval is nonempty:
`7/x <= 7/Theta_lo < sqrt5`, and the last inequality is the exact rational statement
`49 < 5 Theta_lo^2` (checked by `scripts/01_framework_window.py`; `5*Theta_lo^2=52.6...`).
At `x -> theta(C7)` the lower endpoint tends to `theta(C7bar)=2.109916...`; at
`x=Theta_lo` it is `2.148003... < 2.236067... = sqrt5`.  At `x=3.30` it is
`2.121212...`; at `x=3.31` it is `2.114803...`.  All endpoints are reproduced exactly
(rational arithmetic) in `outputs/01_framework_window.json`.

For a non-G1-tight point (`c > sqrt5`) the upper end is `min(c,7/3)` instead; the
window is only wider.

### 2.3 W32.3 monotone curve

For rational `r = p/q >= 2`, let `K_r` be the circular complete graph on `Z_p`
(`i~j iff q <= |i-j|_p <= p-q`) and `Kbar_r` its complement.  Define
`g_f(r) := f(Kbar_r)`.  Then [Proved]: `g_f(k)=k` for integers `k` (`Kbar_k` is edgeless
on k vertices), and `g_f` is nondecreasing in `r`: `r<=s` gives a homomorphism
`K_r -> K_s`, hence `Kbar_r <=_c Kbar_s`, hence `g_f(r)<=g_f(s)`.  Special values:
`Kbar_{7/2}=C7` (since `K_{7/2}=C7bar`), `Kbar_{5/2}=C5`, `Kbar_{7/3}=C7bar`
(since `K_{7/3}=C7`), so `g_f(7/2)=x`, `g_f(5/2)=c`, `g_f(7/3)=y`.  Monotonicity gives
`y <= c` and `3 = g_f(3) <= x` again.  (W32.3's sign triple, e.g.
`g_f(12/5) > 2.143594` when `x<3.265544`, is a sharper consequence of the same
monotone curve; we do not need it beyond the window.)

### 2.4 No-mixture lemma

If `f_1,...,f_m` are spectral points and `lambda_i >= 0, sum lambda_i =1`, then
`F(G,P)=sum_i lambda_i F_i(G,P)` satisfies P1-P4, hence defines a spectral point
`f(G)=max_P exp F(G,P)` (Vrana's log-convexity/refinement convexity).  On a
vertex-transitive graph `G` each `F_i(G,.)` is concave and invariant, so its maximum is
at the uniform `U`, and so is the maximum of `F(G,.)`; thus
`f(G) = prod_i f_i(G)^{lambda_i}`.  Consequently, on C7, any such mixture of known points
is `>= theta(C7)` (geometric mean of numbers `>= theta`), so **no interpolation of
known points enters the W32.3 window**; a window point must be a genuinely new extreme
point.  [Proved]

---

## 3. New candidate constructions

### 3.1 Candidate A (main, asymptotic-spectrum construction): Lasserre-2 tensor-power closure

**Domain.** All finite simple graphs.  Let `rho_2(G)` be the **level-2 Lasserre
(degree-4 sum-of-squares) upper bound on `alpha(G)`**:

```
rho_2(G) = max { mu(empty) : mu is a degree-4 pseudo-distribution on {0,1}^{V(G)}
                 with mu(empty)=1, mu(x_v^2)=mu(x_v), mu(x_u x_v)=0 for uv in E(G) },
```

equivalently the SDP over the moment matrix `M` indexed by subsets `S subset V(G)` of
size `<= 2`, with `M_{S,T}=mu(S union T)` (0 if `S union T` contains an edge), `M >= 0`,
maximizing `sum_v mu({v})`.  [Standard Lasserre level 2; implementation in
`scripts/02_candidate_corners.py` and `scripts/03_calibration_exact.py`.]

Define the **tensor-power closure**

```
F_2(G) := lim_{n -> infty} rho_2( G^{boxtimes n} )^{1/n}.
```

**Closure theorem [Proved].**  Let `rho : graphs -> R_{>=0}` satisfy

- (H1) `rho(K1)=1` and `rho(Kbar_m)=m` for all `m>=1`;
- (H2) `G <=_c H  =>  rho(G) <= rho(H)` (cohomomorphism monotonicity);
- (H3) there is `C >= 1` with `rho(G boxtimes H) <= C rho(G) rho(H)` for all `G,H`;
- (H4) `rho(G) >= alpha(G)` for all `G`.

Then:

1. For every `G` the limit defining `F_rho(G)` exists and equals
   `inf_n (C rho(G^{boxtimes n}))^{1/n}` (Fekete applied to the submultiplicative
   sequence `b_n = C rho(G^{boxtimes n})`, since
   `b_{n+m} = C rho(G^n boxtimes G^m) <= C^2 rho(G^n) rho(G^m) = b_n b_m`).
2. `F_rho(G) >= alpha(G)` and in fact `F_rho(G) >= Theta(G)`.
3. `F_rho` is cohomomorphism-monotone: `G <=_c H => G^n <=_c H^n` for every `n`
   (the strong product of homomorphisms between complements is a homomorphism; see
   Lemma 3.2 below), so `rho(G^n)<=rho(H^n)` and `F_rho(G)<=F_rho(H)`.
4. `F_rho` is `boxtimes`-submultiplicative: `F_rho(G boxtimes H) <= F_rho(G)F_rho(H)`.
5. `F_rho(K1)=1`, `F_rho(Kbar_m)=m`, `F_rho(K_n)=1`.
6. For every `n` and `C` as in (H3), `F_rho(G) <= C^{1/n} rho(G^{boxtimes n})^{1/n}`;
   in particular if `C rho(G^{boxtimes n}) < theta(G)^n` for some n then
   `Theta(G) <= F_rho(G) < theta(G)`.
7. `F_rho` satisfies S1 (if it happens to be additive under disjoint union), S3 and
   S4, and the submultiplicative half `<=' of S2; it is a spectral point iff the reverse
   inequality `F_rho(G boxtimes H) >= F_rho(G)F_rho(H)` also holds.  Independently of
   additivity or of the reverse inequality, (H1)-(H4) give `Theta(G)<=F_rho(G)`; since
   `Theta(G)=min_{f in Delta(G)} f(G)` (Zuiddam, the minimum is attained), a strict
   inequality `F_rho(C7)<theta(C7)` implies that **some genuine spectral point**
   `f in Delta(G)` has `f(C7)<theta(C7)`, i.e. lies in the W32.3 window.

*Lemma 3.2 (strong product preserves the cohomomorphism order) [Proved].*  If
`phi : Gbar -> Hbar` is a homomorphism then `(phi x phi) : (G boxtimes G)bar ->
(H boxtimes H)bar` is a homomorphism: an edge of `(G boxtimes G)bar` is a pair
`(g1,g2) != (g1',g2')` with `g1=g1'` or `g1~bar g1'` etc.; by complement-product
adjacency `(g1,g2)~(g1',g2')` in `(G boxtimes G)bar` iff `g1~_Gbar g1'` or
`g2~_Gbar g2'`, so at least one coordinate is a non-edge-distinct pair of G, which
`phi` maps to a non-edge-distinct pair of H, hence images are adjacent in
`(H boxtimes H)bar`.  Iterating gives `G^n <=_c H^n`. 

*Proof of the remaining items.* (2): `rho(G^n)>=alpha(G^n)`, take nth roots and limits.
(3): as stated. (4): `rho((G boxtimes H)^n)=rho(G^n boxtimes H^n) <= C rho(G^n)rho(H^n)`;
take nth roots and limits, using existence from (1). (5)-(6): definitions/Fekete;
(7) spectral-point axioms are S1-S4, and only S1 can fail.  QED.

**Calibration of `rho_2` (numerical, labelled).**  In `scripts/02_candidate_corners.py`
the level-2 SDP is solved on small graphs:
`rho_2(C5)=2.00000002`, `rho_2(C7)=2.999999996` (exact `alpha` values 2 and 3 to solver
accuracy); `rho_2(Kbar_n)=n`, `rho_2(K_n)=1` on the tested small cases.  Raw `rho_2` is
not a spectral point (at C5 it is `2<sqrt5=Theta(C5)`), so the closure `F_2` is the
candidate object.  For `G=C7` the n=1 value gives only `F_2(C7)<=3C`; the recorded
level-2 `+` value at C7^4 (`rho(C7^4) >= 114.630277...`, root `3.272087`) gives
`F_2(C7) <= C^{1/4} 3.272087` (this uses the recorded data; the plain level-2 value
may differ, label accordingly).

**Exact unproved lemma (the single missing lemma).**
> There exist a constant `C` and a proof of cohomomorphism monotonicity for `rho_2`
> (H2), where `C` must satisfy `C >= sqrt5 / rho_2(C5) = sqrt5/2 = 1.118034...`
> (forced by `F_2(C5) <= C rho_2(C5)` and `F_2(C5) >= Theta(C5) = sqrt5`) and
> `C rho_2(C7^n) < theta(C7)^n` for some n (with n=1: `C < theta/3 = 1.105889...`,
> already incompatible with the C5-forced lower bound; with the recorded n=4 root
> `3.272087`: need `C < (theta/3.272087)^4 = 1.0565...`, also incompatible with
> `C>=1.118034`).  Thus the missing lemma is **not** a small finite-n statement: it
> must give good `rho_2(C7^n)^{1/n}` for n large enough that
> `rho_2(C7^n)^{1/n} < theta * (rho_2(C5)/sqrt5)^{1/n}`.

The C5-forced lower bound on `C` is exact and rational-algebraic:
`C >= sqrt5/rho_2(C5)`; with `rho_2(C5)=2` (exact numerically, and `alpha(C5)=2`) this
is `1.118033988749895...`.  This is the precise quantitative obstruction: even a
constant `C` close to 1 cannot be used with the n=1/n=4 values; only asymptotic control
of `rho_2(C7^n)^{1/n}` can do it.  [The n=1 incompatibility is exact from the two
inequalities; the n=4 value is the recorded finite-level value, label numerical.]

**Small-graph empirical status of (H2)/(H3) [Numerical].**  For all 18 unlabeled
graphs on at most 4 vertices, `rho_2` equals `alpha` to solver accuracy and (H2) holds on
all 201 ordered cohomomorphism-comparable pairs (`04_monotonicity_submult_test.py`);
on the tested products (`K2 x K3`, `K2 x P3`, `K2 x C4`, `K2 x C5`, `P3 x P3`,
`K3 x P3`, sizes <= 10) the ratio `rho_2(G x H)/(rho_2(G)rho_2(H))` is `1.0000000`
within solver tolerance.  This is evidence, not proof, for (H2)-(H3) at C=1 on tiny
graphs.

**Forced constant from C5^2 [Proved, using numerical rho_2(C5)=2].**  Any valid (H3)
constant must satisfy

```
C >= rho_2(C5^2) / rho_2(C5)^2 >= alpha(C5^2)/rho_2(C5)^2 = 5 / 2^2 = 5/4 = 1.25
```

(the exact MILP value `alpha(C5^2)=5` is in `outputs/03_calibration_exact.json`;
`rho_2(C5)=2.00000002` numerically).  Hence the n=1 C7 value gives only
`F_2(C7) <= (5/4)*3 = 3.75 > theta`; the recorded n=4 level-2 value gives
`F_2(C7) <= (5/4)^{1/4} * 3.272087 = 3.45981 > theta`.  To certify `F_2(C7)<theta`
from a single finite level n one would need the numerical root
`rho_2(C7^n)^{1/n} < theta*(4/5)^{1/n}`: threshold `3.137656` at n=4, `3.226406` at
n=8, `3.244455` at n=10, tending to `theta` as `n -> infinity`.  The recorded n=4 root
`3.272087` is above the n=4 threshold.  **This is the exact quantitative obstruction:
the closure route can only work through asymptotic control
`liminf_n rho_2(C7^n)^{1/n} < theta`, not through any recorded finite-level value.**
(In particular the unproved lemma must include a proof that the limit exists and is
strictly below theta; the constant-C submultiplicativity alone is not enough.)

**G27 calibration.**  Level-1 theta has `theta(G27)=9>7`; the fractional-Haemers point
gives 7.  `rho_2(G27)` is a 379x379 SDP with 2043 variables; it is not claimed to pass
the G27 gate (a spectral point in the window should give `<=7`).  [Numerical/absent]

---

### 3.2 Candidate B (concrete new corner functor attempt): angle-threshold theta corner

**Definition (domain all finite graphs; parameter `t in [0,1]`).**  For a graph `G`, let

```
C_t(G) = { x in R_{>=0}^{V(G)} : there are unit vectors (u_v)_{v in V(G)} and a unit
           handle c in a finite-dimensional real Hilbert space such that
             <u_v,u_w> <= t   for every NON-edge vw of G (v != w),
             x_v <= <u_v,c>^2  for every v }.
```

(For `t=0` this is `C_theta(G)=TH(Gbar)`, the theta corner.  Equivalently
`C_t(G)=B_t(Gbar)` where `B_t(F)` has the inequality on the edges of `F`.)

**Status of the axioms.**

- (C1) [Proved] `C_t(K1)=[0,1]`: `0<=x<=<u,c>^2<=1`, and every `x in [0,1]` is achieved
  with `u=c`, `<u,c>^2=1` and down-closure.
- (C4) [Proved for all `t`]  If `phi : Hbar -> Gbar` is a homomorphism (equivalently non-
  edges of H map to non-edges of G), pull back unit vectors `u_{phi(v)}`; for a non-edge
  `vw` of H its image is a non-edge of G, so `<u_{phi(v)},u_{phi(w)}> <= t`, and
  `x_v <= <u_{phi(v)},c>^2`.  Hence `phi*(C_t(G)) subset C_t(H)`.
- (C2) left inclusion [Proved for `t in [0,1]`]: if `x in C_t(G)`, `y in C_t(H)` are
  witnessed by `(u,c)` and `(v,d)`, then `u_g otimes v_h` with handle `c otimes d`
  witnesses `x otimes y in C_t(G boxtimes H)`; for an edge of the strong product either
  one coordinate is equal and the other is a non-edge (inner product `<=t`), or both
  coordinates are non-edges (inner product `<=t^2<=t` for `0<=t<=1`).
- (C2) right inclusion: **unproved (the candidate's missing lemma)**.
- (C3): **fails for every `t>0`** [Proved].  On `K1 t K1 = Kbar_2` there are no edges,
  so the only constraint is `<u_1,u_2> <= t`; choosing `u_1=u_2` with
  `<u_i,c>=sqrt((1+t)/2)` (possible: Gram matrix with `<u_1,u_2>=t`) gives
  `x_1+x_2 = 1+t > 1`.  But `C_t(K1) (+) C_t(K1) = conv([0,1]e_1 cup [0,1]e_2)` is the
  simplex `x_1+x_2<=1`.  Hence `C_t(K1 t K1) != C_t(K1)(+)C_t(K1)`.  At `t=0` both are
  the simplex (theta body of the edgeless two-vertex graph), so only `t=0` survives.

**Calibration [Numerical, CVXPY CLARABEL].**  For vertex-transitive `G`,

```
f_t(G) = 1 / max { (prod_v <u_v,c>^2)^{1/n} : Gram(u,c) >= 0, diag Gram(u)=1,
                   <u_v,u_w> <= t on non-edges of G }.
```

- `C5` (self-complementary): `t=0 -> 2.2360680 = sqrt5`; `t=0.001 -> 2.2333075 < sqrt5`;
  `t=0.01 -> 2.2087661 < sqrt5`; `t=-0.01 -> 2.2640532 > sqrt5`;
  `t=-0.05 -> 2.3833682 > sqrt5`.
- `C7`: `t=0 -> 3.3176673 = theta(C7)`; `t=0.001 -> 3.3099958`;
  `t=0.01 -> 3.2425165 < theta`; `t=-0.001 -> 3.3253744 > theta`;
  `t=-0.01 -> 3.3963841 > theta`.
- `G27`: `t=0 -> 9.0000004 = theta(G27)`; `t=0.001 -> 8.9285718`;
  `t=0.01 -> 8.3333336`; `t=0.05 -> 6.4285715 <= 7`;
  `t=-0.01 -> 9.7826092`.  (The same one-parameter family that passes the G27 gate at
  `t=0.05` fails the C5 gate, confirming the C5 calibration is the binding obstruction.)

Hence any `t>0` over-kills C5 (`f(C5)<sqrt5=Theta(C5)`), so it cannot be a spectral
point (it violates `f>=Theta` on C5; equivalently the (C3) failure above); any `t<0`
gives values above `theta(C7)` (not useful).  The only calibrated value is `t=0`, which
is exactly the known theta corner.  **Verdict: [Killed]** — the entire family collapses
to theta or violates the C5 gate.  The exact kill reasons are the (C3) identity
`max(x_1+x_2 on C_t(Kbar_2)) = 1+t` and the C5 gate `f(C5)>=sqrt5`.

---

### 3.3 Other fresh directions and exact kills

**(a) Power-projection corner `P_k(G) = proj_1 VP(G^{boxtimes k})` [Killed].**
`VP(G^k)` is the convex hull of indicator vectors of independent sets of `G^k`; the
projection onto the first coordinate block is `x_v = sum_{w in V^{k-1}} y_{vw}`.
It is a convex corner; it satisfies (C1), (C4) (pull back independent sets along
homomorphisms) and (C2)-left (product independent sets), but **over-kills C5 exactly**:
the 5-code `S={(t,2t): t in Z5}` is independent in `C5^2` (for `t != s`, the difference
`(d,2d)` has some coordinate in `{+-2}`), its indicator projects to
`(1,1,1,1,1) in P_2(C5)`; hence `max geo =1` and `f(C5)=1<2=alpha(C5)` (in fact
`<sqrt5`).  So `P_k` cannot satisfy all axioms for any `k>=2`; reason: `(C3)` fails
(mixed independent sets of the disjoint union) and the corner is too large.  This is a
clean exact certificate that "project the power's stable-set polytope" is not the
missing corner.

**(c) Rényi-entropy deformation of the corner entropy [Killed at the axiom level].**
One might try to replace the CKLMS entropy `H_A(P)=min_a -sum P log a` by an `alpha`-
Rényi analogue `H_A^{(alpha)}`.  Rényi entropy is additive on products, but it fails
the exact mixing identity (P3)/(C3) for `alpha != 1`: for the unit corner
`S=[0,1]^n`, `H_S^{(alpha)}` is 0, while for `S (+) S` (which corresponds to the
disjoint union of two `K1`'s, i.e. `Kbar_2`) the mixed distribution
`p delta_1 +(1-p) delta_2` has Rényi entropy `(1/(1-alpha)) log(p^alpha+(1-p)^alpha)
!= h(p)`.  So a Rényi corner does not satisfy (C3)/(P3) for any `alpha != 1`; it cannot
be an element of `Delta(G)` in the above sense (and on C7 the `alpha`-entropy would not
reproduce the additive Shannon `h(p)` term).  [Killed]

**(e) Pullback-LP diagnostic for C4 (no obstruction yet) [Proved/Numerical].**
For every homomorphism `phi: C5 -> C7bar` (closed length-5 walks in C7bar; 910 such
vertex cycles after rotation), C4 forces `x in C(C7) => sum_{i=0}^4 log x_{phi(i)} <=
-(5/2) log 5` (because the pullback lies in `C(C5)` and `max geo C(C5) = 1/f(C5) <=
1/sqrt5`).  Maximizing `(1/7) sum_i log x_i` under these linear constraints is an LP
whose optimum is `1/sqrt5 = 0.4472136`, attained at the uniform `x=(1/sqrt5,...)`.
Since `1/sqrt5 > 1/theta(C7)=0.3014166`, the C5 pullbacks alone do **not** obstruct a
spectral corner with a window value; genuinely new (C2/products or other hom) constraints
are needed.  See `scripts/06_pullback_lp.py`.

**(d) Graph-limit/graphon direction (scope note, not developed to a candidate).**
To turn a graphon/graph-limit `w` into a spectral point one needs a corner `C_w(G)`
functorial in `G` and a graphon product `*` under which `C_w(G boxtimes H)=C_w(G) * C_w(H)`
with the right normalization; the natural candidates (`C_w(G)` = marginals of
`w`-independent sets) fail (C3)/(C2) or collapse to VP/TH.  We flag this as a direction
that needs a new graphon product; no concrete object is claimed here.

---

## 4. Calibration

### 4.1 Exact finite-level facts (verified in `scripts/03_calibration_exact.py`)

- `alpha(C7)=3` (exact branch-and-bound); `alpha(C7^2)=10` (exact MILP via
  `scipy.optimize.milp`/HiGHS and explicit independent-set witness); `alpha(C7^3)=33`
  (recorded; explicit witness if found; see JSON for status).
- `theta(C7)` via CVXPY SDP matches the closed form `7 cos(pi/7)/(1+cos(pi/7))`;
  `theta(C7^2)=theta(C7)^2` numerically; `theta(G27)=9`; `theta(C5)=sqrt5`.
- Known corner values via entropy: `chibar_f(C7)=7/2` (exact uniform `VP(C7bar)`
  computation: uniform coordinate `omega(C7)/7 = 2/7`); `chibar_f(C5)=5/2`;
  `theta` as above.
- C5 optimal codes: explicit `C5^2` code `{(t,2t)}` of size 5 and the nonlinear
  `C5^4` code of size 25 from `scripts/calibration_suite.py` (re-verified by our own
  conflict check) show `alpha(C5^2)=5`, `alpha(C5^4)=25`, and `sqrt5^2=5`, `sqrt5^4=25`.

### 4.2 W32.3 window numbers (exact rational, `01_framework_window.py`)

| x | y_min = 7/x | theta(C7bar) | sqrt5 | window (G1-tight) |
|---|---|---|---|---|
| 3.2588407547461085 | 2.148003087... | 2.109916264... | 2.236067977... | nonempty |
| 3.30 | 2.121212121... | 2.109916264... | 2.236067977... | nonempty |
| 3.31 | 2.114803625... | 2.109916264... | 2.236067977... | nonempty |
| theta(C7) | 2.109916264...* | 2.109916264... | 2.236067977... | (*limit; open) |

### 4.3 Candidate gates summary

| candidate | domain | C1 | C2-left | C2-right | C3 | C4 | C5 | G27 | C7 | status |
|---|---|---|---|---|---|---|---|---|---|---|
| `C_t`, t>0 | graphs | P | P | open | **fails (1+t>1)** | P | **<sqrt5** | n/a | <theta numerically | [Killed] |
| `C_0=TH(Gbar)` | graphs | P | P | P (theta) | P | P | sqrt5 | 9 (theta) | theta | known |
| `P_k`, k>=2 | graphs | P | P | open | fails | P | **<=1** | n/a | n/a | [Killed] |
| `F_2` (Lasserre-2 closure) | graphs | P | — | — | S1 open | P(if H2) | `>=sqrt5` (F) | open | open | live, blocked on (H3)+(H2) |

*`F_2` C2/C3 are not the right columns: `F_2` is a scalar all-n upper bound, not a
corner; only S1 additivity is missing for it to be a spectral point (not needed for a
Theta bound).*

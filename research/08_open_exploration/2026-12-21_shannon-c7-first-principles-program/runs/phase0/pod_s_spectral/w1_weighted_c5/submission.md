# Submission — `c7-s-w1`: weighted-C5 / type-adaptive route

Worker `c7-s-w1` of Pod S (`c7-pod-s`), first-principles program on `Theta(C7)`.
Write scope: this directory only. All numbers below are produced by the scripts in
`scripts/`; machine-readable data are in `outputs/`.

**Bottom line.** (i) The weighted-pentagon constants are re-verified; (ii) the recorded
reduction from a weighted-C5 fixed-type gap to `Theta(C7) < theta(C7)` is **not
established** — the Step-19 letter inequality has the opposite direction and the
sandwich only bounds the weighted pentagon, not `C7`; (iii) I define and calibrate one new
type-adaptive functional `F_pin` (theta-pinned fractional-Haemers refinement) which is a
valid all-n fixed-type upper bound, exactly pinned on uniform `C5`, and honest about its
two missing lemmas. `F_pin` is live for the weighted-C5 fixed-type question but is
**excluded by W32.3** as a `Theta(C7)` spectral-point engine because it is pointwise
dominated by `theta`.

---

## 1. Conventions and definitions (checked against the record)

All logarithms in this report are **natural** (`ln`). Vrana's paper uses base-2 logarithms;
the quoted record number `lambda(C5,p*)=0.141752247105` is in nats (verified below).

- `V(C5)=Z/5Z`, adjacency `i~j` iff `i-j = +-1 mod 5`.
- For a probability vector `P` on `V(C5)`, the exact `n`-type class is
  `T_P^n = {x in V(C5)^n : |{t : x_t=i}| = n P_i}` and
  `H_n(P) := C5^{boxtimes n}[T_P^n]` is the induced strong-product subgraph.
- Fixed-type capacity (Csiszár–Körner; Vrana 1903.01857 eq. (3),(7)):
  `C(C5,P) = lim_{eps->0} lim_n (1/n) log alpha(C5^{boxtimes n}[T_eps^n(P)])`.
- **Marton's theta entropy** (the convention that reproduces the recorded values):
  ```
  lambda(C5,P) = H(P) + max { sum_i P_i log x_i : x in TH(C5) }
               = H(P) - H_{TH(C5)}(P),
  ```
  where `H(P)=-sum P_i log P_i` and `TH(C5)` is the **standard theta body of C5**
  (orthogonality on *edges*):
  ```
  x in TH(C5) <=> exists 6x6 Y >= 0:
      Y_00=1, Y_{i+1,i+1}=Y_{0,i+1}=x_i, Y_{i+1,j+1}=0 for every edge ij of C5.
  ```
  This is exactly the H22-001 / Track-W SDP
  (`socratic_step22_grand_blackboard/wave1/spectral_architect/README.md:85`;
  `2026-12-18_trackw-smalltype-lp/README.md:79`), and equals Marton's formula
  `lambda(C5,P)=min_{(u_i,c)} sum_i P_i log(1/<u_i,c>^2)` with **`u_i` orthogonal for
  nonadjacent `i,j`** (Lovász's original orthonormal-representation formula), equivalently
  Vrana's `H_{TH(G)}(P)` with his edge-orthogonal `TH(G)` (ref `1903.01857.txt:1152-1161`).
- **Convention trap (C5 vs complement).** `C5` is self-complementary through
  `sigma: i -> 2i mod 5`. If one uses the zero pattern on **nonedges** in the same SDP
  (i.e. "orthogonal whenever nonadjacent" in the direct Gram variable, without the
  theta-body dualization), the value is `lambda(C5,sigma_*P)`, not `lambda(C5,P)`:
  `lambda(C5,P)+lambda(C5,sigma_*P)=H(P)`.
  Our `01`/`04` outputs confirm:
  - `P2=(2,1,1,1,2)/7`: `lambda(P2)=0.759995955286` (edges-zero), `lambda(sigma_*P2)=0.789830090592`;
    sum `=1.549826045878=H(P2)`.
  - `p*`: `lambda(p*)=0.1417522467` (edges-zero), `lambda(sigma_*p*)=0.604266057864`;
    sum `=0.746018304489=H(p*)`.
  The reported numbers `lambda(C5,p*)=0.141752247105` and `lambda(C5,P2)=0.7599959563`
  are the **standard theta-body (edges-zero)** convention. W-01's prose
  (`weighted-c5-type-adaptive/README.md:55-57`: "`u_i⊥u_j` whenever nonadjacent") is the
  complementary convention; its table is nevertheless the standard one. For `C5`, maxima
  over `P` and weighted blow-up formulas are unaffected by relabelling `sigma`, but
  pointwise type values are.
- For integer weights `q=(q_0,...,q_4)`, the weighted blow-up `C5[q]` has independent
  classes of sizes `q_i`, complete bipartite edges between classes `i~j` of `C5`
  (`C5 o (E_{q_i})` as a `G`-join with edgeless fibers).
  `alpha_w(C5[q]^m)=max{|S|_w : S independent in C5^{boxtimes m}}`,
  weight `w(x)=prod_t q_{x_t}`.
- **Weighted theta**:
  ```
  theta_w(q) = theta(C5[q])
             = max { <sqrt(q), X sqrt(q)> : X>=0, tr X=1, X_ij=0 for edges ij of C5 }.
  ```
  This is the SDP used by Step-19 `r3_dual/v2_theta_certs.py` and W-01. Its optimum is
  attained by a block-constant `X` on the blow-up (convexity/automorphism averaging).
- A **spectral point** `f in Delta(G)` (Vrana (S1)-(S4)) is additive under disjoint union,
  multiplicative under strong product, monotone under complement-homomorphisms, `f(K1)=1`.
  Its logarithmic **probabilistic refinement** is
  `F_f(G,P)=lim_n (1/n) log f(G^{boxtimes n}[T_{P_n}^n])`, satisfying Vrana's properties
  (P1)-(P4) (ref `1903.01857.txt:100-132`), and `f(G)=max_P exp(F_f(G,P))`
  (Prop 3.5; ref L484-487). `Theta(G,P)=min_{f in Delta} f(G,P)` (eq. (7), L131).
  `log Theta(G,P)` is denoted `C(G,P)` (eq. (3)-(7)).
- **Important citation check:** Vrana L64-67 lists "the fractional Haemers bound `H_f^F(G)`
  over any field `F`" among spectral points. This contradicts W-01's statement
  (`README.md:132`) that "`H_f` is not a spectral point". Being `>sqrt5` on `C5` is not an
  obstruction: `chi_f(C5)=5/2` is also a spectral point.

---

## 2. Reduction chain: reconstruction and audit

### 2.1 Proven ingredients in the record

1. **Marton bound / Lovász refinement** (Marton 1993; Vrana Prop 3.4, Prop 3.5;
   ref L458-487; `weighted-c5-type-adaptive/README.md:51-68`):
   ```
   C(G,P) <= F_theta(G,P),   F_theta(C5,P) = lambda(C5,P),
   max_P lambda(C5,P) = log theta(C5) = log sqrt5,
   lambda(C5,P)+lambda(C5bar,P)=H(P),
   C(C5,U)=lambda(C5,U)=log sqrt5.
   ```
   For `C5`, `lambda(C5,sigma_*P)=lambda(C5bar,P)` because `sigma` is an isomorphism
   `C5 -> C5bar`; hence the splitting identity in our convention.
2. **Vrana G-join / lexicographic product** (Prop 3.10, ref L569-580, with G-join Def 3.8
   L533-544; the `C5[q]` formula is also quoted in `weighted-c5-type-adaptive/README.md:100-104`
   and `blackboard/r3_pentagon_reduction_digest.md:28`). For `q=(q_i)`:
   ```
   log Theta(C5[q]) = max_{P in Delta(V(C5))} [ C(C5,P) + sum_i P_i log q_i ]
   log theta(C5[q]) = max_{P in Delta(V(C5))} [ lambda(C5,P) + sum_i P_i log q_i ].
   ```
   The second formula is the upper (and, with uniform conditional types, exact) part of
   Prop 3.10 applied to `C5 o (E_{q_i})`, using `log theta(E_{q},P_v)=H(P_v)` for edgeless
   fibers (entropy of the simplex corner).
   **Short proof of the capacity formula (so no gap is hidden in "Prop 3.10"):**
   - Lower bound: if `S subset T_P^m` is independent in `C5^{boxtimes m}`, then
     `S x prod_t E_{q_{x_t}}` is independent in `C5[q]^{boxtimes m}` and has weight
     `|S| exp(m sum_i P_i log q_i)`; take logs, let `m->inf`, and maximize over `P`.
   - Upper bound: an independent set `T subset V(C5[q]^m)` splits by the exact type `P`
     of its `C5^m`-label word; each slice has size `<= alpha(C5^m[T_P^m])`, and all words
     of type `P` have weight `exp(m sum_i P_i log q_i)`; there are `poly(m)` types.
     `log Theta(C5[q]) <= max_P [C(C5,P)+sum P_i log q_i] + o(1)`. Continuity of
     `P -> C(C5,P)` (Vrana Prop 3.4/3.3) closes the limsup.
   The theta formula is the same with `C` replaced by its upper bound `lambda`
   (Vrana Prop 3.10 upper bound `F_theta(C5[q],P) <= F_theta(C5,P_G)+sum P_G(v)H(P_v)`).
   Note `theta_w(q)=exp(log theta_w(q)) = exp(max_P[lambda+P.log q])`, **not**
   `exp(lambda)` alone.
3. **Step-19 pentagon sandwich (Thm D2).** Let `H6` be the pentagon
   `B-A-V-H-D-B` with a pendant `N` attached to `B` and weights
   `B=359,A=19,V=8,H=8,D=26,N=322`, and let `Q=C5[37,19,8,8,26]` be its pentagon core
   (`STEP19_BLACKBOARD_SYNTHESIS.md:56-66`). The **letter inequality** is
   ```
   Theta(C7)^5 >= Theta_w(H6)        [STEP19 L56, "PROVED from raw C7^5 words"].
   ```
   It is a **lower** bound on `Theta(C7)`: codes in `H6^{boxtimes m}` lift to independent
   sets in `C7^{boxtimes 5m}`.
   Merging the pendant `N` into `D` adds edges (gives copies of `N` the neighbourhood of
   `D`), without changing the vertex set, hence produces a graph below `H6[w]` in the
   cohomomorphism order; this yields `P* = C5[359,19,8,8,348]` with
   ```
   Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q).       (D2)
   ```
   The second inequality is the "pendant-peeling" upper bound: for every `m`,
   `alpha_w(H6^m) <= Z_m := sum_j C(m,j) alpha_w(Q^j) 322^{m-j}` (choose the positions
   that are in the pendant; the remaining `Q`-code is independent) and hence
   `lim Z_m^{1/m} = 322 + Theta_w(Q)` (`STEP19 L61-66`; `r3_dual_prover.md:145-183`).
   `theta_w(P*)=367.5885577...`, `theta_w(Q)=45.8177542...`, so `322+theta_w(Q)=367.8177542...`;
   `theta` is pendant-additive (`STEP19 L65`; `r3_dual_prover.md:130-131`).
   Consequence (a) of D2: if one could prove `Theta_w(H6) <= 367.549380` (the C23
   threshold), then `Theta_w(P*) <= 367.549380 < theta_w(P*)`; so **sealing the letter
   route requires a weighted-pentagon strict gap**. Consequence (b): if
   `Theta_w(P*)=theta_w(P*)`, then `Theta(C7)^5 >= Theta_w(H6) >= Theta_w(P*) =
   367.5885577...` gives `Theta(C7) >= 3.2589102247... > C23` (`STEP19 L172-173`).
   Both are about the lower-bound construction route / weighted pentagon, **not** an
   upper bound on `Theta(C7)`.

### 2.2 What actually follows from a strict fixed-type gap

Let `q` be positive integer weights and let `P*` be a maximizer of
`P |-> lambda(C5,P)+P.log q` (for `q=(359,19,8,8,348)`, `P*=p*`, the theta-optimal type;
see §3). Suppose
```
C(C5,P*) < lambda(C5,P*).                                      (GAP)
```
Then:
1. By `C<=lambda` everywhere, `max_P [C(C5,P)+P.log q] <= max_P [lambda(C5,P)+P.log q]
   = log theta_w(q)`.
2. At a maximizer `P*` of the continuous function `lambda(P)+P.log q`, upper
   semicontinuity/continuity of `C` and compactness of the simplex upgrade strictness at
   `P*` to a strict global gap **provided `P*` is the unique maximizer** (or (GAP) holds
   at every maximizer):
   ```
   max_P [C(C5,P)+P.log q] < log theta_w(q),
   ```
   hence `Theta_w(C5[q]) < theta_w(q)` by the G-join formula.
   *Minor gap in the record:* uniqueness of the maximizer is not proved there; for
   `p*` it is implicit in the SDP differentiability/gradient check (we verify the
   gradient at `q` equals `p*` to `9.4e-9`). Without uniqueness one must assume the gap
   at all maximizers.
3. By Zuiddam's theorem there then exists a spectral point `f in Delta(G)` with
   `f(C5[q]) < theta(C5[q])`. This is a genuinely new value on the weighted blow-up
   (a graph of 742 vertices), not a point below `theta` on `C7`.

**This is everything that follows.** In particular, `Theta(C7)` is untouched.

### 2.3 Where the recorded S1 reduction fails

`spectral_synth/README.md:120` says:
> "If `C(C5,p*)<lambda(C5,p*)` then `Theta_w(P*)<theta_w(P*)`, and the Step-19 pentagon
> sandwich (Thm D2: `Theta_w(P*) <= Theta_w(H6) <= 322+Theta_w(Q)`) gives `Theta(C7)<theta`.
> Zuiddam then produces a point `f in Delta(G)` in the window."

and `STEP21_SYNTHESIS.md:89-93` (Bridge A) says:
> "Step 19 Thm D2: `Theta(C7) <= Theta_w(H6) <= 322 + Theta_w(Q)` via the `P*` sandwich;
> Vrana's type-adaptive capacity: if `C(C5,p*)<lambda(C5,p*)`, then
> `Theta_w(P*)<theta_w(P*)` and a new spectral point in the W32.3 window follows."

There are three distinct problems:

1. **Wrong inequality direction and missing fifth power.** Step-19's proved letter
   inequality is `Theta(C7)^5 >= Theta_w(H6)` (`STEP19 L56`), a lower bound. Bridge A
   writes `Theta(C7) <= Theta_w(H6) <= ...`, which is the reverse direction and drops
   the fifth power. The sandwich D2 is
   `Theta_w(P*) <= Theta_w(H6) <= 322+Theta_w(Q)`; it bounds the weighted pentagon
   capacities from above and gives no upper bound on `Theta(C7)`. The only inequality
   linking `H6` and `C7` in the record is the lower-bound direction.
2. **Zuiddam is applied circularly.** Zuiddam's theorem `Theta(G)=min_{f in Delta} f(G)`
   only produces a spectral point `f` with `f(C7)<theta(C7)` if `Theta(C7)<theta(C7)` is
   already known. A point with `f(C5[q])<theta(C5[q])` does not by itself give any value
   on `C7`. The Step21 sentence "a new spectral point in the W32.3 window follows" has no
   supporting construction.
3. **W32.3 complement-sacrifice obstruction.** Let `f in Delta(G)` be any spectral point
   with `f(G)<=theta(G)` for all finite graphs `G` (for example any refinement built by
   strengthening the theta SDP, or the min `F_pin` below). Then
   `f(C7bar)<=theta(C7bar)=7/theta(C7)`. Since `C7 x C7bar` contains a `K7`,
   `f(C7) f(C7bar) = f(C7 x C7bar) >= f(K7)=7`, hence `f(C7)>=theta(C7)`. Combined
   with `f<=theta`, `f(C7)=theta(C7)`.
   **Therefore no spectral point pointwise bounded by `theta` can strictly beat `theta`
   on `C7`.** A strict-branch point must exceed `theta` on `C7bar` (the W32.3
   "complement-sacrifice window": for `x=f(C7)<theta(C7)`,
   `y=f(C7bar) in (7/x, min(f(C5),7/3)]`, hence `y>7/theta(C7)=2.109916264...`).
   A weighted-pentagon gap might in principle produce a spectral point not dominated by
   `theta` (the record does not construct it, and its value on `C7` would be unknown),
   but nothing in S1/D2 controls `f(C7)`.

**Audit verdict.** The proven implication chain stops at
`(GAP at p*) => Theta_w(C5[q]) < theta_w(C5[q]) => new spectral point on C5[q]`.
The claimed final implication to `Theta(C7)<theta(C7)` is **not established**; the
Step-21 Bridge A line is a recorded direction error. The weighted-pentagon fixed-type
question remains a legitimate open core (and a route to breaking C23 via lower bounds),
but it is not by itself a strict-upper-bound route for `C7`.

### 2.4 Normalization audit (errata)

| item | record / message | verified value |
| :--- | :--- | :--- |
| `q` sum | lead message says 725; Step-19/W-01 `742` | `359+19+8+8+348=742` |
| `p*` | lead message says `q/742` | `p*=(0.7009033385,0.0131837240,0.0102275579,0.0084503708,0.2672350087)` is the **theta-optimal gradient**; `q/742=(0.4838274933,0.0256064690,0.0107816712,0.0107816712,0.4690026954)` |
| log base | Vrana uses base 2 | all record/numeric `lambda` values are natural log (nats) |
| `theta_w` identity | some prose writes `theta_w=exp(lambda)` | `theta_w(q)=exp(lambda(C5,p*)+sum p*_i log q_i)=367.5885577...`; `exp(lambda)=1.1523` |
| orthogonality | W-01 prose: nonadjacent-orthogonal | reported numbers match edges-zero theta body; nonadjacent-zero gives `lambda(C5,sigma_*P)` |
| `lambda` values | record `p*: 0.141752247105`, `P2: 0.7599959563` | ours: primal SDP `0.141752246725` / dual-at-`q` `0.141752247215`; `P2: 0.759995955286` |

---

## 3. Exact computations

### 3.1 `lambda(C5,P)` for `U`, `P2`, `p*`

Outputs `01_lambda_c5.json`, `04_lambda_dual_cert.json`. Method 1: solve the theta-body
SDP of §1 with `cp.log` (CLARABEL and SCS). Method 2: the Legendre dual
```
lambda(C5,P) = inf_{s in R^5} [ log theta_w(e^s) - P.s ],
```
valid because `s |-> log theta_w(e^s)` is convex and `log theta_w(e^s)=max_Q[lambda(Q)+Q.s]`.
At an interior optimizer `s*`, `P` is the gradient of `log theta_w(e^s)`:
`P_i = sqrt(w_i) (X sqrt(w))_i / theta_w(w)`, `w=e^{s*}`.
This gives an independent dual certificate (a weight vector `w` and SDP optimum).

| P | `H(P)` | `lambda` primal SDP | `lambda` dual certificate | dual weight `w` | checks |
| :--- | ---: | ---: | ---: | :--- | :--- |
| `U=(1,1,1,1,1)/5` | `1.609437912434` | `0.804718956218` | `0.804718956217` | `(1,1,1,1,1)` | exact `=0.5 log 5`; `theta_w(w)=sqrt5` |
| `P2=(2,1,1,1,2)/7` | `1.549826045878` | `0.759995955286` | `0.759995955286` | `(1,0.60722379,0.53879626,0.60722377,1)` | `max|grad-P2|=1.5e-8`; `e^lambda=2.1383...`; record Track-W `0.7599959563` |
| `p*` | `0.746018304489` | `0.141752246725` | `0.141752247215` | `q=(359,19,8,8,348)` | `max|grad-p*|=9.4e-9`; record `0.141752247105` |

For `p*`, the lead's anchor `0.1417522586` is the identity evaluation
`log theta_w(q)-sum_i p_SDP,i log q_i` using the SDP gradient `p_SDP` from `02`; the
direct theta-body SDP gives `0.1417522467`, the dual-at-`q` gives `0.1417522472`, and
the record is `0.141752247105`. All agree to `~1e-8`; the small spread is solver
tolerance in `p_SDP`, not a normalization difference.

Splitting checks `lambda(P)+lambda(sigma_*P)=H(P)`:
`U: residual 1.9e-12`; `P2: 1.9e-13`; `p*: 1.0e-10`.
Complement-convention values (`nonedges` zero) are `U:0.804718956246`,
`P2:0.789830090593`, `p*:0.604266057866` — as expected they equal
`lambda(C5,sigma_*P)` (verified in `04` to `1e-12`).

The dual certificate structure is the reusable object: for each `P`, `w` (equivalently
`s=log w`) and the optimal weighted-theta matrix `X` give `theta_w(w)`, and
`log theta_w(w)-P.log w = lambda(P)`. For `p*`, `w=q` is exactly the weighted-pentagon
weight vector; for `P2` the optimizer is the symmetric `w` in the table; for `U`,
`w=1` by `D5` symmetry.

### 3.2 Weighted theta `theta_w(q)` and exact rational bracket

Output `02_weighted_theta.json`.

- `q=(359,19,8,8,348)`:
  - CLARABEL `theta_w=367.588557738870`, SCS `367.588635212584`.
  - W-01 value `367.588557738875` (agrees to `5e-12`).
  - exact rational **PD** primal/dual certificates (same `v2` construction as
    `r3_dual/v2_theta_certs.py`: lower `Y=[[1,x^T],[x,X]]` PD with edge zeros; upper
    `M` PD) give here `367.588533658 <= theta_w <= 367.589300160`; Step-19 record
    bracket `[367.588537328, 367.589300180]` (our rounded lower certificate happens to be
    slightly weaker; both contain the SDP value).
  - `p` from the SDP optimal `X`: `(0.7009033291,0.0131837250,0.0102275548,
    0.0084503762,0.2672350149)`; vs record `p*`: max abs diff `9.4e-9`.
  - `lambda(C5,p*)` from the G-join identity: `log theta_w(q)-p*.log q=0.141752247215`
    (matches direct lambda). `exp(lambda + p*.log q)=367.58855756`.
  - 5th root `theta_w^{1/5}=3.258910224771882`.
- uniform `q=(1,1,1,1,1)`: CLARABEL `2.236067977500`; exact rational bracket
  `[2.236067860,2.236068580]`; exact `sqrt5`.
- `Q`-core `q=(37,19,8,8,26)`: CLARABEL `45.817754244583`; exact bracket
  `[45.817751532,45.817764230]` (matches `r3_dual/v2_out.txt`).
- `q=(2,1,1,1,2)` (shape of `P2`): `theta_w=3.196557593744` (record only; not needed).

### 3.3 Exact weighted independence numbers

Output `03_exact_weighted_alpha.json` (q=(359,19,8,8,348)).

| m | `alpha_w` | method | witness check | rate `alpha_w^{1/m}` | rate / `theta_w` | mass `alpha_w/theta_w^m` |
| ---: | ---: | :--- | :--- | ---: | ---: | ---: |
| 1 | 367 | exhaustive independent sets of `C5` | witness `{0,2}`, weight 359+8 | 367.000000 | 0.998398868 | 0.998398868 |
| 2 | 134,753 | exhaustive independent sets + HiGHS MILP optimal | 5-word diagonal code; exact weight re-summed | 367.087183 | 0.998636044 | 0.997273948 |
| 3 | 49,475,407 | HiGHS MILP `status=0` (optimal), `mip_gap=0` | 10-word witness rechecked independent, exact integer weight 49,475,407 | 367.110206 | 0.998698676 | 0.996101107 |

Reference values: `theta_w^1=367.588558`, `theta_w^2=135121.347781`,
`theta_w^3=49669061.350382`; `C23^5=367.549380074978`; required rate share for C23
`367.549380074978/367.588557738870=0.999893419795` (99.989342%). The m=3 MILP
objective printed as `49475407.000000075` in float; the returned witness weight is exact
integer `49475407` (all weights are products of integers and sum exactly in Python ints).

---

## 4. New type-adaptive functional: theta-pinned fractional-Haemers `F_pin`

### 4.1 Definition

Let `H_f^{F2}(G)` be the fractional Haemers bound over `F2` (or any fixed field;
`H_f^F(G)=inf_{b>=1} H^F(G[Kbar_b])^{1/b}`); it is a **spectral point** (Vrana
1903.01857:64-67; Bukh–Cox). Let
- `F_theta(G,P) := log` probabilistic refinement of `vartheta`, equivalently the
  entropy of `TH(G)`; for `G=C5`, `F_theta(C5,P)=lambda(C5,P)`.
- `F_Hf(G,P) := log` probabilistic refinement of `H_f^{F2}`:
  ```
  F_Hf(G,P) = lim_{n} (1/n) log H_f^{F2}(G^{boxtimes n}[T_{P_n}^n])
  ```
  (Vrana Prop 3.4; this is the object W-01 only tested at n=2 exact types).
Now define, on all finite graphs `G` and `P in Delta(V(G))`,
```
F_pin(G,P) := min{ F_theta(G,P), F_Hf(G,P) },
f_pin(G)   := max_{P in Delta(V(G))} exp(F_pin(G,P)).
```
Restricted to `(C5, type P)`, this is the **theta-pinned fractional-Haemers**
functional: the theta value is the exact uniform pin, and `H_f` supplies a possibly
smaller type-dependent bound (the `H_f` spectral point is stronger than `theta` on some
graphs such as `G27`, where `H_f<=7<9=theta`).

### 4.2 Laws proved

1. **Upper bound on type classes.** For every finite `G` and `P in Delta(V(G))`,
   `alpha(G^{boxtimes n}[T_{P_n}^n]) <= f(G^{boxtimes n}[T_{P_n}^n])` for any spectral
   point, so by Vrana Prop 3.4 / Fekete:
   ```
   C(G,P) := limsup_n (1/n) log alpha(G^{boxtimes n}[T_{P_n}^n]) <= F_theta(G,P),
                                                                       <= F_Hf(G,P).
   ```
   Hence `C(G,P)<=min(F_theta,F_Hf)=F_pin(G,P)`, i.e.
   `alpha(G^{boxtimes n}[T_{P_n}^n]) <= exp(n F_pin(G,P)+o(n))`.
   (For exact rational types, `(1/n) log alpha(H_n(P)) <= F_pin(G,P)+o(1)`.)
2. **Exact uniform-C5 pin / normalization.**
   - `F_theta(C5,U)=lambda(C5,U)=log sqrt5` (Marton/Vrana; also our SDP `01`).
   - `F_Hf(C5,U)>=C(C5,U)=log sqrt5` because `H_f` upper-bounds `alpha`.
   - Therefore `F_pin(C5,U)=min(log sqrt5, F_Hf(C5,U))=log sqrt5`.
   - `F_pin(C5,P)<=F_theta(C5,P)<=log sqrt5` for all `P`, with equality at `U`; hence
     `f_pin(C5)=max_P exp(F_pin(C5,P))=sqrt5`. **Exactly `sqrt5` on uniform C5.**
3. **Concavity (P1).** `F_theta` and `F_Hf` are concave in `P` (Vrana Thm 1.1 (P1));
   pointwise minimum of concave functions is concave. (`H-F_pin` concavity is not claimed
   and is not needed for the upper bound.)
4. **Monotonicity under type-respecting homomorphisms (P4).** Both `F_theta` and `F_Hf`
   satisfy: for a cohomomorphism `phi` (homomorphism between complements) and
   `P in Delta(V(H))`, `F(H,P)<=F(G,phi_*P)`. Pointwise min preserves this inequality:
   `min(F_theta(H,P),F_Hf(H,P)) <= min(F_theta(G,phi_*P),F_Hf(G,phi_*P))`.
   For `(C5,P)` this includes `D5`-equivariance
   `F_pin(C5,g_*P)=F_pin(C5,P)` for all automorphisms `g in Aut(C5)`.
5. **Positive control `G27`.** `F_pin(G27,P)<=F_Hf(G27,P)`, so
   `f_pin(G27)<=max_P exp(F_Hf(G27,P))=H_f^{F2}(G27)<=H^{F2}(G27)<=rank_Q(I-A_{G27})=7`
   `<9=theta(G27)` (our `05` computes `rank(I-A)=7`, `theta=9`, `theta'=9`; record
   calibration `H_f(G27)=7`).
6. **Corridor lower bound.** Since `C(G,P)<=F_pin(G,P)` and `Theta(G)=max_P C(G,P)`,
   `f_pin(G)>=Theta(G)`; in particular `f_pin(C7)>=Theta(C7)`, and
   `f_pin(G)<=theta(G)` pointwise.
7. **Not the killed n=2 relaxation.** W-01 tested finite `n=2` exact types with `b_2^F(P)`;
   `F_pin` is an asymptotic functional with a hard uniform-C5 pin. Its finite-level
   analogues agree with W-01/H22 at n=2,3 (all type graphs are alpha-tight), but the n=2
   negative screen does not refute `F_pin`.

### 4.3 Laws not proved / exact missing lemmas

1. **Evaluation lemma (E) — the open core.**
   ```
   (E):  exists P in Delta(V(C5)) and eps>0 such that
         F_Hf(C5,P) <= lambda(C5,P) - eps,
   ```
   equivalently `F_pin(C5,P) <= lambda(C5,P)-eps`. Candidate `P=p*`.
   A finite-level sufficient condition would be a uniform-in-n bound
   ```
   exists P, eps>0, N0: for all n>=N0 and all rational P_n -> P,
       (1/n) log H_f^{F2}(C5^{boxtimes n}[T_{P_n}^n]) <= lambda(C5,P) - eps,
   ```
   or an explicit all-n dual certificate for the fractional-Haemers LP on type classes.
   The only available finite data are negative screens: W-01/H22 found
   `H_f^F(H_n(P))=alpha(H_n(P))` for all exact n=2,3 types, and our `06` shows
   `theta(H_n(P))=alpha(H_n(P))` for all 120 exact types n=2,3,4 and
   `alpha(H_6((2,1,1,1,1)))=45` (theta 45.00031). These say every `R<=theta` is
   alpha-tight at those finite levels; they do not decide (E).
   **Numerical target:** to beat C23 through `q=(359,19,8,8,348)` one needs
   `Theta_w(C5[q])<C23^5=367.54938`, i.e. a drop of at least
   `log(theta_w/C23^5)=1.0659e-4` nats from `log theta_w=5.906964263`; at `p*`,
   `lambda(p*)=0.141752247`, so this is roughly `0.1416456` if only the `p*` term matters
   (matches H22-001 line 89's "1.1e-4 nat requirement"). A gap smaller than this does not
   yet break C23.
2. **Tensor subadditivity (Vrana (P2)) for `F_pin`.** For `F_theta` and `F_Hf`
   separately, Vrana Prop 3.7 gives
   `F_i(G x H,P) <= F_i(G,P_G)+F_i(H,P_H)`.
   The pointwise minimum does **not** inherit this: from `a<=b+c` and `a'<=b'+c'` one gets
   only `min(a,a') <= ?`; indeed `min(a,a') <= min(b+c,b'+c')` is not implied by
   `a<=b+c, a'<=b'+c'` (the two minima may be attained in opposite components). We do not
   have a proof (or counterexample) for `F_pin`. If (P2) held (and (P3) additivity under
   disjoint unions / `F(K1)=0`, which holds), Vrana Thm 1.2 would make `f_pin` a spectral
   point. **This is the second exact missing lemma.**
3. **Consequence of (2).** Without (2), `f_pin` is only a *candidate* spectral point;
   with (2) and (E), it would be a new spectral point with `f_pin(C5)=sqrt5`,
   `f_pin(G27)<=7`, and `f_pin(C5[q])<theta(C5[q])`. But see §4.4: by W32.3 it still
   cannot have `f_pin(C7)<theta(C7)` because `f_pin<=theta` pointwise.
4. **W32.3 exclusion theorem (proved).** For any spectral point `f<=theta` pointwise,
   `f(C7)=theta(C7)`:
   ```
   f(C7bar) <= theta(C7bar)=7/theta(C7),
   f(C7) f(C7bar) = f(C7 x C7bar) >= f(K7)=7
   => f(C7) >= theta(C7); with f<=theta => f(C7)=theta(C7).
   ```
   Hence `F_pin` (and every θ-strengthening relaxation) is **excluded as a strict
   Theta(C7) spectral-point route**. The weighted-C5 fixed-type gap remains its only
   target. A successful strict-branch spectral point must be *above* `theta` on `C7bar`
   (W32.3 window: `x in [Theta_lo,theta)`, `y in (7/x, min(c,7/3)]`; if `c=sqrt5`,
   `y in (7/x, sqrt5]`).

### 4.4 Calibration summary

**C5 uniform (exact).** `lambda(C5,U)=log sqrt5`, `F_pin(C5,U)=log sqrt5`,
`f_pin(C5)=sqrt5`; `alpha(C5^m)=2,5,10` for m=1,2,3 vs `theta^m=2.236,5,11.180`
(finite deficits close to equality at m=2; the limit is exact).

**G27.** `alpha(G27)=6` (HiGHS MILP optimal); `theta(G27)=9.0000000000`;
`theta'(G27)=9.0000000007` (Schrijver nonnegativity adds nothing); `rank(I-A)=7`
(Haemers fitting matrix, eigenvalues `10^1,1^20,(-5)^6`), so `H_f<=H<=7<9`. The
fractional-Haemers spectral point passes the positive control; `f_pin(G27)<=7`.

**W32.3 window** (`c=f(C5)=sqrt5`, G1-tight; `theta(C7)=3.317667207394`,
`theta(C7bar)=2.109916264175`):

| `x=f(C7)` | `y_min=7/x` | `y_max=c=sqrt5` | excess over `theta(C7bar)` |
| ---: | ---: | ---: | ---: |
| 3.258840754746 | 2.148003086621 | 2.2360679775 | 3.809e-02 |
| 3.260000000000 | 2.147239263804 | 2.2360679775 | 3.732e-02 |
| 3.265544000000 | 2.143593839189 | 2.2360679775 | 3.368e-02 |
| 3.270000000000 | 2.140672782875 | 2.2360679775 | 3.076e-02 |
| 3.280000000000 | 2.134146341463 | 2.2360679775 | 2.423e-02 |
| 3.300000000000 | 2.121212121212 | 2.2360679775 | 1.130e-02 |
| 3.310000000000 | 2.114803625378 | 2.2360679775 | 4.887e-03 |
| 3.317667207394 | 2.109916264175 | 2.2360679775 | 0 |

Because `f_pin<=theta`, `f_pin(C7bar)<=2.109916264`, so it cannot lie in this window;
this is the quantitative form of the exclusion in §4.3(4). (The window is the
complement-sacrifice obstruction `STEP21 spectral_synth/README.md:47-67`; our candidate
fails it by construction, not for lack of numeric precision.)

**Finite-level weighted test** (`q=(359,19,8,8,348)`, `theta_w=367.588557738870`):

| m | exact `alpha_w` | candidate upper bound `theta_w^m` | `alpha_w/theta_w^m` | rate/`theta_w` |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 367 | 367.588558 | 0.998398868 | 0.998398868 |
| 2 | 134,753 | 135,121.348 | 0.997273948 | 0.998636044 |
| 3 | 49,475,407 | 49,669,061.350 | 0.996101107 | 0.998698676 |

All exact alpha values satisfy the candidate upper bound (trivially, since `alpha_w` is
bounded by the θ of the weighted pentagon, and `F_pin<=lambda` cannot worsen it). No
numerical drop below `theta_w` is obtained; a strict gap would require (E) with margin
`>=1.066e-4` nats as above. C23 threshold is `(C23)^5=367.549380074978`, i.e. required
rate share `0.9998934198`.

**Exact type-class laboratory** (`06_type_class_calibration.json`):
- all 15 n=2 types: `theta(H_2(P))=alpha(H_2(P))` (max abs gap `1.7e-11`);
- all 35 n=3 types: equal (max gap `1.7e-11`; H22-001 also has `H_f=alpha` for n=2,3);
- all 70 n=4 types: equal (max gap `7.0e-11`);
- n=6 type `(2,1,1,1,1)/6`: `N=360`, `E=4320`, `alpha=45` exact (HiGHS, gap 0);
  Track-W SCS `theta=45.00031`. So any valid relaxation `R<=theta` is alpha-tight at
  these finite types; finite-level screens cannot decide (E).

**Uniform C5 finite α (MILP exact):** `alpha(C5^m)=2,5,10` for `m=1,2,3`;
`theta^m=2.23607,5,11.18034`; C5^2 is an exact equality point.

### 4.5 Relation to W-01 and secondary exploratory relaxations

- **W-01's logical kill is not valid for the asymptotic refinement.** W-01
  (`weighted-c5-type-adaptive/README.md:132,219-242`) says `H_f` is not a spectral point
  and rejects the type-refined fractional-Haemers relaxation because
  `H_f(C5)=5/2 != sqrt5` and `H_f(C5^2)>=21/4 != 5`. But:
  (a) `H_f^F` **is** a spectral point (Vrana L64-67);
  (b) the calibration required by the program is for the *type refinement*
  `F_Hf(C5,U)=lim_n (1/n) log H_f(C5^{boxtimes n}[T_U^n])`, which lies in
  `[C(C5,U), log H_f(C5)]=[log sqrt5, log(5/2)]`; `H_f(C5)=5/2` is the unrefined value,
  not `F_Hf(C5,U)`;
  (c) the correct comparator in any finite-n test is `e^{n lambda(C5,P_n)}`, and W-01's
  n=2 table already showed equality at the nearest types. The n=2 negative screen and
  exact LP certificates remain valid finite-level data; the inference that the asymptotic
  fractional-Haemers relaxation is killed does not follow.
  Our `F_pin` repairs the uniform normalization by the explicit `min` with `F_theta`.
- **Secondary: strengthened-theta type-adaptive rates.**
  Let `R` be any graph parameter with `alpha<=R<=theta` (e.g. Schrijver `theta'`,
  Lasserre level-2/SOS bound, or a future SDP strengthening) and define
  `F_R(C5,P)=limsup_n (1/n) log R(C5^{boxtimes n}[T_{P_n}^n])`. By the squeeze
  `alpha<=R<=theta` and `C(C5,U)=lambda(C5,U)=log sqrt5`, **every** such `R`
  automatically satisfies `F_R(C5,U)=log sqrt5` exactly (uniform pin without extra
  work), and `C<=F_R<=lambda`. Hence `F_R` is a valid type-adaptive upper bound; the
  open lemma is a uniform-in-n dual/SOS certificate that `F_R(C5,P*)<lambda(C5,P*)`.
  However, by §4.3(4) no such `R<=theta` can be a strict-branch spectral point on `C7`.
  Finite lab: Schrijver `theta'=theta` on C5, C5bar, C7, C7bar, G27 and on all exact
  type graphs n=2,3,4 (differences `<=7.2e-10`); so `theta'` gives no separation.
  Lasserre level-2 finite values computed in `scripts/explore_lasserre2.py`:
  `L2(C5)=2.000000034`, `L2(C7)=2.999999996` (alpha-tight at n=1); type-class L2 SDPs
  at the needed n are large and were not run (lab only, not a candidate result).
- **All kills / negative screens (explicit list).**
  1. **Schrijver `theta'` type-adaptive rate:** killed on every tested symmetric graph
     (`theta'=theta` on C5, C5bar, C7, C7bar, G27 to `<=7.2e-10`) and on all exact type
     graphs n=2,3,4. No separation from θ.
  2. **Lasserre level-2 type screen:** killed as a strict-C7 route by W32.3
     (`L2<=theta` pointwise, so any spectral point it produces is θ-dominated). Finite
     lab `L2(C5)=2.000000034`, `L2(C7)=2.999999996`; no type-class L2 screen was run
     (would be huge), and no all-n/submultiplicative law is available.
  3. **n=2,3,4 exact type classes:** `theta(H_n(P))=alpha(H_n(P))` on all 120 exact
     types (max numeric gap `7.0e-11`), and W-01/H22 already have `H_f=alpha` at n=2,3.
     Thus **every** valid relaxation `R<=theta` is alpha-tight at these finite levels;
     there is no finite-level deficit to claim. The finite `theta`-vs-`e^{n lambda}`
     deficits (`45` vs `108`, `105` vs `204.4`) are the known convergence to the
     Marton limit (Track-W README §0), not gaps.
  4. **n=6 special type `(2,1,1,1,1)/6`:** exact `alpha=45` (HiGHS, gap 0) vs Track-W
     `theta=45.00031`; again θ-tight, no finite relaxation drop possible.
  5. **S1/Bridge-A reduction:** not established; the weighted-pentagon fixed-type
     question remains live as a weighted-C5 / C23-lower-bound core, but the recorded
     implication to `Theta(C7)<theta` is a direction error.
- **Statuses.**
  - `F_pin`: **LIVE** for (E) on weighted C5; **EXCLUDED** by W32.3 as a θ-dominated
    spectral-point route to `Theta(C7)<theta`; its two missing lemmas are (E) and (P2).
  - `F_R` with `theta'`: **killed** on tested graphs (equals theta); with Lasserre/SOS:
    **killed as a θ-dominated C7 route** by W32.3; type-class L2 evaluation not run.
  - S1/Bridge-A reduction: **not established**; see the kills list above.

---

## 5. Reproducibility and file map

Scripts are self-contained and run with the mandated environment:

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w1_weighted_c5/scripts
for s in 01_lambda_c5.py 02_weighted_theta.py 03_exact_weighted_alpha.py \
         04_lambda_dual_cert.py 05_calibration.py 06_type_class_calibration.py \
         07_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

- `01_lambda_c5.json`: λ SDP values, both zero patterns, CLARABEL+SCS, splitting checks.
- `02_weighted_theta.json`: θ_w values/p*/exact rational brackets for P*, uniform, Q.
- `03_exact_weighted_alpha.json`: exact α_w m=1,2,3, witnesses, MILP bounds, thresholds.
- `04_lambda_dual_cert.json`: dual weights/certificates and splitting identities.
- `05_calibration.json`: C5, G27, Schrijver θ', W32.3 window, finite weighted/uniform C5.
- `06_type_class_calibration.json`: all exact type-class θ vs α (n≤4) and n=6 special.
- `summary.json`: aggregate of the above.
- `explore_theta_prime.py`, `explore_lasserre2.py`: exploratory finite lab scripts.

No files outside this directory were modified. No git commands, no package installs,
no compiled binaries, no `__pycache__` created in the write scope.

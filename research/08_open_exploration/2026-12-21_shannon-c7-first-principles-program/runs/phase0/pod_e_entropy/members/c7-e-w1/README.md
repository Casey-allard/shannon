# c7-e-w1 — Track C1: all-n entropy architecture and a global-minimizer two-replica entropy inequality

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Role | Track C1: all-`n` C1/SP/G2 entropy architecture; global-minimizer entropy inequalities |
| Status | **candidate** (one explicit nonlinear inequality with exact finite calibration; one missing all-`n` lemma; unscaled constant-beta form refuted by scaling) |
| Candidate | **TRMI(1/8)**: `Delta_n(s) >= (1/8) * I_q(X;Y) / n` for all `n`, all `s in [u1, 3/5]`, all global minimisers `p` of `m_n(s)` |
| Corridor | unchanged; this file proves **no** bound on `Theta(C7)`. Finite numbers are laboratory data, never a `Theta(C7)` bound. |

---

## 0. Outcome in one screen

1. **Definitions are locked** (natural logarithms throughout; exact constants in §1):
   `W_s = I + s A(C7)`, `m_n(s) = min_{p in Delta_{7^n}} p^T W_s^{tensor n} p`,
   `u1 = 1/(2 cos(pi/7)) = 0.5549581320873712...`,
   `vartheta = 7 cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954...`,
   `m_n(u1)=vartheta^{-n}`, `m_n(1)=1/alpha(C7^{boxtimes n})`.
   The two-replica law is `q(x,y)=p_x p_y (W_s^{tensor n})_{xy}/m_n(s)`, with overlap
   `a(x,y)=#{i: x_i ~ y_i}` (adjacent, **not** equal), response kernel
   `K_{xy}=p_y W_{xy}/m`, and `I_q(X;Y)` is the mutual information of `(X,Y)~q`.
2. **Exact calibration was computed and independently checked.**
   - `n=1`: complete exact rational KKT branch classification:
     Branch A (support 5) on `(u1, s_A]`, Branch B (support 4) on `[s_A,1]`,
     with `s_A=(sqrt(5)-1)/2 = 0.6180339887...`. At `s=3/5`:
     `m_1=31/101`, `p=(25,10,10,25,0,31,0)/101` on `{0,1,2,3,5}` (cyclic representative),
     `Delta_1=0.330530804066`, `I_q=1.063664628513`.
     Algebraically in `Q(x)`, `x=2cos(pi/7)`, `u1=1/x=-x^2+x+2`, and
     `m_A(u1)=1/vartheta=(5+2x-2x^2)/7`.
   - `n=2`: `m_2(3/5)=143104/1534511 = 0.09325707016762995`, attained at the exact
     rational S20 KKT vector (support 20; all weights >0, exact KKT residual 0,
     exact minimum off-support slack `51358/7672555 = 0.006693728491`). Full
     table of exact rational `m_2(s)` at rational `s` is in §2.2.
   - `n=3`: `p*` at `s=3/5` re-verified exactly: support 87,
     `m*=2218112/77998197 = 0.028437990688425785`, exact on-support residual 0,
     off-support min slack `1833619/1949954925 = 0.000940339172199 > 0`,
     `Delta_3=0.162790202898`, `C1=+0.395917719565`, `Phi_3=2.033424745178`.
   - Master `s=3/5` table (§2.4): `Delta_n ` = .33053, .18154, .16279;
     `I_q/n` = 1.06366, 1.10962, 1.12046.
3. **Proposed one inequality: TRMI(1/8).**
   `Delta_n(s) >= beta * I_q(X;Y)/n` with `beta=1/8`, for all global minimisers
   and `s in [u1,3/5]`. The `/n` is essential: `I_q = Theta(n)`, so a constant-beta
   inequality without `/n` is impossible (proved in §3.2; fails for every `n >= 15`
   already with our constants). With `/n` the inequality is closed under products.
   - It holds at **all computed window minimisers** `n=1,2,3`, with minimum ratio
     `Delta_n / (I_q/n) = 0.1452883` at `n=3`, `s=3/5` (p*). Even `beta=1/7` holds
     on the window data (`min=0.145288 > 0.142857`), but `1/8` is our stated target.
   - Exact checks: rational exact arithmetic + rigorous log bounds at `n=2`,
     `s=14/25, 29/50, 3/5, 5/8, 13/20` and at `n=3`, `s=3/5` (p*), all `G>0`
     (`G := H(p)+ln m - beta I_q`); at `n=1` a rigorous rational interval
     certificate on the exact Branch A proves `G(s)>0` on `[r0,3/5]`,
     `r0=277479/500000 < u1`, with minimum lower bound `0.194528803265` for
     `beta=1/8` (and `0.175560824760` for `beta=1/7`).
   - It **fails outside the window**: at `s=1` for every `n`, where uniform laws on
     maximum independent sets are global minimisers with `Delta_n(1)=0` but
     `I_q=ln alpha_n>0` (exact obstruction: `G=-beta ln alpha_n <0` for
     `n=1,2,3`, `alpha_1=3`, `alpha_2=10`, `alpha_3=33`). Numerically it also fails
     at `n=2, s=7/10,4/5,9/10` (exact KKT points) and `n=3, s=0.62,0.625,0.70`
     (strict local KKT candidates).
4. **Tensorisation / induction.** On product minimisers `p1 tensor p2` with
   `m_{n1+n2}=m_{n1}m_{n2}`, `n Delta_n` and `I_q` are additive, so TRMI(1/8)
   tensorises exactly. It does **not** give an all-`n` proof because non-product
   global minimisers exist: `m_3(3/5)=0.028437990688 < m_1(3/5)m_2(3/5)=0.028623457180`,
   and `p*` has support 87, not `5*20=100`.
5. **Secondary ratios** (at `s=3/5`, `n=1,2,3`; full table §3.7):
   `Delta/(Var_q(a)/n) = 1.86659, 1.14842, 1.09309`; it holds at all computed
   window minimisers, but it is **not an identity**: it fails at 5/99 `n=2` and
   24/60 `n=3` non-global local KKT minima at `s=3/5` (minimum ratios 0.8216, 0.6972),
   and at `n=2` global candidates `s=0.70,0.80,0.90` (ratio about 0.989). Status:
   calibrated window conjecture / requires global minimality, not a theorem.
6. **Exactly one missing all-`n` lemma:** TRMI(1/8) itself for all `n` and all
   `s in [u1,3/5]` (equivalently, any other proof of a positive `n`-uniform
   entropy floor). No claim of a `Theta(C7)` bound is made.

---

## 1. Definition sheet (natural logarithms)

All entropy-like quantities use natural logarithms `ln`; `log` never means base 2.
States are words `x=(x_1,...,x_n) in {0,...,6}^n`; index convention is base-7
lexicographic, `index(x)=sum_{i=1}^n x_i 7^{n-i}`, matching the prior checkpoint
`checks/lock_target.py`. `C7` has vertices `Z_7` and edges `i ~ j` iff
`i-j = ±1 mod 7`. `A(C7)` is its adjacency matrix.

### 1.1 The sequence `m_n(s)` and the threshold `u1`

- `W_s = I_7 + s A(C7)`, `s>0`; `W^{(n)}_s := W_s^{tensor n}` on `V_n=Z_7^n`.
  Entrywise `W^{(n)}_s(x,y)=s^{a(x,y)}` if `x_i=y_i` or `x_i~y_i` for every `i`,
  and `0` otherwise, where `a(x,y)=#{i: x_i~y_i}` (adjacent coordinates only;
  `a(x,x)=0`, `a in {0,...,n}`).
- `m_n(s) := min_{p in Delta_{7^n}} p^T W^{(n)}_s p`. Entries are nonnegative and
  nondecreasing in `s`, hence `m_n(s)` is nondecreasing.
- `u1 := 1/(2 cos(pi/7)) = 0.5549581320873712...`.
  `vartheta := vartheta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954...`.
  `vartheta * u1 = 7/(2+2cos(pi/7)) = 1.8411663963029525...`,
  `L0 := ln(vartheta * u1) = 0.6103992818183785...`.
- Proved in prior record (W6_SP §2.1): `W_{u1}` is PSD of rank 5 and
  `W^{(n)}_{u1} - vartheta^{-n} J^{tensor n} >= 0`, so
  `m_n(u1)=vartheta^{-n}` for every `n` and
  `Argmin m_n(u1) = Delta_{7^n} ∩ ker(W^{(n)}_{u1} - vartheta^{-n} J^{tensor n})`
  (affine dimension `7^n - 5^n + 1`: 3, 25, 219 for `n=1,2,3`).
- At `s=1`, `W_1=I+A(C7)` and `W^{(n)}_1` is the closed-neighbourhood matrix of
  the strong product `C7^{boxtimes n}`. By Motzkin–Straus,
  `m_n(1)=1/alpha(C7^{boxtimes n})=1/alpha_n` (`alpha_1=3`, `alpha_2=10`, `alpha_3=33`).
  Uniform laws on maximum independent sets (max codes) are global minimisers with
  `Delta_n(1)=0`.
- `alpha_n := alpha(C7^{boxtimes n})`, `Theta(C7):=lim_n alpha_n^{1/n}`.
  `R30-1` (prior record, used here only as a theorem):
  `(1/n) ln alpha_n = ln vartheta - integral_{u1}^{1} Lambda_n(s) ds/s`
  for each `n` (one-sided interpretation at the endpoints).

### 1.2 Entropy, marginal overlap, response kernel, and `Lambda_n`

For a probability `p in Delta_{7^n}` define
`H(p) = -sum_x p_x ln p_x`, `||p||_2^2 = sum_x p_x^2`, and

```
Delta_n(s;p) = (H(p) + ln m_n(s))/n
```

For a global minimiser `p` (argmin of `p^T W^{(n)}_s p`) define

```
m = m_n(s) = p^T W^{(n)}_s p
q(x,y) = p_x p_y (W^{(n)}_s)_{xy} / m          (a probability: sum q = 1)
a(x,y) = #{i : x_i ~ y_i}                      (adjacent coordinates only)
E = E_q[a] = sum_{x,y} q(x,y) a(x,y)
h(x) = E_q[a | X=x] = sum_y K_{xy} a(x,y)
u(x) = h(x) - E
r(x,y) = a(x,y) - h(x) - h(y) + E
K_{xy} = p_y (W^{(n)}_s)_{xy} / m              (response kernel)
T = { v supported on supp(p) : E_p[v] = sum_x p_x v_x = 0 }
```

For a global minimiser the KKT conditions give `(W^{(n)}_s p)_x = m` on `supp(p)`
and `>= m` outside (since `p_x=0` outside). Consequently `q` has both marginals
equal to `p`: `sum_y q(x,y)=p_x`, `sum_x q(x,y)=p_y`. `K` is `p`-reversible
(`p_x K_{xy}=p_y K_{yx}`), acts as the conditional expectation
`(K f)(x)=E_q[f(Y)|X=x]` on `L^2(p)`, and `K 1 = 1` on `supp(p)`.
On `T`, `K` is self-adjoint in the `p`-weighted inner product
`<f,g>_p = sum_x p_x f_x g_x`; its eigenvalues on `T` are denoted `lambda_j`.

Variances and the three quadratic statistics:

```
Vh      = Var_p(h)   = <u,u>_p = E_q[(h(X)-E)^2]
Vara    = Var_q(a)   = E_q[(a-E)^2]
Varr    = Var_q(r)   = E_q[r^2]
Kuu     = <u,Ku>_p
Gamma   = Vh - Kuu = (1/2) E_q[(h(X)-h(Y))^2] >= 0
Theta_n = 2 Vh - (Vara - E)
C1      = 2 Vh + E - Varr
Phi_n   = 2 <u, (K|_T)^{-1} u>_p - (Vara - E)      (when K|_T is invertible)
```

Exact algebraic identities (all verified numerically; `C1=Theta+2Gamma` matches
W6_C1's corrected direction):

```
C1 = Theta_n + 2 Gamma = Theta_n + E_q[(h(X)-h(Y))^2]
Vara = 2 Vh + Varr - 2 Kuu
Phi_n - C1 = 2 <u, (I-K)^2 (K|_T)^{-1} u>_p = 2 sum_j c_j^2 (1-lambda_j)^2/lambda_j >= 0
                  if K|_T > 0 (u = sum_j c_j phi_j, K phi_j = lambda_j phi_j)
Theta_n <= C1 <= Phi_n        (first: Gamma>=0; second: K_T>0 and the identity above)
C1 = 2 <u,(2I-K)u>_p - (Vara - E)
```

Envelope identities: with `s>0`, `m_n` is locally Lipschitz,
`Lambda_n(s) := s m_n'(s)/(n m_n(s)) = E_q[a]/n in [0,1]` for a.e. `s` (the value
is the same for every minimiser a.e.); and
`(ln m_n)''(s) = -Phi_n(s)/s^2` (a.e.), equivalently
`g_n(beta):=ln m_n(e^{-beta})` has `g_n''(beta)=E-Phi_n(e^{-beta})`.
The correct implication direction (W6_C1 erratum) is

```
Theta_n >= 0  ==>  C1 >= 0  ==>  Phi_n >= 0  <==>  LC  (s |-> ln m_n(s) concave)
```

`C1>=0 ==> Theta_n>=0` is false (exact local KKT witness `S_65` in W6_C1 has
`C1=+0.0199339`, `Theta=-0.0768085`).

For later use define also
`q_x = ||p||_2^2 / m`, `eta = 1-q_x = p^T(W^{(n)}_s-I)p/m`,
`H2 = -ln ||p||_2^2`. Then the exact identity (verified to 2.2e-16 on all rows) is

```
Delta_n(s;p) = (H(p)-H2)/n + ln(1/q_x)/n
```

### 1.3 Entropy, conditional entropy, mutual information

With `H(q) = -sum_{x,y} q(x,y) ln q(x,y)`:

```
H(Y|X) = H(q) - H(p) = H(p) - I_q(X;Y)
I_q(X;Y) = 2 H(p) - H(q) = D(q || p tensor p)
         = E_q[ln(W^{(n)}_s(x,y)/m_n(s))] = E ln s - ln m_n(s)
         = n Lambda_n(s) ln s - ln m_n(s)
H(Y|X) = n ( Delta_n(s;p) + Lambda_n(s) ln(1/s) )
```

Here `I_q` uses the two-replica joint law `q` with marginals `p`; there is no
separate "`I_p`": the product law `p tensor p` has mutual information 0. Equality
`I_q = 2H(p)-H(q)` held to machine precision on all computed rows
(`identity_max_abs_error_Iq=0.0`); `H(Y|X)=n(Delta+Lambda ln(1/s))` held to
`4.4e-16`.

Two consequences used later:

- (Entropy–slope inequality, prior record) With
  `h2(x)=-x ln x-(1-x)ln(1-x)` and `F_s(x)=h2(x)+x ln(2s)`,
  `H(Y|X) <= H(Y-X) <= n(h2(Lambda)+Lambda ln 2)` gives
  `Delta_n(s;p) <= F_s(Lambda_n(s))` for every minimiser.
  `F_s` is strictly increasing in `x` on `[0, 2s/(1+2s)]`.
- (Pointwise in `n`) `F_s` is also increasing in `s` (since `ln(2s)` increases).

### 1.4 Endpoint monotonicity of `Delta_n`

`m_n(s) <= ((1+2s)/7)^n` (test the uniform law) and `H(p) <= n ln 7`; hence
`Delta_n(s;p) <= ln((1+2s)) <= ln 3` for all `s in [u1,1]`, all `p`, all `n`.
At `s=1`, `m_n(1)=1/alpha_n` and uniform laws on maximum independent sets have
`H=ln alpha_n`, so `Delta_n(1)=0`. More generally whenever the max-code branch is
optimal (`m_n(s)=1/alpha_n`), `Delta_n(s)=0`. The SP window `[u1,3/5]` avoids
this degeneracy at `n=1,2,3` (e.g. `m_1(3/5)=31/101<1/3`,
`m_2(3/5)=0.09325707<1/10`, `m_3(3/5)=0.02843799<1/33`).

### 1.5 SP, interval entropy floor, LC, G2, and the exact implication to `Theta(C7) < vartheta`

Write `D_n(s) := Delta_n(s) = min_{p in Argmin m_n(s)} Delta_n(s;p)` (minimum over
the **whole** global-minimiser set; natural log). The hypotheses:

- **SP (point entropy floor, W6_SP/W4 form):** there is `s0 in (u1, 3/5]` and
  `c>0` such that `D_n(s0) >= c` for all `n`.
- **Interval entropy floor (ITGAP):** there are `u1 < s1 < s2 < 1` and `c>0`
  such that `D_n(s) >= c` for all `n` and all `s in [s1,s2]`.
- **LC (log-concavity):** for every `n`, `s |-> ln m_n(s)` is concave on
  `[u1,1]` (equivalently `Phi_n(s)>=0` a.e., equivalently `H_n=-ln m_n` convex).
- **G2 (n=2 global-optimality gate):** the recorded explicit branch `p_2(s)`
  (support S21 on `[u1,s*]`, support S20 on `[s*,3/5]`, `s* approx 0.563546176`)
  is the global minimiser of `m_2(s)` for **every** `s in [u1,3/5]`; equivalently
  `W^{(2)}_s - m_{cand}(s) J_{49} in COP_{49}` on that interval.
  **Status:** W6_G2 proved G2 at the single rational point `s=555/1000` (exact
  peeling tree); the all-`s` statement and the `s=3/5` global certificate remain
  **open**. (The W2-CH02 `Gamma_3` certificate at `s=3/5` was retracted after the
  orbit-scaling error; only exact KKT + strict local SOSC at S20 are established
  there, plus our multi-start evidence.)

**Exact implication (interval floor; no C1, no LC, no G2 needed).**
Suppose `D_n(s)>=c>0` for all `n` and `s in [s1,s2]`. For a.e. `s` pick any
global minimiser; each has `Delta_n(s;p)>=c`, hence by the entropy–slope bound
`c <= Delta <= F_s(Lambda_n(s))`, so
`Lambda_n(s) >= F_s^{-1}(c) >= F_{s2}^{-1}(c)` (since `F_s` increases in `s` and
`F_s^{-1}` decreases). Then R30-1 gives, for every `n`,

```
(1/n) ln alpha_n = ln vartheta - integral_{u1}^{1} Lambda_n(s) ds/s
                <= ln vartheta - integral_{s1}^{s2} Lambda_n(s) ds/s
                <= ln vartheta - F_{s2}^{-1}(c) ln(s2/s1).
```

Taking `n -> infinity` and exponentiating:

```
Theta(C7) <= vartheta * exp( - F_{s2}^{-1}(c) * ln(s2/s1) )  <  vartheta.
```

(Equivalently one may integrate `F_s^{-1}(c)` over `ds/s` on `[s1,s2]` for a
sharper constant.) Thus **any positive `n`-uniform interval entropy floor proves
`Theta(C7) < vartheta(C7)`.**

**Point-floor variant (SP + LC).** If `LC` holds and `D_n(s0)>=c>0` for all `n`,
then `Lambda_n(s)/s = -H_n'(s)/n` is nonincreasing in `s` (as `H_n` convex), so
for `s in [u1,s0]`, `Lambda_n(s) >= (s/s0) Lambda_n(s0)`, hence
`integral_{u1}^{s0} Lambda_n(s) ds/s >= Lambda_n(s0)(1-u1/s0)` and

```
Theta(C7) <= vartheta * exp( - F_{s0}^{-1}(c) * (1 - u1/s0) ) < vartheta.
```

`C1>=0` on `Argmin` for a.e. `s in [u1,s0]` gives `Phi_n>=0` via
`Phi_n>=C1` (when `K_T>0`), hence LC, hence this route. `C1` is therefore only a
device to convert a point floor into an interval floor; it is not needed if an
interval floor is proved directly. `G2` is not a premise of either implication; it
is the `n=2` global-optimality gate behind unconditional `n=2` branch statements.

**Conditional numerical illustration of TRMI(1/8) (not a proof).** If
TRMI(1/8) held for all `n` and all `s in [u1,3/5]`, then using the proved
`I_q/n >= L0 = ln(vartheta u1)=0.610399281818` from §3.2 gives
`D_n(s) >= c := (1/8) L0 = 0.0762999102273` on the whole interval. Then
`F_{3/5}^{-1}(c)=0.0140189570023`,
`integral_{u1}^{3/5} F_s^{-1}(c) ds/s = 0.00110374853424`, and the exact
integral form of the implication gives the **conditional** number
`Theta(C7) <= 3.314007357225525 < 3.3176672073940954 = vartheta`
(the cruder constant-floor form gives `3.31403967372384`). These are conditional
on the unproved all-`n` lemma, **not** bounds on `Theta(C7)`.

### 1.6 Which hypothesis is open, and why local KKT `C1<0` points are not violations

- The primary open hypothesis is an **`n`-uniform positive entropy floor**
  (`D_n(s0)>=c` for all `n`, or its interval version). No proof exists. Even the
  endpoint `D_n(u1)>=c` (`c approx 0.224005`) is only numerical, and `u1` is
  excluded from the SP window.
- Alternative auxiliary hypotheses, also open: `C1>=0` on global minimisers for
  a.e. `s` in the window; LC; all-`s` G2.
- `C1` is **quantified over global minimisers** `p in Argmin m_n(s)`. A local KKT
  point with `C1<0` is not a counterexample unless it is global. W6_C1 gives an
  exact rational strict local KKT point at `n=3, s=3/5`, support 62, with
  `m=0.02873621562958997`, `C1=-0.002049039812...`, `Theta=-0.0920115578`.
  It is not in `Argmin`: the candidate `p*` has
  `m*=0.028437990688 < 0.02873621563` (and the earlier B point
  `m_B=0.028438620866` is also lower). That local point therefore refutes only
  the `all KKT/all strict local KKT` strengthening, not the `Argmin`-quantified
  C1 statement. The objective `p^T W_s^{tensor n} p` is indefinite for `s>u1`
  (`W_s` has one negative eigenvalue), so first/second-order KKT conditions are
  not sufficient for global minimality.
- Similarly our `n=2,3` entries at `s != 3/5` and `p*`'s global minimality are
  **not** proved; they are strict local KKT points selected by multi-start
  search (exact rational at rational `s` for the `n=2` supports we list). At
  `n=3, s=3/5`, `p*` is an exact rational KKT point; its global minimality remains
  open.

---

## 2. Exact calibration computations

All values below are in the member's `outputs/` JSON files. Scripts use only the
repository read-only inputs and write only inside this member directory.

### 2.1 `n=1`: exact rational classification and `u1`

Enumerating all 127 nonempty supports at rational `s` and solving the KKT linear
system over `Q` yields two global-minimiser branches (up to the 7 cyclic/dihedral
copies):

- **Branch A** (support `S_A={0,1,2,3,5}`), valid on `(u1, s_A]`, with
  `s_A=(sqrt(5)-1)/2 = 0.6180339887498949...`:

```
p = (a,b,b,a,0,c,0),   a=1/(5-s-s^2),  b=(1-s)/(5-s-s^2),  c=(1+s-s^2)/(5-s-s^2)
m_A(s) = c = (1+s-s^2)/(5-s-s^2).
```

- **Branch B** (support `S_B={0,1,3,5}`), valid on `[s_A,1]`:

```
p = (a,a,0,b,0,b,0),   a=1/(2(2+s)),  b=(1+s)/(2(2+s))
m_B(s) = b = (1+s)/(2(2+s)).
```

At `s_A` both branches give `m=s_A/2=(sqrt(5)-1)/4=0.30901699437494745`; for
`s>s_A`, `m_B<m_A`; at `s=1` branch B gives `p=(1/6,1/6,1/3,1/3)` on `{0,1,3,5}`
(KKT; `W_SS` singular at `s=1`), and the entropy-minimising global minimisers are
the uniform laws on the seven 3-sets, giving `Delta_1(1)=0`.

Exact rational `m_1(s)` values (complete support enumeration over `Q`; a
representative weight vector and `H, Delta, I_q` in `outputs/n1_exact.json`):

| `s` | support | `m_1(s)` | `Delta_1` | `I_q` |
|---:|---|---:|---:|---:|
| `14/25` | 5 | `779/2579 = 0.302055060101` | 0.3288120266 | 1.061588 |
| `29/50` | 5 | `3109/10209 = 0.304535214027` | 0.3300641617 | 1.062501 |
| `3/5` | 5 | `31/101 = 0.306930693069` | 0.3305308041 | 1.06366463 |
| `5/8` | 4 | `13/42 = 0.309523809524` | 0.1849553584 | 1.103855 |
| `13/20` | 4 | `33/106 = 0.311320754717` | 0.1889718068 | 1.102893 |
| `7/10` | 4 | `17/54 = 0.314814814815` | 0.1965289819 | 1.101376 |
| `4/5` | 4 | `9/28 = 0.321428571429` | 0.2099238089 | 1.099560 |
| `9/10` | 4 | `19/58 = 0.327586206897` | 0.2213289263 | 1.098795 |
| `1` | 3 | `1/3 = 0.333333333333` | 0 (code) | `ln 3=1.09861229` |

At `s=3/5` one representative is `p=(25,10,10,25,0,31,0)/101` on `{0,1,2,3,5}`;
the other six are its cyclic shifts. All exact branch-formula matches are
recorded in `outputs/n1_exact.json`.

At `s=u1` the exact minimiser face is the 3-dimensional polytope
`M_1=Delta_7 ∩ ker(W_{u1}-vartheta^{-1}J_7)`, with 7 vertices, all cyclic shifts
of the Branch-A limit `p1` (representative `p1=(0, 0.2417173531, 0.1075743423,
0.1075743423, 0.2417173531, 0, 0.3014166092)`; the last weight equals
`1/vartheta`). This vertex gives `D_1(u1)=0.328375897...` (minimum entropy on
`M_1`; the uniform minimiser has `Delta=ln 7 - ln vartheta=0.746648...`).
Algebraically, with `x=2cos(pi/7)` (`x^3-x^2-2x+1=0`), `u1=1/x=-x^2+x+2` and
`m_A(u1)=(5+2x-2x^2)/7 = 1/vartheta`, verified in `Q(x)` by
`outputs/n1_exact.json` (`m_A_u1_equals_inv_theta: true`).

### 2.2 `n=2` (49 states): exact rational KKT points and multi-start verification

`scripts/n2_minimizers.py` uses projected-gradient / monotone FISTA on the
49-simplex from saved-grid, Dirichlet, sparse-support and perturbed starts,
then active-set KKT polishing. For each rational `s` the selected support was
solved again **exactly over Q**; all weights are strictly positive, the exact
on-support KKT residual is 0, and all exact off-support slacks are >0 (or >=0
at `s=1`). `D7 wr S2` (order 392) is a symmetry of the problem; we verified the
orbit sizes: 98 for every strict minimiser in `(u1,1)`, 392 for the `s=1`
max-code law. Global optimality is **not** certified here (multi-start evidence
only; G2 open).

| `s` | support | `m_2(s)` exact / float | orbit | min slack | `Delta_2` | `Delta_2/(I_q/2)` |
|---:|---:|---|---:|---:|---:|---:|
| `u1` | 21 (`p2(u1)`) | `vartheta^{-2}=0.090851972282` | 98 | 0 | 0.2240052440 | 0.20646 |
| `14/25` | 21 | `13190812676266797/144694809804295625 = 0.0911629981345412` | 98 | 3.798e-4 | 0.2156755525 | 0.19765 |
| `29/50` | 20 | `60526034141811/655999347571844 = 0.0922653877108960` | 98 | 3.274e-3 | 0.1973404424 | 0.17910 |
| `3/5` | 20 (S20) | `143104/1534511 = 0.09325707016762995` | 98 | 6.694e-3 | 0.1815351781 | 0.16360 |
| `5/8` | 16 | `3431/36376 = 0.0943204310534418` | 98 | 1.474e-3 | 0.1560998689 | 0.13945 |
| `13/20` | 16 | `123899/1300872 = 0.0952430369782730` | 98 | 6.905e-3 | 0.1466918795 | 0.13036 |
| `7/10` | 13 | `289/3001 = 0.0963012329223592` | 98 | 1.076e-2 | 0.0707268579 | 0.06147 |
| `4/5` | 13 | `81/829 = 0.0977080820265380` | 98 | 2.388e-2 | 0.0709030959 | 0.06161 |
| `9/10` | 13 | `361/3649 = 0.0989312140312414` | 98 | 3.697e-2 | 0.0703594285 | 0.06112 |
| `1` | 10 (max code `CODE10_2D`) | `1/10 = 0.1` | 392 | 0 | 0 | 0 |

Verification at `s=3/5` (S20 = `[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]`):
float on-support residual `2.5e-16`, min off-support slack `6.6937e-3`,
tangent Hessian min eigenvalue `lam_min(W_SS|_{sum v=0})=0.09626>0`,
`lam_min((K|_T))=0.0024964>0` (second-order strict local minimum);
the exact rational weights solve the KKT system and `m_2(3/5)=143104/1534511`
reproduces W1-TCS. The first local KKT point found by multi-start is the
non-global support-18 point (W3), `m=0.094102437735 > m_2(3/5)`. The `n=2`
global optimality at `s=3/5` was claimed in W2-CH02 and then retracted; it is
not re-proved here.

### 2.3 `n=3` (343 states): exact `p*` and local KKT candidates at other `s`

`scripts/n3_minimizers.py`:
- **Exact `p*` at `s=3/5`** (parsed from the read-only checkpoint, independently
  re-evaluated over Q): `m*=2218112/77998197 = 0.028437990688425785`,
  support 87, all weights >0 (min weight `1.731...e-3`), exact on-support
  residual `0`, exact off-support min slack
  `1833619/1949954925 = 0.00094033917219907 > 0`,
  `Delta_3=0.162790202898`, `H=4.048399936137`,
  `Lambda_3=0.129620368977`, `E=0.388861106932`,
  `Vh=0.167153424772`, `Vara=0.446779471306`, `Varr=0.327250236911`,
  `Theta_3=0.276388485169`, `C1=0.395917719565`, `Phi_3=2.033424745178`,
  `I_q=3.361389109936`, `H(Y|X)=0.687010826202`, `q_x=0.705606522591`.
- At `s=u1`: structured minimiser `p1(u1) tensor p2(u1)` (in `Argmin` since
  `W^{(3)}_{u1} p = vartheta^{-3} 1` to `1.3e-16`); `m=vartheta^{-3}=0.027384293422`,
  `Delta_3=0.258795462`, `I_q=3.23140631`, `C1=0.499434897`, `Phi=2.72271612`.
  Lowest entropy over the endpoint face is a conjecture (W6_SP).
- At `s=1`: uniform law on a 33-word independent set decoded from
  `search/upper/c7_cube_33_orbits.txt`; `m=1/33`, `Delta=0`, `I_q=ln 33=3.49650756`,
  `E=Vh=Vara=Varr=Theta=C1=Phi=0`, `q_x=1`.
- Other `s` (strict local KKT candidates chosen from the lowest-m objective over
  homotopy chains from `p*`/old product branch + random/sparse starts; **global
  minimality not certified**):

| `s` | support | `m` | `Delta_3` | `I_q/3` | `Delta_3/(I_q/3)` | `lam_min W_tan` | `lam_min K_T` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .56 | 105 | 0.027536244880 | 0.25338771 | 1.08134327 | 0.23433 | 1.17e-2 | 3.90e-4 |
| .58 | 90 | 0.028041300171 | 0.18236326 | 1.11155657 | 0.16406 | 1.34e-2 | 1.09e-3 |
| .60 | 87 (`p*`) | 0.028437990688 | 0.16279020 | 1.12046304 | 0.14529 | 8.40e-3 | 1.23e-3 |
| .62 | 57 | 0.028772690706 | 0.12227959 | 1.13429163 | 0.10780 | 5.49e-2 | 1.29e-2 |
| .625 | 57 | 0.028842689194 | 0.12157633 | 1.13485749 | 0.10713 | 5.27e-2 | 1.23e-2 |
| .70 | 51 | 0.029666254934 | 0.09059153 | 1.14771066 | 0.07893 | 1.34e-2 | 5.05e-3 |

At `s=.58`, the `p*`-continued branch (support 90) has lower `m` than the old
product branch (support 100, `m=0.028098059594`). At `s=.56`, the best found is
the product branch (`p1 tensor p2`, support 105, `m=0.027536244880`). At
`s=.60`, the old product branch is a non-global local KKT point
(`m=0.028623457180 > m*`).

### 2.4 Master `s=3/5` table (natural logs; exact minimiser `p*` at n=3)

| `n` | minimiser | `m_n` | `H(p)` | `Delta_n` | `Lambda_n=E/n` | `E_q[a]` | `Var_p(h)` | `Var_q(a)` | `Var_q(r)` | `Theta_n` | `C1` | `Phi_n` | `I_q` | `H(Y|X)` | `q_x` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | Branch A (support 5) | 31/101=.3069306931 | 1.5116641164 | 0.3305308041 | 0.2299584797 | 0.2299584797 | 0.0565348259 | 0.1770775773 | 0.1322105482 | 0.1659505541 | 0.2108175832 | 0.3050383443 | 1.0636646285 | 0.4479994879 | 0.7700415203 |
| 2 | S20 (support 20) | .0932570701676 | 2.7354657601 | 0.1815351781 | 0.1499043771 | 0.2998087542 | 0.0936715720 | 0.3161472329 | 0.2265247568 | 0.1710046653 | 0.2606271414 | 1.3126645413 | 2.2192454100 | 0.5162203501 | 0.7533031297 |
| 3 | `p*` (support 87) | 2218112/77998197 | 4.0483999361 | 0.1627902029 | 0.1296203690 | 0.3888611069 | 0.1671534248 | 0.4467794713 | 0.3272502369 | 0.2763884852 | 0.3959177196 | 2.0334247452 | 3.3613891099 | 0.6870108262 | 0.7056065226 |

Check identities on these rows: `C1=Theta+2Gamma` (`Gamma=Vh-Kuu`,
`Kuu=0.1073888076` at n=3; exact to 0.0 residual via script),
`Vara=2Vh+Varr-2Kuu`, `Phi-C1>=0`, `I_q=2H(p)-H(q)=H(p)-H(Y|X)` (residual 0),
`H(Y|X)=n(Delta+Lambda ln(1/s))` (max residual `4.4e-16`).
`n=2` exact features match `members/c7-e-w4/outputs/n2_exact.json`; `n=3` p*
features match `n3_pstar_exact.json`. Full per-row values (including all
intermediate `s` up to `1`) are in `outputs/n2_minimizers.json`,
`outputs/n3_minimizers.json`, `outputs/inequality_tests.json`.

---

## 3. One proposed nonlinear global-minimiser entropy inequality: TRMI(beta)

### 3.1 Statement

For `n>=1`, `s in [u1,3/5]`, let `p` be any global minimiser of
`p^T W^{(n)}_s p` on `Delta_{7^n}` and construct `q, a, K, Lambda, Delta` as in
§1. Let `I_q(X;Y)=D(q||p tensor p)`. Define

```
TRMI(beta):    Delta_n(s;p) >= beta * I_q(X;Y) / n        (equivalently n*Delta_n >= beta*I_q).
```

**Target: `beta=1/8=0.125`.** (Data also satisfy `beta=1/7=0.142857...` at all
computed window points, with minimum ratio `0.1452883` at `n=3, s=3/5`.)
Quantifier: all `n>=1`, all `s in [u1,3/5]`, all global minimisers `p`. This is
the *per-coordinate mutual-information* scaling; the unscaled form is refuted §3.2.

### 3.2 Why `/n` is essential, and a proved uniform lower bound on `I_q/n`

**Lemma 3.1 (uniform mutual-information lower bound, all `n`).**
For every `n>=1` and every `s in [u1,1]` and every global minimiser `p`,
`I_q(X;Y)/n >= ln(vartheta*u1) = 0.6103992818183785 > 0`.

*Proof.* By §1.3, `I_q/n = Lambda_n ln s + (1/n)(-ln m_n(s))`.
At a.e. `s` the envelope gives `d/ds ln m_n(s) = n Lambda_n(s)/s`, with
`Lambda_n in [0,1]`. Using `m_n(u1)=vartheta^{-n}`,

```
(1/n)(-ln m_n(s)) = ln vartheta - integral_{u1}^{s} Lambda_n(t) dt/t.
```

Hence `I_q/n = ln vartheta - integral_{u1}^{s} Lambda_n(t) dt/t + Lambda_n(s) ln s`.
Since `0<=Lambda_n<=1` and `ln s<=0` for `s<=1`,
`Lambda_n(s) ln s >= ln s`, and
`-integral_{u1}^{s} Lambda_n(t)dt/t >= -integral_{u1}^{s} dt/t = -ln(s/u1)`.
Adding gives `I_q/n >= ln vartheta + ln u1 = ln(vartheta u1)`. ∎

(Numerically `I_q/n` is `1.061`–`1.120` on our window rows; the bound is not
tight but is positive uniformly.)

**Obstruction to the unscaled form.** By §1.4, `Delta_n(s;p) <= ln 3` for all
`n`, `s in [u1,1]`, `p`. If a constant `beta>0` satisfied
`Delta_n >= beta I_q` for all `n` and all `s in [u1,1]`, Lemma 3.1 would give
`ln 3 >= beta n ln(vartheta u1)` for every `n`, impossible once

```
n > ln 3 / (beta * ln(vartheta u1)).
```

For `beta=1/8` this threshold is `14.3986`, so the unscaled inequality is
**refuted for every `n>=15` at every `s in [u1,1]`**. (At our computed rows the
unscaled ratio `Delta/I_q` at `s=3/5` decays `.31075 -> .08180 -> .04843`,
consistent with the `O(1/n)` decay forced by `I_q=Theta(n)`.) Likewise
`Delta_n >= beta I_q(X;Y)` with `I_q` the unnormalised MI is not the right
target; only the `/n` form is effectively O(1).

**Why `/n` tensorises.** If `p=p1 tensor p2` is a product global minimiser and
`m_{n1+n2}(s)=m_{n1}(s)m_{n2}(s)`, then
`n Delta_{n1+n2} = n1Delta_{n1}+n2Delta_{n2}` and
`I_q(X_1X_2;Y_1Y_2)=I_{q1}(X_1;Y_1)+I_{q2}(X_2;Y_2)` (q factors as `q1 tensor q2`),
so `nDelta >= beta I_q` is preserved by products. This is the natural scaling.

### 3.3 Test results at all computed minimisers

All computed window rows (`s in [u1,3/5]`, `n=1,2,3`) satisfy TRMI(1/8) and
TRMI(1/7); the minimum ratio `Delta_n/(I_q/n)` over the window is `0.1452883`
at `n=3, s=3/5 (p*)`. Table at `s=3/5` (ratios; full rows in
`outputs/inequality_tests.json`):

| `n` | `Delta_n` | `I_q` | `I_q/n` | `Delta_n/I_q` (unscaled) | `Delta_n/(I_q/n)` | `Delta_n/(Var_q(a)/n)` | `Delta_n/(Var_q(r)/n)` | `Delta_n/(Var_p(h)/n)` | `Delta_n/(E/n)` | `Delta_n/(eta/n)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.330531 | 1.063665 | 1.063665 | 0.31075 | 0.31075 | 1.86659 | 2.50003 | 5.84650 | 1.43735 | 1.43735 |
| 2 | 0.181535 | 2.219245 | 1.109623 | 0.08180 | 0.16360 | 1.14842 | 1.60278 | 3.87599 | 1.21101 | 1.47173 |
| 3 | 0.162790 | 3.361389 | 1.120463 | 0.04843 | 0.14529 | 1.09309 | 1.49235 | 2.92169 | 1.25590 | 1.65890 |

Here `eta=1-q_x = p^T(W_s^{(n)}-I)p/m`; `Delta/(E/n)=Delta/Lambda`.
For reference `Delta/IXa` (`IXa=I_q(X;a)` between one replica and the overlap
`a`) is `1.99` (n=1), `1.0518` (n=2), `0.6955` (n=3); `I_q(X;a)` is not the
chosen candidate.

**Exact/open-window verification.**
- `n=1`: rigorous rational interval arithmetic on the exact Branch A verifies
  `G(s)=Delta_1(s)-beta I_q(s)>0` on `[r0,3/5]`, `r0=277479/500000=0.554958<u1`,
  with 100 certified cells and 0 uncertified: minimum lower bound
  `0.194528803265` (`beta=1/8`) and `0.175560824760` (`beta=1/7`). This uses
  exact rational branch formulas and rigorous atanh-series log bounds
  (`outputs/exact_ineq.json`, `scripts/exact_ineq_check.py`). Complete exact KKT
  support enumeration at all nine rational grid points `s in {0.56,0.58,0.6,
  0.625,0.65,0.7,0.8,0.9,1}` confirms Branch A/B is the global minimiser type
  there; a symbolic continuum exclusion of all other branches is not included
  (see §4 caveat).
- `n=2`, rational `s`: exact rational KKT weights/m and rigorous log bounds
  certify `G=H+ln m-beta I_q>0` at `s=14/25` (`G≈0.158546`), `29/50`
  (`0.119222`), `3/5` (`0.085665`), `5/8` (`0.032351`), `13/20` (`0.012067`).
  They certifiably fail at `s=7/10` (`G≈-0.146187`), `4/5` (`-0.145924`),
  `9/10` (`-0.147080`), and at `s=1` (`Delta=0`).
- `n=3`, `p*` at `s=3/5`: exact rational check `G∈[0.0681969699532,
  0.0681969699532]`, certified positive.
- Outside-window numerical failures of TRMI(1/8): `n=1` only at `s=1` (exact
  `Delta=0`, `I_q=ln 3`; `G=-0.1373`); `n=2` at `s=0.70,0.80,0.90,1.0`
  (ratios `.06147,.06161,.06112,0`); `n=3` at `s=0.62,0.625,0.70,1.0`
  (ratios `.10780,.10713,.07893,0`). `n=2,s=0.625,0.65` and `n=1,s<1` still
  satisfy it, so the boundary of validity is not exactly `3/5`; `3/5` is the
  declared SP target window.

**Exact failure at `s=1` (all `n`).** At `s=1` the uniform law on a maximum
independent set is a global minimiser with `Delta_n(1)=0`, `q` diagonal,
`I_q=H(p)=ln alpha_n`. Hence for every `beta>0`,
`G=0-beta ln alpha_n<0`. Certified for `n=1,2,3` with
`alpha_n=3,10,33` (`G<=-0.1373,-0.2878,-0.4371`). Thus TRMI(beta) is **false on
`(u1,1]`**; it is only a window statement. (At `s=1` also
`Vara=E=0`, so the variance ratios are `0/0`; those forms are not defined at
the code endpoint.)

### 3.4 `n=1` exact proof status

On `[u1,s_A]` the global minimiser is Branch A; at `s=u1` the lowest-entropy
vertex is Branch A(u1), and `D_1` is continuous there from the right. Since
`3/5 < s_A = 0.6180339887498949`, the entire SP window lies in Branch A. The
interval certificate in §3.3 is an exact verified proof along that branch. The
following are **not** proved symbolically here: (i) global minimality of Branch A
for every real `s in [u1,3/5]` across the continuum (we verified it by complete
exact enumeration at 9 rational points and algebraically at `u1`; the branch
comparison `m_A-m_B` has numerator
`(1+s-s^2)*2(2+s) - (1+s)(5-s-s^2) = 1+2s-s^3 = (1-s)(s^2+s-1)` over positive
denominators; it is negative for `s<s_A` (so `m_A<m_B`) and positive for
`s in (s_A,1)` (so `m_B<m_A`)); (ii) a symbolic Sturm check excluding all other
KKT supports on the continuum. We label the n=1 interval certificate **exact on
Branch A**, not a full symbolic proof of the branch classification.

### 3.5 Tensorisation, and why it is not an all-`n` proof

Suppose `p1` (at `n1`) and `p2` (at `n2`) are global minimisers and the product
`p1 tensor p2` is a global minimiser at `n=n1+n2` (equivalently
`m_n(s)=m_{n1}(s)m_{n2}(s)`). Then:
- `n Delta_n(p1 tensor p2) = n1 Delta_{n1}(p1)+n2 Delta_{n2}(p2)` (since
  `H(p1 tensor p2)=H(p1)+H(p2)` and `ln m_n=ln m_{n1}+ln m_{n2}`);
- `q = q1 tensor q2` (because `p=p1 tensor p2`, `W^{(n)}=W^{(n1)} tensor W^{(n2)}`,
  `m=m_{n1}m_{n2}`), so `I_q(X_1X_2;Y_1Y_2)=I_{q1}(X_1;Y_1)+I_{q2}(X_2;Y_2)`.

Therefore TRMI(beta) is preserved under products: if it holds at `n1,n2` at `s`,
it holds at `n1+n2` for any product minimiser. This is a genuine tensorisation
statement, but **does not give an all-`n` proof**, because:

1. Global minimisers at `n1+n2` are not all products. At `s=3/5`,
   `m_3 = 0.028437990688 < m_1 m_2 = (31/101)(143104/1534511) = 0.028623457180`;
   the best product-KKT branch has support `5*20=100` and objective
   `0.028623457180`, while `p*` has support 87. Also at `n=3`, the two-coordinate
   molecule `p1 tensor p2` is not global at `s=.58` (`m=0.028098059594` vs the
   support-90 branch `0.028041300171`). So an induction “all minimisers are
   products” is false.
2. Even for product minimisers, TRMI at `n1` and `n2` only gives TRMI at the
   product point, not at arbitrary non-product global minimisers.

### 3.6 Is TRMI implied by known identities? (new content vs. tautology)

TRMI is an **additional inequality**, not an algebraic consequence of the
definitions alone. In unnormalised form (`G:=H(p)+ln m_n-beta I_q>=0`, after
multiplying `Delta>=beta I_q/n` by `n` and using `I_q=2H(p)-H(q)`):

```
G = H(p) + ln m - beta (2H(p)-H(q))
  = (1-2beta)H(p) + beta H(q) + ln m.
```

For `beta=1/8`: `G = (3/4)H(p) + (1/8)H(q) + ln m >=0`, or
`6H(p)+H(q)+8 ln m >=0`. The entropy–slope inequality only gives
`Delta<=F_s(Lambda)` (an upper bound on `Delta`, i.e. a lower bound on `Lambda`),
whereas TRMI is a lower bound on `Delta` in terms of the two-replica mutual
information; it does not follow from `Delta<=F_s(Lambda)` plus the definitions.
The mutual information itself is fixed by the slope curve:
`I_q/n = ln vartheta - integral_{u1}^{s} Lambda dt/t + Lambda(s) ln s`.
TRMI couples the *entropy redundancy* `H(p)+ln m` to this slope functional.
What is known:
- TRMI(1/8) holds at all computed global-minimiser candidates in the window,
  exactly at `n=1` (Branch A interval), at rational `n=2` points, and at exact
  `n=3` p*. It also held at all sampled non-global local KKT minima at `s=3/5`
  (`99` n=2, `60` n=3; min ratios `.163601`, `.152614`), so at `s=3/5` it is not
  visibly a global-only phenomenon, but that is laboratory data only.
- It is **not** a theorem from our identities; no proof is claimed.

### 3.7 Secondary candidate ratios: what is a theorem, what is a conjecture, what is refuted

The lead's diagnostic variants are all recorded in `outputs/inequality_tests.json`
(`window_summary`, `s_three_fifths_table`, `non_global_local_KKT_checks`,
`local_kkt_scan.json`):

- `Delta_n/(I_q/n)` (TRMI): min over window `0.145288` (n=3,s=.6); positive
  everywhere in window; candidate TRMI(1/8), unproved all-n.
- `Delta_n/(Var_q(a)/n)`: min over window `1.093091` (n=3,s=.6). Holds at all
  computed window minimisers. **Not an identity and not proved:** at `n=2,s=3/5`
  5/99 local KKT minima violate it (min ratio `0.821637`) and at `n=3,s=3/5`
  24/60 local KKT minima violate it (min `0.697168`); even at global candidates
  it fails at `n=2,s=0.70,0.80,0.90` (ratios `.9896,.9890,.9892`). Record it as a
  clean calibrated **window/global-minimiser conjecture only**.
- `Delta_n/(Var_q(r)/n)`: window min `1.492346`; holds all computed window rows;
  not proved, not tested on local KKT in this run.
- `Delta_n/(Var_p(h)/n)`: window min `2.921691`; same status.
- `Delta_n/(eta/n)` with `eta=1-q_x`: window min `1.402637`; same status.
- `Delta_n/(E/n)=Delta/Lambda`: window min `1.154463`; same status.
- `Delta_n/IXa` with `IXa=I_q(X;a)`: window min `0.695497`; `a` is a function of
  `(X,Y)`, so this is yet another conditional-MI-type candidate; not selected.

None of the variance forms is proved from the definitions; the local-KKT scan is
an explicit obstruction to reading `Delta>=Var_q(a)/n` as a KKT-only identity.

---

## 4. Exactly one missing all-`n` lemma, concrete obstructions, proof plan

**Missing lemma (M):** For every `n>=1`, every `s in [u1,3/5]`, and every
`p in Argmin_{p in Delta_{7^n}} p^T W^{(n)}_s p`,

```
M(beta=1/8):   (H(p)+ln m_n(s))/n >= (1/8) * I_q(X;Y)/n,
equivalently   H(p)+ln m_n(s) >= (1/8) [2H(p)-H(q)].
```

If `M` is proved, Lemma 3.1 (`I_q/n>=L0`) gives
`D_n(s) >= (1/8) L0 = 0.0762999102273 > 0` for every `n` and every
`s in [u1,3/5]`. That is an **interval entropy floor**, and §1.5/R30-1 then proves
`Theta(C7) < vartheta(C7)` (conditional numerical value `<=3.3140073572`).

**Exact obstructions (for the record, no hidden proof):**
1. *Unscaled constant-beta form* `Delta_n >= beta I_q`: refuted for all
   `n > ln 3/(beta ln(vartheta u1))` (for `beta=1/8`, all `n>=15`) by Lemma 3.1
   plus `Delta<=ln 3`. The `/n` normalization is mandatory.
2. *Any beta-form on `(u1,1]` including `s=1`*: refuted exactly for all `n` at
   `s=1`, where `Delta_n(1)=0` (uniform max-code), `I_q=ln alpha_n>0`; certified
   for `n=1,2,3` and valid for all `n` (existence of max codes of size `alpha_n`).
3. *Outside-window numeric failures of TRMI(1/8)*: `n=2, s=7/10,4/5,9/10`
   (exact rational KKT minimisers); `n=3, s=0.62,0.625,0.70` (local KKT
   candidates; global status open). So the window cannot be enlarged to `[u1,1]`.
4. *Variance form `Delta>=Var_q(a)/n`*: false on local KKT points at `s=3/5`
   (see §3.7); not a theorem. It remains a separate calibrated conjecture on
   global window minimisers, but is not needed for the implication.
5. *Tensorisation alone*: not an all-`n` proof, because products are not global at
   `n=3,s=3/5` (`m_3<m_1m_2`) and at `n=3,s=.58`.

**What remains unproved for all `n`:** precisely M (or the weaker interval
entropy floor `D_n(s)>=c` on `[s1,s2]⊂(u1,1]`; or SP+LC). The finite data are
laboratory measurements of local KKT points, not a proof of M for `n>=2` nor of
global minimality of `p*` at `n=3`.

**Proof plan for M.**
1. Prove the `n=1` general branch inequality (already interval-certified on
   Branch A on the window; extend to a symbolic Sturm/KKT branch check on
   `(u1,1]`).
2. Prove a **local-to-Gibbs inequality** for the tilted pair law
   `q(x,y)=p_xp_y s^{a(x,y)}/m`: show
   `(1-2beta)H(p)+beta H(q)+ln m >=0` for `beta=1/8` using the Gibbs variational
   principle / transport entropy inequality for the `s^a` interaction; the
   natural object is the excess entropy `n Delta_n=H(p)-(-ln m_n)` (redundancy)
   versus `I_q=D(q||p tensor p)`. A possible route is a log-Sobolev/Pinsker-type
   inequality for the `n`-fold channel with kernel `s^a` on the support of `p`.
3. Handle non-product minimisers by exchange/stability or by proving `D_n` or
   the ratio directly via the slope curve `Lambda_n` and the exact identity
   `I_q/n=ln vartheta - integral_{u1}^{s} Lambda_n dt/t + Lambda_n ln s`. Any
   induction must include a step that produces/controls non-product minimisers
   (e.g. a symmetrisation or chain-rule marginal inequality that does not assume
   product saturation).
4. Independent confirmation of the conditional bound and of the exact finite
   certificates (`scripts/exact_ineq_check.py`, `outputs/exact_ineq.json`) and
   independent audit of the `n=2,3` multi-start global claims (`G2`/`p*`).

---

## 5. Claims status ledger

| # | Claim | Status | Evidence / artifact |
|---:|---|---|---|
| 1 | Definition sheet: `W_s`, `m_n`, `q,a,h,r,K,T`, `Theta_n,C1,Phi_n,Lambda_n,Delta_n`, identities `C1=Theta+2Gamma`, `Vara=2Vh+Varr-2Kuu`, `Delta=(H-H2)/n+ln(1/qx)/n`, `I_q=2H(p)-H(q)=H(p)-H(Y|X)`, `H(Y|X)=n(Delta+Lambda ln(1/s))`, `Delta<=F_s(Lambda)` | exact/proved algebra (prior R30-1 cited) | §1; `scripts/entropy_lib.py`; `outputs/inequality_tests.json` identity residuals |
| 2 | `m_n(u1)=vartheta^{-n}`, `Argmin` face dimension `7^n-5^n+1`; `u1` Branch A value `m_A(u1)=1/vartheta=(5+2x-2x^2)/7` | proved prior + exact `Q(x)` check | W6_SP; `scripts/n1_exact.py`, `outputs/n1_exact.json` |
| 3 | `n=1` branches A/B (`m_A,m_B`) and exact rational `m_1(s)` at nine rational `s` | exact rational enumeration; branch formulas exact | `outputs/n1_exact.json` |
| 4 | `n=1` TRMI(1/8), also TRMI(1/7), on `[u1,3/5]` along Branch A | verified by exact rational interval arithmetic (100 cells, min lower bound `0.194528803265` for 1/8) | `outputs/exact_ineq.json`; caveat: continuum global-minimality of Branch A vs other branches is exact-enumerated at rational grid, not symbolically excluded |
| 5 | `n=2` exact rational KKT minimiser `m_2(3/5)=143104/1534511` at S20; exact rational values at 8 other rational `s` | exact rational KKT solve + strict local second-order numerical check; global optimality not certified | `outputs/n2_minimizers.json`, `scripts/n2_minimizers.py` |
| 6 | `n=2` multi-start selected lowest-m candidates at `u1,.56,.58,.6,.625,.65,.7,.8,.9,1` | numerical local KKT candidates (strict local; exact rational at rational `s`); not global certificates | `outputs/n2_minimizers.json` |
| 7 | `n=3` exact `p*` at `s=3/5`: support 87, `m*=2218112/77998197`, exact KKT residual 0, off-min slack `1833619/1949954925` | exact rational verification | `outputs/n3_minimizers.json`, `scripts/n3_minimizers.py`; prior lock_target |
| 8 | `n=3` candidates at `.56,.58,.62,.625,.70`; M = 105,90,57,51 | numerical strict local KKT (multi-start); global not certified | `outputs/n3_minimizers.json` |
| 9 | TRMI(1/8) holds at all computed window minimisers; min ratio `0.1452883` (n=3,s=3/5) | numerical on n=2,3; exact rational+log certificate at n=2 rational points and p*; exact interval on n=1 Branch A | `outputs/inequality_tests.json`, `outputs/exact_ineq.json` |
| 10 | TRMI(1/8) fails at `s=1` for all `n`; exact obstruction `Delta=0`, `I_q=ln alpha_n` | exact algebra; certified for n=1,2,3 | `outputs/exact_ineq.json` (`s1_obstructions`) |
| 11 | TRMI(1/8) fails outside window at n=2 `s=.7,.8,.9` and n=3 `s=.62,.625,.7` | exact at n=2 rational; numeric at n=3 local KKT candidates | `outputs/inequality_tests.json`, `outputs/exact_ineq.json` |
| 12 | Unscaled constant-beta `Delta>=beta I_q` is impossible for all `n` (fails all `n>ln3/(beta ln(vartheta u1))`; `beta=1/8`: `n>=15`) | proved from Lemma 3.1 + `Delta<=ln3` | §3.2; `outputs/inequality_tests.json` (`scaling`) |
| 13 | `I_q(X;Y)/n >= ln(vartheta u1)=0.6103992818` all n,s∈[u1,1] | proved (Lemma 3.1) | §3.2 |
| 14 | TRMI(1/8) tensorises on product minimisers; not an all-n proof (non-product global at n=3) | exact algebra + numeric/equality obstruction | §3.5; `outputs/inequality_tests.json` |
| 15 | `Delta>=Var_q(a)/n` not an identity; fails on local KKT points and outside window | numeric refutation on local KKT (5/99 n=2; 24/60 n=3) and global candidates at n=2 s≥.7 | `outputs/local_kkt_scan.json`, `outputs/inequality_tests.json` |
| 16 | Conditional on all-n TRMI(1/8) on `[u1,3/5]`: `Theta(C7)<=3.3140073572<vartheta`, `c=0.07629991023` | conditional only, NOT proved | `outputs/conditional_bound.json`; §1.5 |
| 17 | `C1<0` exact local KKT point (support 62) is not a violation | prior W6_C1 exact rational point; not global (`m` above p*) | §1.6; W6_C1 |

---

## 6. Reproduction

All scripts run from this member directory with exactly:

```
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```

Dependency order (`modules` first, then calibration, then analysis):

1. `scripts/entropy_lib.py`, `scripts/opt_lib.py` — definitions, exact Fraction
   helpers, projected-gradient/KKT polish/tangent Hessian.
2. `scripts/n1_exact.py` -> `outputs/n1_exact.json`
3. `scripts/n2_minimizers.py` -> `outputs/n2_minimizers.json` (~70 s CPU)
4. `scripts/n3_minimizers.py` -> `outputs/n3_minimizers.json` (~68 s CPU)
5. `scripts/exact_ineq_check.py` -> `outputs/exact_ineq.json` (rational interval
   certification; uses `n2_minimizers.json`)
6. `scripts/inequality_analysis.py` -> `outputs/inequality_tests.json`
7. `scripts/local_kkt_scan.py` -> `outputs/local_kkt_scan.json` (~11 s)
8. `scripts/conditional_bound.py` -> `outputs/conditional_bound.json`

No `pycache` is written (`-B`, `PYTHONDONTWRITEBYTECODE=1`); no network, no
packages installed, no writes outside this member directory. Read-only inputs:
prior `lock_target.py`, `c1_exact_check.py` (for S87/N87), the saved grid
`minimizers_grid.npz`, and `search/upper/c7_cube_33_orbits.txt`.

---

## 7. Handoff notes for the lead (OBJECT / CALIBRATION / BLOCKER / LEDGER)

- **OBJECT:** the formal inequality TRMI(1/8) (§3.1), its motivation through
  `I_q/n >= ln(vartheta u1)` and the interval-floor implication (§1.5, §3.2), and
  the exact finite calibration (§2–§3).
- **CALIBRATION:** exact values above; in particular `m_2(3/5)=143104/1534511`,
  `m_3(3/5)=p*` with `m*=2218112/77998197`, `m_1(3/5)=31/101`; ratios
  `Delta/(I_q/n)=0.31075,0.16360,0.14529`; exact obstructions at `s=1`; the
  local-KKT refutation of `Delta>=Var_q(a)/n`.
- **BLOCKER:** exactly one missing all-n lemma: TRMI(1/8) for all global
  minimisers on `[u1,3/5]` (or an interval entropy floor / SP+LC). Unscaled
  constant-beta form is not a viable target (refuted by scaling); variance form
  is not a theorem. `p*` global minimality and all-`s` G2 remain open; no
  corridor movement.
- **LEDGER:** candidate `TRMI(1/8)`; status `candidate`; artifacts listed below;
  no `Theta(C7)` bound claimed.

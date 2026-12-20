# Certified RLT-2+Shor/PSD moment upper bound on $\Phi_2(\vartheta)$

Task: `task-18`, tree `tree-9397f39c91e7da39`.
Campaign: `research/08_open_exploration/2026-12-20_optimal-face-booleanity/`.

Files:

- [checks/booleanity_sdp.py](../checks/booleanity_sdp.py)
- [results/booleanity_sdp.json](../results/booleanity_sdp.json)

```bash
cd research/08_open_exploration/2026-12-20_optimal-face-booleanity
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B -W error checks/booleanity_sdp.py      # 0.06 s, no GPU
```

## Result

Under the definitions supplied by the lead / user follow-up:

- $\vartheta=\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))$;
- $B_0=\{0,\pm1,\pm2\}^2\subset\mathbb Z_7^2$ (the $C_7$ theta kernel has
  zeros at $\pm3$, so the *allowed* optimal-face frequencies are the
  complement of $B_0$);
- $P_2(\vartheta)=\{x\in[0,1]^{49}:\sum_v x_v=\vartheta^2,\
  \hat x(\chi)=0\ \forall\chi\in B_0\setminus\{0\},\
  \sum_{v\in Q}x_v\le1\ \text{for every translate }Q\text{ of }\{0,1\}^2\}$;
- $\Phi_2(\vartheta)=\max_{x\in P_2(\vartheta)}
  \sum_v x_v^2/\sum_v x_v
  =\max\sum_v x_v^2/\vartheta^2$;

the symmetry-reduced RLT-2+Shor/PSD relaxation below certifies

$$\boxed{\Phi_2(\vartheta)\ \le\ U\ :=\ 157-38s-70s^2
\ =\ 0.76770581262025\ldots\ <\ 1,\qquad s=2\cos(2\pi/7).}$$

The value $U$ is certified by an **exact algebraic dual certificate** in
$K=\mathbb Q(s)$ (all dual multipliers have rational coefficients in
$s$; the exact verification is done in the script with `Fraction`
arithmetic). A fully rational enclosure is

$$\Phi_2(\vartheta)\ \le\
\frac{76783414913}{100000000000}=0.76783414913\ldots<1 .$$

This is a finite-$d$ ($d=2$) upper bound on the Booleanity parameter, under
the stated definition of $P_2(\vartheta)$. It uses no input from, and makes no
claim about, $\Theta(C_7)$, projected IDs, or promotions. The previously
reported LP value $0.429810$ is a **local lower bound** (not certified optimum);
$0.352616$ is a separate TH normalization benchmark and is not an upper bound
here. Thus the certified interval from these inputs is
$[0.429810,\,0.7677058126]$ for $\Phi_2(\vartheta)$.

Calibration: the analogous $C_5^2$ RLT-2 LP with
$B_0(C_5)=\{0,\pm1\}^2$ gives exactly **1.0000**, and an explicit Boolean
feasible code confirms that value is attained.

## 1. Definitions and conventions (verified)

For $C_7$ the dual Fourier kernel
$F=I+\frac{1}{2\cos(\pi/7)}A(C_7)$ has eigenvalue zero exactly at
$k=\pm3$; hence the optimal-face frequencies are $Z=\{0\}\cup\{k:\exists i,\,
k_i\in\{+3,-3\}\}$, and the vanishing set is
$B_0=\{0,\pm1,\pm2\}^d$. For $C_5$ the zero modes are $k=\pm2$, giving
$B_0(C_5)=\{0,\pm1\}^d$. This is the corrected $C_5$ calibration stated by the
lead.

For $C_7^2$: $|B_0|=5^2=25$, so $B_0\setminus\{0\}$ has 24 frequencies
(12 conjugate pairs, 5 $D_4$ orbits). $x\in[0,1]^{49}$ and
$\sum x=\vartheta^2=11.006915699018\ldots$, so $c:=\vartheta^2/49
=0.224630932633\ldots$ is the average of $x$.

## 2. RLT-2+Shor/PSD relaxation and its symmetry reduction

### 2.1 The relaxation before averaging

Introduce a symmetric matrix $X\in\mathbb R^{49\times49}$ intended to
represent the degree-2 moments $x_u x_v$, and the moment matrix
$M=\begin{pmatrix}1&x^\top\\x&X\end{pmatrix}\succeq0$. For any feasible
$x\in P_2(\vartheta)$ one may take $X=xx^\top$; the following constraints
are all valid consequences of $x\in P_2$ (each is a nonnegative multiplier
identity or a PSD moment identity):

1. **Moment PSD:** $M\succeq0$.
2. **Fourier RLT:** multiply the Fourier equalities
   $\sum_v x_v\chi(v)=0$ by $x_u$ for every $u$:
   $X\ell_\chi=0$ for all $\chi\in B_0\setminus\{0\}$ (where
   $\ell_\chi(v)=\chi(v)$).
3. **Normalization RLT:** multiply $\sum_v x_v=\vartheta^2$ by $x_u$:
   $\mathbf1^\top X=\vartheta^2 x^\top$ (row sums of $X$ are
   $\vartheta^2 x_u$).
4. **Clique RLT:** for every translate $Q$ of $\{0,1\}^2$, multiply
   $1-\sum_{v\in Q}x_v\ge0$ by $x_u\ge0$ and by $1-x_u\ge0$:
   $$y_{u,Q}:=\sum_{v\in Q}X_{uv}\le x_u,\qquad
    1-x_u-\sum_{v\in Q}x_v+y_{u,Q}\ge0 .$$
5. **Box RLT:** from $x_u,x_v\in[0,1]$,
   $0\le X_{uv}\le x_u$ (from $x_u x_v\ge0$ and $(1-x_u)x_v\ge0$), and
   $X_{uv}\ge x_u+x_v-1$ (from $(1-x_u)(1-x_v)\ge0$; the latter is
   redundant at the attained $c<1/2$ once $X\ge0$ is imposed).

The objective is $\operatorname{tr}(X)/\vartheta^2$.

### 2.2 Exact averaging over $\operatorname{Aut}(C_7^2)$

$\operatorname{Aut}(C_7^2)=(D_{14}\times D_{14})\rtimes S_2$ has order 392.
It acts transitively on $V=\mathbb Z_7^2$, preserves $B_0$, and permutes the
$2\times2$ clique translates. The relaxation is convex in $(x,X)$ and its
objective is linear in $X$; averaging any feasible point over the finite
group gives a feasible $G$-invariant point with the same objective. Hence the
invariant optimum equals the full optimum.

Averaging gives $x=c\mathbf1$, $c=\vartheta^2/49$, and a symmetric circulant
$X$ determined by $D_4$-orbits of vertex differences: **10 real variables**
$a_{(0,0)},a_{(0,1)},a_{(0,2)},a_{(0,3)},a_{(1,1)},a_{(1,2)},a_{(1,3)},
a_{(2,2)},a_{(2,3)},a_{(3,3)}$. Let
$P_{k,o}=\sum_{\delta\in\text{orbit }o}\cos(2\pi k\cdot\delta/7)$ and
$\lambda_k=\sum_o P_{k,o}a_o$ be the Fourier eigenvalues of $X$.

Under this averaging the full SDP reduces exactly to the following **linear
program in the 10 orbit values**:

- equalities:
  - $\lambda_k=0$ for one representative of each of the 5 $D_4$-orbits of
    $B_0\setminus\{0\}$ (24 real frequency constraints);
  - $\lambda_0=\vartheta^2c=\vartheta^4/49=49c^2$ (normalization RLT; the
    $M\succeq0$ constant block requires $\lambda_0\ge49c^2$ and the RLT
    normalization forces equality);
- inequalities:
  - $\lambda_k\ge0$ for each nonzero frequency orbit (9 rows; $\lambda_0>0$
    is fixed), i.e. $X\succeq0$;
  - $0\le a_o\le c$ for all 10 orbits (box RLT);
  - for the 10 distinct values of $y_{u,Q}=\sum_{\delta\in Q-u}X_{0,\delta}$
    (all shifts of the clique are translates, so only 10 distinct rows
    occur): $y_{u,Q}\le c$ and $y_{u,Q}\ge5c-1$ (clique RLT with
    $|Q|=4$; $(1-x_u)(1-\sum_Qx)\ge0$ gives
    $y_{u,Q}\ge5c-1$);
- objective: maximize $49a_{(0,0)}/\vartheta^2=a_{(0,0)}/c$.

The script has 6 equality rows and 49 inequality rows in total.

## 3. Numerical solution (HiGHS)

`scipy.optimize.linprog(method='highs')`:
status `Optimal`, value

$$\Phi_2(\vartheta)\le0.7677058126202672$$

with orbit vector

```
a = [0.1724504726766836, 0,
     0.04802423699848664, 0.042357222297707775, 0.04235722229770773,
     0.08972010149246305, 0.04452937184436577, 0,
     0.06287447564282996, 0.048024236998486895]
```

(order: $(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)$).
Primal residuals: max equality residual $1.7\times10^{-15}$, max inequality
violation $7.8\times10^{-16}$, $\lambda_{\min}=-1.2\times10^{-15}$,
$\lambda_0=2.47249373888351$ (target $2.4724937388835095$).

This matches the lead's independent preview value
$0.7677058126$ to machine precision.

## 4. Exact algebraic dual certificate (proof of upper bound)

Set $s=2\cos(2\pi/7)$. It satisfies $s^3+s^2-2s-1=0$, i.e.
$s^3=1+2s-s^2$; $K=\mathbb Q(s)$ is a degree-3 real field. Represent
$a+bs+cs^2$ by a rational triple $(a,b,c)$; all arithmetic below is exact
`Fraction` arithmetic in $K$.

The script identifies the nine LP rows carrying nonzero dual weight from
the HiGHS marginals, solves the exact stationarity system in $K$, and
verifies the result by exact multiplication. (Row labels refer to the
labels built in `build_instance`; $c=\vartheta^2/49$.)

**Equality duals** ($z_{\rm eq}$, for the 6 equality rows; omitted row
`eq(0,2)` has $z=0$):

| row | $z_{\rm eq}=(a,b,c)$ | $z_{\rm float}$ |
|---|---|---:|
| `eq(0,1)`: $\lambda_{(0,1)}=0$ | $(-2/7,\,-8/7,\,8/7)$ | $+0.0662611753$ |
| `eq(1,1)`: $\lambda_{(1,1)}=0$ | $(4/7,\,12/7,\,0)$ | $+2.7091078921$ |
| `eq(1,2)`: $\lambda_{(1,2)}=0$ | $(-8/7,\,0,\,16/7)$ | $+2.4113328733$ |
| `eq(2,2)`: $\lambda_{(2,2)}=0$ | $(0,\,8/7,\,-4/7)$ | $+0.5365720431$ |
| `eq norm`: $\lambda_0=\vartheta^2c$ | $(-5/7,\,-2,\,10/7)$ | $-0.9868761616$ |

**Inequality duals** ($z_{\rm ub}\ge0$; all other inequality multipliers are
zero):

| row | $z_{\rm ub}=(a,b,c)$ | $z_{\rm float}$ |
|---|---|---:|
| `lambda>=0 (0,2)` | $(8/7,\,2,\,-16/7)$ | $+0.0826263341$ |
| `lambda>=0 (0,3)` | $(2/7,\,12/7,\,-10/7)$ | $+0.2020248462$ |
| `a>=0 (0,1)` | $(0,\,-14,\,14)$ | $+4.3116993972$ |
| `clique<=c u=(0,3)` | $(8,\,20,\,-12)$ | $+14.2800944893$ |

Exact checks performed by the script in $K$:

- **Stationarity:**
  $A_{\rm eq}^\top z_{\rm eq}+A_{\rm ub}^\top z_{\rm ub}=(1/c,0,\ldots,0)$
  exactly (all 10 coordinates, zero residual in exact arithmetic).
- **Dual feasibility:** every inequality multiplier is strictly positive
  (zeros elsewhere); each $z_{\rm ub}$ is verified $>0$ by exact rational
  interval arithmetic using
  $s\in[1246979/1000000,\;1246980/1000000]$. That bracket contains the unique
  root of $s^3+s^2-2s-1=0$ on the interval: the polynomial changes sign and
  its derivative is positive at the lower endpoint. Every equality multiplier
  is allowed to have either sign.
- **Exact dual objective / upper bound:**
  $$U=z_{\rm eq}^\top b_{\rm eq}+z_{\rm ub}^\top b_{\rm ub}
     =157-38s-70s^2=0.7677058126202496\ldots$$
  in exact arithmetic (rational interval enclosure
  $[191905393/250000000,\;76783414913/100000000000]
  =[0.767621572,\;0.76783414913]$).
- **Strict sub-1:** $U-1$ has rational interval enclosure
  $[-58094607/250000000,\;-23216585087/100000000000]$, whose upper endpoint
  is $<0$. Hence $U<1$ is proved by rational arithmetic, not only by floats.

For any feasible primal $a$, weak duality with $z_{\rm ub}\ge0$ gives
$$a_0/c=(A_{\rm eq}^\top z_{\rm eq}+A_{\rm ub}^\top z_{\rm ub})^\top a
=z_{\rm eq}^\top b_{\rm eq}+z_{\rm ub}^\top A_{\rm ub}a
\le z_{\rm eq}^\top b_{\rm eq}+z_{\rm ub}^\top b_{\rm ub}=U.$$
Since every $x\in P_2(\vartheta)$ yields a feasible $a$ by group averaging,
$\Phi_2(\vartheta)\le U<1$. This is the claimed finite-$d$ certificate.

## 5. Calibrations

- **$C_5^2$ (required):** $B_0(C_5)=\{0,\pm1\}^2$; the same LP gives
  $\Phi_2(C_5^2)\le\mathbf{1.0000000000}$ exactly. A concrete Boolean
  feasible point is the indicator of
  $C=\{(t,2t\bmod5):t=0,\ldots,4\}$, an independent set of size 5 in
  $C_5^{\boxtimes2}$ (verified pairwise non-adjacent) whose Fourier
  transform vanishes on $B_0(C_5)\setminus\{0\}$. Thus the relaxation
  allows the true value $1$ on $C_5^2$ and does not over-tighten.
- **$C_7$ $d=1$ analog:** the same construction gives
  $\Phi_1(\vartheta)\le0.6038754716096764$, matching the lead's
  $d=1$ value.
- **$C_5$ $d=1$ analog (not used as a gate):** the RLT LP gives
  $0.6180339887498948$. The user's quoted $\Phi_1(\sqrt5)=0.497058$ is
  below this upper bound (a local/true-value quantity), so there is no
  conflict; I did not reproduce that value here.
- Baselines in the task: LP $0.429810$ is a prior local **lower** bound,
  TH $0.352616$ is a separate benchmark (not an upper bound). The
  certified interval is $[0.429810,\,0.767705812620]$ (lower bound quoted
  from the lead; upper bound certified here).

## 6. Scope and honest caveats

- The upper bound is a computer-assisted algebraic certificate for the
  **symmetry-reduced RLT-2+Shor/PSD relaxation** described in §2, under
  the lead/user definitions of $P_2(\vartheta)$ and $\Phi_2(\vartheta)$.
  Soundness rests on: (i) every inequality in §2.1 is a valid RLT/moment
  consequence of $x\in P_2$; (ii) averaging over $\operatorname{Aut}(C_7^2)$
  preserves feasibility and the linear objective; (iii) the exact dual
  certificate satisfies stationarity and nonnegative inequality multipliers.
- It is a $d=2$ ($n=49$) statement only. It does not by itself imply
  anything about $\Theta(C_7)$, larger $d$, or the truth of the preprint's
  theorem, and makes no projected-ID/promotion claim.
- The numeric primal vector is the HiGHS optimum; the upper bound itself is
  established by the exact dual certificate, not by the floating primal.
- The script does not use a GPU.

## 7. JSON record

`results/booleanity_sdp.json` contains: instance sizes, orbit labels, the
LP result, the exact dual multipliers as rational triples, their sign
intervals, the exact bound tuple and rational interval, calibration results,
and the explicit $C_5^2$ Boolean code.

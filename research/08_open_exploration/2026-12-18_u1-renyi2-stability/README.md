# Rényi‑2 floor on the `u1` face and rate-level stability `Phi(eta)`

| Field | Value |
| :--- | :--- |
| Status | **open numerical exploration** — no all-n proof; two new finite facts |
| Started | 2026-12-18 |
| Question | Does the Rényi‑2 floor on the endpoint face `F_n` or the rate-level stability function `Phi(eta)` give a lever beyond the endpoint entropy floor? |
| Inputs | `2026-12-18_c1-sp-stress-test/README.md`; W6_SP `u1`-face theorem; `operation_c7_crash` R30-1 / entropy-slope inequality |
| Files | `checks/renyi_floor.py`, `checks/renyi_floor_results.json`, `checks/dnn_lift.py`, `checks/dnn_lift_results.json`, `checks/phi_probe.py`, `checks/phi_probe_results.json` |

## 0. One-screen answer

1. **The Fourier characterization is exact.** With
   `W=W_{u1}=I+u1 A(C7)`, the zeros of `W` are the characters `{±3}`; hence
   `F_n=Argmin m_n(u1)=Δ(G_n)∩ker A_n` is exactly
   \[
   \mathcal F_n=\{p\in\Delta(\mathbb Z_7^n):
   \hat p(\xi)=0\ \forall \xi\in\{0,\pm1,\pm2\}^n\setminus\{0\}\}.
   \]
2. **Rényi‑2 test.** Let `R_n=max_{p∈F_n} ||p||_2^2`. Numerically (random
   vertex sampling plus local linear ascent, not a proof):
   \[
   R_1=0.2308510081,\quad R_2=0.0631731563,\quad R_3=0.0157444089,
   \]
   with roots `0.230851, 0.251343, 0.250635`, all below
   `theta^{-1}=0.3014166092`. The Rényi constants
   `-ln(theta R_n^{1/n})` are `.2667, .1817, .1845`.
   The roots are **not** tensor powers (`R_2≫R_1²`), and the best n=2,3 points
   have supports 21 and 125 respectively (the n=3 support saturates the
   rank bound `5^3`). We found **no all-n quadratic dual**: max-atom LP and the
   DNN/Shor lift both equal `theta^{-n}` at n=1,2. So whether
   `R_n^{1/n}<theta^{-1}` uniformly is open.
3. **New endpoint entropy record at n=3.** The n=3 norm maximizer has
   `H=4.329392038989` — **below** the W6-SP recorded product value
   `H(p1⊗p2)=4.374172047937`. It is a valid `F_3` point (Fourier residual
   `1.1e-13`, energy `theta^{-3}` to `1e-15`), support 125, and gives
   `D_3(u1)≤0.2438687921` instead of `.258795462`. This refutes the
   "n=3 minimum is at p1⊗p2" form of the W6-SP conjecture; the global floor
   `.224005...` is not threatened.
4. **`Phi(eta)`.** If `Phi(eta0)>0` for any `eta0>0`, then
   `Theta(C7) ≤ theta e^{-eta0}`. So positivity is a *quantitative strict-gap
   statement*, not a softer object. If `Theta=theta`, then `Phi(eta)=0` for every
   `eta>0` (uniform maximum-code laws force it). Finite-n probes at n=1 and n=2
   stay positive for small `eta` and reach 0 only at the code thresholds
   `log(theta/3)=.10065` and `log(theta/sqrt(10))=.047969`; they do **not**
   collapse immediately. A natural mixture of an `F_n` point with a code uniform
   law also stays positive for small `eta`. But there is no uniform-in-n proof;
   the `C5` comparison is degenerate (exact theta attaining codes) and gives no
   evidence either way.

## 1. The face in Fourier coordinates

`W_{u1}` has eigenvalues `{7/theta, 1.69202147 (x2), 0.753020396 (x2), 0 (x2)}`;
zero modes are exactly `±3`. With `A_n=W^{⊗n}-theta^{-n}J^{⊗n}≽0`,
`m_n(u1)=theta^{-n}`, and `F_n=Argmin m_n(u1)=Δ∩ker(A_n)` (W6-SP).
In the Fourier basis `A_n` has eigenvalue zero on:

- the all-zero frequency (the top term cancels the `J` term),
- every frequency with at least one coordinate `±3` (because `W` is zero there).

All other product frequencies have positive eigenvalue. Therefore
`p∈ker A_n` iff its Fourier transform is supported on those frequencies, which
is the displayed `F_n` characterization. A vertex of this face has support at
most `5^n` (linear constraints rank `5^n-1`); the best n=3 vertex found has
support exactly `125`.

## 2. Rényi‑2 floor (numerical)

`H(p)≥-ln||p||_2^2`, so `R_n^{1/n}<theta^{-1}` with a uniform gap would prove
an entropy floor. The samples (`checks/renyi_floor.py`; vertices by random LP
objectives, then local ascent `p←argmax_vertex <p,q>`):

| n | best `R_n` found | `R_n^{1/n}` | `-ln(theta R_n^{1/n})` | support |
|---:|---:|---:|---:|---:|
| 1 | 0.230851008106 | 0.2308510081 | .266721 | 5 |
| 2 | 0.063173156310 | 0.2513427069 | .181676 | 21 |
| 3 | 0.015744408919 | 0.2506352321 | .184495 | 125 |

Caveat: these are the best **sampled/ascended vertices**, not certified maxima.
The n=1 maximum is exact (7-vertex polygon; all vertices cyclic shifts of `p1`);
n=2,3 are numerical lower bounds on `R_n`.

No tensorization: `R_2=0.06317 > R_1^2=0.05329`. The roots are not monotone
(`.23085, .25134, .25064`), though the supermultiplicative limit is ≥ every
subsequence-root; the values are consistent with a limit below `theta^{-1}`, but
say nothing decisive.

### Upper-bound attempts

- **Max-atom LP:** `max_{p∈F_n}p_0 = theta^{-n}` exactly (n=1,2,3). Since
  `||p||²≤max p`, this gives only the trivial `R_n≤theta^{-n}` (root
  `theta^{-1}`), not strict.
- **DNN/Shor lift:** `X=pp^T` relaxed to `X≽0`, `X≥0`, supported on
  `V_n×V_n`, `1^T X1=1`; maximize `trace X`. Values at n=1,2:
  `0.30141660938`, `0.09085197242` — again `theta^{-n}` to solver precision.
  This is the natural quadratic dual and it is tight at the trivial value.
  So no all-n bound from either; the Rényi route has no proven upper mechanism
  yet.

## 3. New n=3 endpoint entropy witness

`checks/renyi_floor_results.json` contains the n=3 maximizer of `||p||²`. It is a
valid `F_3` point:

- support 125, min weight 0, `sum=1`, `max|A p-b|=1.11e-13`;
- `p^T W^{⊗3}p = theta^{-3}` (relative error `-1e-15`);
- `H=4.329392038989234`, `Delta_3(u1)=H/3-ln theta=0.243868792083`;
- W6-SP's recorded product `p1⊗p2` has `H=4.374172047937`,
  `Delta=.258795462`. Hence the n=3 "minimum at the product" conjecture is
  numerically false at the stated precision.
- A direct SLSQP minimization of `H` over `F_3` seeded from this point did not
  go lower (status 0, residual `2.6e-14`); that is a local statement only.
- The W6-SP global endpoint floor conjecture `.224005244...` (attained by
  `p2`-tensor powers) is not affected: `.243869>.224005`.

## 4. Rate-level stability `Phi(eta)`

Define, as in the prompt,
\[
\Phi(\eta)=\liminf_{n\to\infty}\min_{p}
\left\{\frac{H(p)+\log\langle p,W^{⊗n}p\rangle}{n}:
\frac1n\log\left(\theta^n\langle p,W^{⊗n}p\rangle\right)\le\eta\right\}.
\]

### Exact consequences

- For a uniform maximum-code law `p_C` (code size `alpha_n`):
  `H(p_C)=ln alpha_n`, `⟨p_C,W^{⊗n}p_C⟩=1/alpha_n`, so the objective is exactly
  `0` and its energy parameter is `eta_n=log(theta/alpha_n^{1/n})`.
- Therefore `Phi(eta)>0` for some `eta>0` implies
  `Theta(C7) ≤ theta e^{-eta}<theta` (because otherwise `eta_n→log(theta/Theta)<eta`
  gives code laws with value 0). Conversely, if `Theta=theta`, then `eta_n→0`
  and `Phi(eta)=0` for every `eta>0`.
- If `Theta<theta` (gap `delta=log(theta/Theta)`), code laws give `Phi(eta)=0`
  for all `eta≥delta`; whether `Phi(eta)>0` for some `eta<delta` is exactly a
  **rate-level stability** question about approximate minimizers — not
  automatic, and not known.

### Finite-n curves (exploratory SLSQP; not certified)

The script `checks/phi_probe.py` minimizes the numerator+denominator by SLSQP
with the energy constraint. Values (`Delta=(H+logE)/n`; `eta` is the normalized
energy excess; one n=1/n=2 start is the endpoint witness; random starts too):

| eta | n=1 min | n=2 min |
|---:|---:|---:|
| 0 | .328374 | .224003 |
| .001 | .309696 | .175384 |
| .005 | .258458 | .123479 |
| .01 | .168333 | .103044 |
| .02 | .154697 | .035745 |
| .04 | — | .018709 |
| .047 | — | .004353 |
| .048 | — | ~0 (at .047969) |
| .05 | .119528 | — |
| .08 | .067265 | — |
| .10 | .004556 | — |

The n=1 product curve reaches zero at `log(theta/3)=.100650`: the 1-coordinate
code of size 3. The n=2 curve reaches zero at `log(theta/sqrt(10))=.047969`:
the n=2 10-code.
These are finite-n, not limits; the thresholds decrease with n toward
`log(theta/Theta)` (≥ .01787 from the certified lower bound). We found no
immediate collapse: the curves remain positive for small `eta`.

### Why the naive "blurred ghost" does not kill `Phi` immediately

Let `p*∈F_n` (`E=theta^{-n}`) and let `q` be uniform on a code of size `m`
(`q^TW^{⊗n}q=1/m`, cross term `p*^TW^{⊗n}q=theta^{-n}`). The mixture
`p_t=(1-t)p*+tq` has
\[
\theta^n\,p_t^TW^{⊗n}p_t =1+t^2(\theta^n/m-1).
\]
To reach a small threshold `eta<log(theta/m^{1/n})=delta_n`, one needs
`t≈e^{-(delta_n-eta)n/2}`, exponentially small. Since
`H(p_t)≥(1-t)H(p*)+tH(q)`, the normalized gap is bounded below by
`(1-t)c-t delta_n+eta` (where `c=Delta(p*)`), which tends to `c>0` as
`n→∞` for fixed small `eta`. So this particular blurred family does not
collapse; a different near-minimizer (a genuine ghost) would have to be found.
The C5 comparison shows nothing about a positive `eta`: C5 already has
exactly theta-attaining codes at the endpoint, so its endpoint floor is 0.

## 5. Status / next

- Rényi‑2 numerical data are consistent with a uniform gap below `theta^{-1}`,
  but no all-n upper bound was found; the natural quadratic (DNN) dual is
  tight at `theta^{-n}`.
- The n=3 endpoint entropy floor is lower than the recorded product value;
  update the W6 endpoint conjecture at n=3.
- `Phi(eta)>0` for any `eta>0` would be a quantitative strict-gap theorem;
  finite n and simple blurred mixtures are consistent with positivity, but
  no n-uniform statement is proved. If `Theta=theta`, it must fail for every
  `eta>0`.
- Next computations: (i) find a non-DNN/SOS upper bound for `R_n` at n=2,3;
  (ii) search for `F_n` vertices with smaller entropy than `.243869` at n=3
  and for n=4; (iii) test whether `Phi(eta)` is positive at any fixed small
  `eta` using a feasibility/SOS dual rather than SLSQP.

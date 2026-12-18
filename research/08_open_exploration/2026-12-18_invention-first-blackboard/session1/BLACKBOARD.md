# BLACKBOARD — invention-first session 1, after Round 0

**Status:** Round 0 complete.  All objects below are candidates only; none has been
ranked, prior-art checked, or killed.  Full definitions and derivations are in
`round0/inventor-a.md`, `round0/inventor-b.md`, `round0/inventor-c.md`.

**Notation:** `G_n = (Z/7Z)^n`, `B_n = {0,±1}^n`, `D_n = B_n ∪ {0}`, `alpha_n =
alpha(G_n)`, `theta = theta(C7)`.

## 1. Objects (30)

### From Inventor A
- **A1 Escape hypergraph `E(C)`; witness number `tau(C)`; escape width `ew(C)`.**
  Edges are the escape sets `E(x,y) = {i : x_i != y_i}` of distinct codewords;
  `tau(C)` is a transversal number, `ew(C)` the minimum escape-set size.  Projection
  to `tau(C)` coordinates is injective on `C`.  (A-D1)
- **A2 Proximity polynomial `P_C(t) = (1/|C|^2) sum_{x,y in C} t^{r(x,y)}`** where
  `r(x,y) = # close coordinates`.  `[t^n]P_C = 1/|C|` iff `C` is a code; `P_C'(1)=n-W(C)`.
  (A-D2)
- **A3 Witness load vector `p_i(C)=Pr(i in E(X,Y))`, load `W(C)=sum_i p_i`, escape entropy.**
  (A-D3)
- **A4 Robust escape numbers `A_n(s)=max{|C|: ew(C)>=s}` and robust capacity curve
  `rho(c) = limsup A_n(floor(cn))^{1/n}`.**  `A_n(1)=alpha_n`, `A_n(n)=3`.
  (A-D4)
- **A5 Closed-neighborhood multiplicity profile `nu_C(k)` and overlap energy
  `O(C)=sum_z binom(m_C(z),2)`**, where `m_C(z)=|C cap N[z]|`.  (A-D5)
- **A6 Difference fingerprint / autocorrelation `r_C(d)=|C cap (C+d)|`.**
  (A-D6)
- **A7 Box spectral probability measure `mu_C(k)=|hat 1_C(k)|^2/(7^n |C|)` and its
  Lambda-moments `M_r(C)`.**  (A-D7)
- **A8 Umbrella weight polytope `U(C7)` and profile `U(C)=sup_a L_C(a)`** — a fixed
  seven-cycle polytope of local handle weights; `U(C)<=1` is the Bessel bound.
  (A-D8)
- **A9 Escape-killed PSD kernel rank `ekr_n`:** minimum PSD rank of a kernel with
  diagonal 1 and zeros off the forbidden box.  (A-D9)
- **A10 SOS/Lasserre capacity ladder `Lambda^{(d)} = limsup (lambda_n^{(d)})^{1/n}`.**
  (A-D10)

### From Inventor B
- **B1 Toroidal 2-cube hypergraph `K_n`, matching number `alpha_n`, fractional matching
  `(7/2)^n`, packing gap `gamma_n=(7/2)^n/alpha_n`.**  (B-2.1)
- **B2 Relative anticode volume `A(C)`:** max size of `A` with `(C-C) cap (A-A)={0}`.
  `|C| A(C) <= 7^n`; `A(C)>=2^n`.  (B-2.2)
- **B3 Saturation shadow `N^+(C)=C+D_n`, slack `s(C)=7^n-|N^+(C)|`, isoperimetric
  profile `I_n(k)=min |N^+(C)|`.**  (B-2.3)
- **B4 Block-compatibility graph `X_n`** on independent subsets of `G_n`; exact slicing
  identity `alpha_{m+n} = max_phi sum_u |phi(u)|` over weighted graph homomorphisms
  `G_m -> X_n`.  `X_1` has 29 vertices.  (B-2.4, B-3.1)
- **B5 C7-separation dimension `sep_7(M)`:** least number of 7-ary coordinates
  separating `M` items by gaps >=2.  (B-2.5)
- **B6 Signed-sum-free column sequence / linear defect `d_7(n)`:** minimum r for a
  {0,±1}-dissociated sequence in F7^r; gives the linear-code rate.  (B-2.6)
- **B7 Fourier cube-silent spectrum `P_n`:** probability measures on `G_n` whose Fourier
  transform vanishes on `D_n\{0}`.  Codewords' spectra lie in it.  (B-2.7)
- **B8 Coordinate information rent `R(C)=sum_i H_7(X_i)-H_7(X)=log_7(prod_i |pi_i(C)|/|C|)`.**
  `R(C)=0` implies `|C|<=3^n`.  (B-2.8)
- **B9 Maximal-triple box collision `kappa(C)`:** distribution of `C` over the `7^n`
  products `B_t = prod_i (t_i+{0,2,4})` of maximal independent triples.  (B-2.9)
- **B10 Lovasz Bessel defect `delta(C)=1-|C|/theta^n` and handle-leak projector**
  `P_C=sum_c |U_c><U_c|` for an explicit 5D orthonormal representation.  (B-2.10)

### From Inventor C
- **C1 Cube-packing efficiency `delta_n = 2^n alpha_n/7^n`, root `rho=2 Theta(C7)/7`.**
  (C-2.1; note this `delta` is not B10's Bessel defect)
- **C2 Fourier spectral measure `p_S(k)=|hat 1_S(k)|^2/(7^n |S|)`, spectral defect
  `D(S)=sum_k p_S(k) m(k)-1 = 2e(S)/|S|`, negative load `L(S)`.**  (C-2.2, C-3.1)
- **C3 Repair distance `r(S)=|S|-alpha(G_n[S])`** and repair profile `r_n(k)`.
  (C-2.3)
- **C4 Separation length `c(m)=min{n: alpha_n>=m}`.**  (C-2.4)
- **C5 Fractional separation number `c*(m)`:** fractional cover of `K_m` by single-
  coordinate separation graphs.  `3(m-1)/(2m) <= c*(m) <= 3/2`, limit `3/2`.
  (C-2.5, C-3.5)
- **C6 Secant direction-radius profile `Pi(S)`** on `PG(n-1,7)` — short lines vs long
  lines and radii 1,2,3.  (C-2.6)
- **C7 Tensor diagonal capacity `kappa(M)=lim dex(M^{tensor n})^{1/n}`** for any
  nonnegative matrix with diagonal 1; `kappa(W)=Theta(C7)` for the 7-cycle convolution
  matrix.  (C-2.7)
- **C8 Independence-complex Betti profile `beta_{n,p}` and homological capacity `h`.**
  `Ind_1` has reduced rational homology concentrated in degree 2.  (C-2.8, C-4.3)
- **C9 One-coordinate fibre-profile polytope `P_n = conv{(|S^{(0)}|,...,|S^{(6)}|)}`**
  with `v_j+v_{j+1}<=alpha_{n-1}`.  (C-2.9)
- **C10 Linear packing dimension `d_n=max dim(V)` for `V<=F7^n` avoiding `B_n\\{0}`,
  linear capacity `Theta_lin=7^{lim d_n/n}`.**  (C-2.10)

## 2. Identities and conjectures (15)

| id | statement | type |
| :--- | :--- | :--- |
| A-I1 | every maximum code, every coordinate `i`, has a pair with escape set exactly `{i}`; `|C|>alpha_{n-1} => tau(C)=n` | **proved** in note |
| A-I2 | `lim_n A_n(s)^{1/n}=Theta(C7)` for every fixed `s` | **proved** in note |
| A-I3 | `P_C(t)` has all real zeros in `(-inf,0]` for every code | speculation |
| A-I4 | the uniform vector `(1/theta,...,1/theta)` lies in the umbrella polytope `U(C7)` | conjecture |
| A-I5 | `1 < rho(c) < Theta^{1-c}` for all `c in (0,1)` | speculation |
| B-3.2 | `limsup_n alpha_n/theta^n > 0` (Bessel handle weight does not vanish along a subsequence) | speculation |
| B-3.3 | `lim d_7(n)/n = 1-log_7 theta` | speculation |
| B-3.4 | anticode rigidity: max `|A|` with `(A-A) cap (A0^n-A0^n)={0}` is `2^n` | speculation |
| B-3.5 | rent-advantage `R(C) >= log_7(|C|/3^n)` | speculation |
| C-3.2 | strict product gain `alpha_{m+n}>alpha_m alpha_n` for all `m,n>=1` | speculation |
| C-3.3 | a maximum code exists whose coordinate marginals are as equal as possible | speculation |
| C-3.4 | linear-capacity threshold `r_lin=log_7(7/3)`, `Theta_lin=7/3` | speculation |
| C-3.5 | `c*(m)->3/2` | **proved** in note |
| B-3.1 | exact slicing identity for `alpha_{m+n}` | **proved** in note |
| C-3.1 | Fourier-collision identity `sum_{b in B_n} r_S(b)=|S|+2e(S)` | **proved** in note |

## 3. Overlaps / families (not judgments)

- **Fourier spectra:** A7, B7, C2, C6, A-D7 — same `p_S`, defects, moments.
- **Escape/witness geometry:** A1, A3, A4, C3, A2.
- **Packing/anticode/shadows:** A5, B1, B2, B3, B9, C1, C9.
- **Linear/separating codes:** B5, B6, C4, C5, C10.
- **Exact finite-state / homological objects:** B4, C7, C8.
- **Spectral relaxations:** A8, A9, A10.
- **Quantitative deficits:** B10, C1.
- **Information/entropy:** B8, A3, C5.

## 4. Questions the chair wants Round 1 to collide

1. Can **B4's exact slicing graph `X_n`** be compressed using the symmetry of `G_n` into
   a small exact object, and does it meet **A1's escape hypergraph**?
2. Does **A-I1's critical-coordinate identity** force real structure in **B4/X_n** or
   in **C8/C9**?
3. Are **A2's proximity polynomial** and **C2's Fourier defect** independent
   coordinates, or related by a transform?
4. Does **B10/C1's Bessel/cube-packing deficit** have a monotone/limit signal that can
   be computed at n=4,5?
5. Do **B2's anticodes** and **A5's overlap energy** give the same bound at small n?
6. Are **B8's information rent** and **C5's fractional separation** the same functional
   after a Legendre transform?

No action items are closed; no prior-art comparison has been made.

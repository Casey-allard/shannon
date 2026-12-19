# Track W small types — fixed-type Lovász θ and Delsarte/type-LP on \(C_5\)

| Field | Value |
| :--- | :--- |
| Status | **closed numerical check — no asymptotic gap found; definitions clarified** |
| Started | 2026-12-18 |
| Question | Does the fixed-type Delsarte/type LP at \(P=(2,1,1,1,1)/6\) or \((2,2,1,1,1)/7\) separate from Marton \(\lambda(C_5,P)\), or is it \(\vartheta_w\)-tight? |
| Files | `checks/trackw_smalltype.py`, `checks/trackw_smalltype_results.json` |

## 0. One-screen answer

1. **Uniform calibration works.** The Delsarte LP on \(C_5^n\) with the \(q=5\)
   Krawtchouk matrix (the \(D_5\wr S_n\) type-LP) gives exactly
   \(\sqrt5^{\,n}\) for n=1,...,7 (2.2360679775, 5, 11.1803399, 25,
   55.9016994, 125, 279.5084972). Our additional type-margin LP also gives
   \(\sqrt5^5=55.9016994\) at the uniform n=5 type.
2. **Fixed-type Lovász θ at the two small nonzero types (SDP, not a scalar LP):**
   \[
   \vartheta(C_5^6[T_P])=45.0003,\qquad
   \vartheta(C_5^7[T_P])=104.9995
   \]
   (SCS; values numerically 45 and 105). Both are far **below** the Marton
   bounds \(e^{6\lambda}=108.0000\) and \(e^{7\lambda}=204.3781\).
3. **But this is not an asymptotic gap.** Vrana's Proposition 3.4 gives, for every
   spectral point \(f\),
   \[
   F_f(C_5,P)=\lim_{n\to\infty}\frac1n\log f(C_5^{\boxtimes n}[T_P^n]),
   \]
   and for the Lovász theta \(F_\vartheta(C_5,P)=\lambda(C_5,P)\), Marton's
   entropy. Hence
   \[
   \lim_{n\to\infty}\vartheta(C_5^{\boxtimes n}[T_P])^{1/n}=e^{\lambda(C_5,P)}.
   \]
   The finite-n deficits (θ/e^{nλ}=0.4167 at n=6, 0.5138 at n=7) are exactly
   the expected convergence to the Marton value, not a strict asymptotic drop.
4. **The natural type-margin Delsarte LP is θ-tight in the unweighted sense and
   does NOT see P:** its value is \(5^{n/2}\) (125 at n=6, 279.5085 at n=7),
   equal to the unweighted Delsarte/theta bound, and **above** \(e^{nλ}\).
   It cannot yield a bound below Marton's λ.
5. **The "D5≀S_n fixed-type LP" is not well-defined as a scalar LP.** \(D_5\)
   does not preserve a generic type P. The exact-type orbital algebra is the
   \(S_n\)-invariant commutant; it has 115 (n=6) and 219 (n=7) symmetric orbital
   basis elements and is noncommutative, so the natural type-aware Delsarte bound
   is an SDP (i.e. the fixed-type Lovász theta above), not an LP. The marginal
   LP we tested is a weaker relaxation that collapses to the unweighted bound.

**Conclusion:** no Track W lead from these small types. This closes the
provenance gap for the two finite types: the fixed-type theta is below Marton
at finite n but the asymptotic limit is Marton’s λ by a theorem; the naive
type-margin LP is \(\sqrt5^n\), not type-aware.

## 1. Computed values

| object | \(n=6,\ P=(2,1,1,1,1)\) | \(n=7,\ P=(2,2,1,1,1)\) |
| :--- | ---: | ---: |
| \(\|T_P\|\) | 360 | 1,260 |
| \(\lambda(C_5,P)\) | 0.7803552021 | 0.7599959563 |
| \(e^{n\lambda}\) | 107.9999984 | 204.3780968 |
| \(\vartheta(T_P)\) (S_n-reduced SDP) | 45.00031 | 104.99952 |
| \(\vartheta^{1/n}\) | 1.885975 | 1.944200 |
| θ / \(e^{n\lambda}\) | 0.41667 | 0.51375 |
| naive type-margin Delsarte LP | 125.0 | 279.5085 |
| left/right type-margin LP | = unweighted Delsarte \(\sqrt5^n\) | = same |

Calibration: for n=1..7 the unweighted Delsarte LP values are
`[2.2360679775, 5.0, 11.1803398875, 25.0, 55.9016994375, 125.0000000000, 279.5084971875]`,
equal to \(\sqrt5^n\) (floating errors <2e-10).

`θ` is numerical (SCS, eps=1e-5; solve times 2.8 s and 174.7 s). It is not a
certified exact rational value. The n=6 value is 45.00031 (solver tolerance),
the n=7 value 104.99952; both are close to integers 45 and 105.

## 2. What was computed, precisely

### Marton \(\lambda\)

Using the theta-body SDP from H22-001:
\[
\lambda(C_5,P)=H(P)+\max\{\sum_i P_i\log x_i:\ Y\succeq0,\ Y_{00}=1,\
Y_{0,i+1}=Y_{i+1,i+1},\ Y_{i+1,j+1}=0\ \text{on cycle edges}\}.
\]
CLARABEL gives the values in the table. \(e^{6\lambda}=107.9999984\), i.e.
numerically 108; whether 108 is exact is not proved here.

### Fixed-type Lovász theta

For \(G_P=C_5^{\boxtimes n}[T_P]\),
\[
\vartheta(G_P)=\max\{\langle J,X\rangle:\ X\succeq0,\ \operatorname{tr}X=1,\
X_{ij}=0\ \text{for edges of }G_P\}.
\]
We average over the coordinate-permutation group \(S_n\), which preserves
\(T_P\), and write \(X=\sum_O x_O A_O\) over the symmetric \(S_n\)-orbitals
\(O\) on \(T_P\times T_P\). There are 115 symmetric orbitals at n=6 and 219
at n=7 (before symmetrization 192 and 378). The orbital algebra is
noncommutative (it has more orbitals than the 11 irreps of S6), so this is
genuinely an SDP, not a scalar Delsarte LP. We solve it with SCS.

Why this is the exact θ: for any feasible X, averaging over the finite
automorphism group S_n preserves feasibility and objective, so an
S_n-invariant optimum exists. We restricted to the invariant commutant, which
therefore has the same SDP optimum.

### The natural "type margin" Delsarte LP (a negative test)

The record never wrote the "D5≀S_n-symmetrized fixed-type LP" explicitly.
The natural linear relaxation is:

- variables \(C_t\ge0\) (probability that two independent uniform codewords
  have difference type t), normalized \(\sum_tC_t=1\);
- Delsarte inequalities \(\sum_t C_t\phi_m(t)\ge0\) from the q=5 Krawtchouk
  matrix;
- \(C_t=0\) on edge difference types;
- a 5×5 matrix \(R\ge0\) with row and column sums \(P\) (the average
  letter-pair margin), coupled by
  \[
  \sum_t C_t\, t_c/n=\sum_{\operatorname{dist}(a,b)=c}R_{ab}
  \qquad(c=0,1,2).
  \]
- minimize \(C_{(n,0,0)}=1/M\), giving an upper bound \(M\le1/C_0\).

This LP gives 125 at n=6 and 279.5085 at n=7, exactly \(5^{n/2}\). Hence it
does not see the type P at all; it is the ordinary unweighted Delsarte
bound, and it is **above** \(e^{n\lambda}\). It is not a useful fixed-type
bound and cannot be the intended "type-LP".

The reason it cannot see P: fixing only the **average** letter-pair margin
(the one-point type margin) leaves the unweighted Delsarte optimum feasible.
A genuine fixed-type linear program would need the exact-type constraints
that are not linear in the difference distribution; the S_n-orbit algebra is
noncommutative, so the natural Delsarte bound is the SDP above.

## 3. All-n / submultiplicative limit

By Vrana (Probabilistic refinement of the asymptotic spectrum of graphs,
Prop. 3.4), for any spectral point f,
\[
F_f(G,P)=\lim_{n\to\infty}\frac1n\log f(G^{\boxtimes n}[T_P^n]).
\]
The probabilistic refinement of the Lovász theta is Marton's
\(\lambda(G,P)\) (Vrana §3/§4, citing Marton [Mar93]). Hence
\[
F_\vartheta(C_5,P)=\lambda(C_5,P),\qquad
\lim_n\vartheta(C_5^{\boxtimes n}[T_P])^{1/n}=e^{\lambda(C_5,P)}.
\]
So the finite-n values \(45<108\) and \(105<204.38\) are **finite-size
deficits**, not an all-n asymptotic gap. Their roots \(1.886,1.944\) are
approaching \(e^{\lambda}=2.182,2.138\) from below; the ratios θ/e^{nλ}
increase from .4167 to .5138.

For the naive Delsarte LP the limit is \(\sqrt5=2.236>e^\lambda\), so it cannot
give a gap either. No standard Delsarte/Lovász all-n limit can beat
\(\lambda(C_5,P)\) here; a genuinely new type-aware bound (not the SDP theta)
would be needed.

## 4. Files / reproducibility

- `checks/trackw_smalltype.py` — computes all of the above; outputs
  `checks/trackw_smalltype_results.json`.
- Requires numpy, scipy, cvxpy (CLARABEL and SCS). The q=5 Krawtchouk
  functions are imported from the existing Step-21 `qpsi_lib`.
- No wick GPU was used; all local CPU. No job left running.

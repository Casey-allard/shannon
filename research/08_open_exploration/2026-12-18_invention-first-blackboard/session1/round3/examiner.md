# Independent adversarial examination — Round 3

**Scope.** Independent recomputation from the definitions in `../round0/` and `../round2/`;
no Round-2 files were edited. The two added scripts in this directory are
`examiner_checks.py` (U dispute, A-I3, proximity–Fourier, umbrella/SDP arithmetic) and
`examiner_enum.py` (fresh exhaustive n=2 enumeration). All exact arithmetic below is
integer/rational; decimals are labelled. Both scripts run clean.

## 0. Verdicts

| item | verdict |
|---|---|
| U dispute: `U({(0,2)})=1/4`, `U(C10)=1` (lead-U) | **accepted** |
| sceptic-U's `U(C)=1` for every nonempty code | **refuted**; failing line `sceptic-U.md:41` |
| convexity of `W7`; PSD completion criterion; uniform total-weight maximum | **accepted** |
| "`W7` is not a polytope" | **needs correction**: not established by the displayed argument |
| A-I3 refutations (2-point; 33-code; 25-word) | **accepted** |
| n=2 threshold theorem `P` real-rooted iff `P'(1)^2 >= 4/M` | **accepted**; exhaustively confirmed |
| proximity–Fourier identity and coefficient normalizations | **accepted**, no missing normalization |
| 980-code census, `q=(16,16)` for all 980, 33-code `q=(73,70,81)` | **accepted**; independently reproduced |
| Lead-X profile/gluing counts, `S_3=4`, 210 profiles, orbit data | **accepted** |

## 1. The U dispute: lead-U is right; sceptic-U is wrong

**Failing line.** `../round2/sceptic-U.md:41` asserts: “`U` is invariant under independent
cyclic shifts of the two coordinate alphabets.” This is false. The optimization uses one
common local vector `a in W7` for every coordinate, but an independent shift `s_j` requires
the relabelled vector `a^(s_j)` in coordinate `j`; for distinct `s_j` these are different
vectors, not one element of `W7`. Concretely, for a code `C` and shift
`s=(s_1,...,s_n)`,
\[
L_{C+s}(a)=\sum_{x\in C}\prod_j a_{x_j+s_j}.
\]
The right side is invariant only when all `s_j` agree (then it is `L_C` at the cyclically
relabelled vector). Simultaneous diagonal shifts `s_1=...=s_n`, and simultaneous graph
automorphisms (`D_14`), do preserve `U`; independent shifts do not.

**Counterexample.** `C={(0,2)}` is a code. Since `u_0 perp u_2`, Bessel gives
`a_0+a_2<=1`, hence `L_C(a)=a_0a_2<=1/4`; lead-U's explicit umbrella
(`u0=(e0+e1)/sqrt2`, `u2=(e0-e1)/sqrt2`, `h=e0`, other `u_i` as listed) checked with
unit residual `1.1e-16`, forbidden inner products `0`, weights
`(1/2,0,1/2,0,0,0,0)`, `L=1/4`; thus `U({(0,2)})=1/4`. Translating by the **non-diagonal**
shift `(0,-2)` gives `C'={(0,0)}`, for which `U=1` is attained by `a_anchor`. Equivalently
the shifted weight required to copy the anchor is `(1,0,1,0,0,0,0)`, which violates
`a0+a2<=1` (indeed `a0=a2=1` would force `u0=u2=h` while `u0 perp u2`).

**Best repair.** Restrict the claim to: `U(C)=1` whenever `C` contains a word in `K^n` for
a clique `K` of `C7` (or has such a word after a *diagonal* shift), and `U` is invariant
only under simultaneous diagonal translations/graph automorphisms. Then sceptic-U's anchor
computation itself is valid, but its conclusion (S1), and all consequences depending on it
(notably (S7), the “anchor sanity test” for every code, and the claim that only the fixed
uniform arm is informative), do not follow. `U({(0,2)})=1/4` is the explicit counterexample.

**Positive verifications.** `a_anchor=(1,0,0,0,0,0,1)` from
`h=u0=u6=e0,u1=u2=e1,u3=e2,u4=e3,u5=e4` has zero unit/orthogonality residual and is in
`W7`. Both displayed 10-codes are codes: lead-U's list contains `(0,0)` as the only word
supported in `{0,6}^2`, giving `L(a_anchor)=1`; calculator's list contains `(6,6)` as the
only such word and also gives `1`. Hence `U(C10)=1` for both by Bessel; the uniform value
is `L_C(a*)=10/theta^2=0.9085197228222656...`, and `U(C10)>L_C(a*)`. Calculator's
`a^(p)=(0,0,p,p,1-p,1-p,0)` family for its 10-code is feasible for all tested `p` and
gives `L=p^2+p(1-p)+(1-p)p+(1-p)^2=1` (exact Fractions at `p=1/3`). The n=1 triple
`{0,2,4}` has `U=1` (both `a=(1/3,0,1/3,0,1/3,0,0)` and `a_anchor` give 1) and
`L(a*)=3/theta=0.9042498275...`; `U({0})=1`; `U(A_0^n)=1`, since
`L_{A_0^n}(a_anchor)=(a_0+a_2+a_4)^n=1`.

## 2. A-I3 refutations and n=2 threshold

**Accepted.** `S={(0,0),(2,2)}` is a code; ordered proximity counts are
`{r=0:2, r=2:2}`, so `P_S(t)=(1+t^2)/2`, roots `±i`. This alone refutes A-I3 for
arbitrary codes.

The Appendix-A 33-code: 33 distinct words, zero forbidden pairs; ordered counts
`[r=0:216, r=1:392, r=2:448, r=3:33]`, so
`P_C(t)=(216+392t+448t^2+33t^3)/1089`; its cubic discriminant is
`-33,636,700,352` and roots are `-12.67962969...`, `-0.44806394...±0.56165543... i`.
Its escape-set census is `q=(73,70,81)`, pair counts `N1=224,N2=196,N3=108`, and
`p=(622/1089,622/1089,636/1089)`, `W=1880/1089`. (Maximality uses the pack value
`alpha_3=33`; I did not re-solve that independent-set problem.) The 25-word sceptic-P set
also verifies: code, ordered counts `(114,262,224,25)`, discriminant `-687981900`.

**Threshold.** For a code in `G2`, `a_2=1/M` and
`Delta=P'(1)^2-4/M`; testing 5,777 random codes plus boundary cases found
`P` real-rooted iff `Delta>=0`. Stronger: the independent full enumeration reproduced
all sizes and negative-`Delta` counts of lead-P exactly:
`|C|=2..8`: `392, 8722, 25725, 144452, 114758, 63700, 14161` negative; `|C|=9,10`: zero.
Thus the threshold `M=9` is sharp.

## 3. Proximity–Fourier

**Accepted; no missing normalization.** Writing
`lambda_j=1+2 cos(2πj/7)`, `p_S(k)=|hat 1_S(k)|^2/(7^n M)`, the displayed identity was
verified to `<=1.8e-15` at `t in {0,0.3,1,1.7,2.5}` for all 127 nonempty subsets of `G1`
(including non-codes), both 10-codes and the 33-code. `sum_k p_S(k)=1`,
`W_0=M/7^n`, the Fourier eigenvalues are `7 1_{j=0}+(t-1)lambda_j`, and
`(P3),(P4),(P5)` pass exactly/numerically. The `W_j` are genuinely signed (e.g. for
C10-lead `(-0.02449,-0.76327)` for `j=1,2`), as lead-P states. The only caveat is scope:
`P <-> (W_0,...,W_n)` is a bijection, not `p_S <-> P`; lead-P §1.3 states this correctly.
Explicit polynomials: both 10-codes `(13+32t+5t^2)/50`, `A_0^2` `(4+4t+t^2)/9`, non-code
`{0,1,3}` `(4+5t)/9`.

## 4. Census (independent recomputation)

I wrote a new row-state DFS without importing any Round-2 script: all 29 independent
subsets of `C7`, cyclic compatibility of consecutive rows. Results:

- total `1,796,859` codes; size counts
  `{0:1,1:49,2:980,3:10388,4:63553,5:229908,6:486668,7:576856,8:346381,9:81095,10:980}`;
- `980` labelled maximum 10-codes; `q` distribution over all 980: `{(16,16): 980}`;
- row-size profiles: seven rotations of `(1,1,2,1,2,1,2)`, each multiplicity `140`;
- `200` codes contain `(0,0)`; `20` translation orbits; full `D14 x D14 x swap` orbits
  `[392,392,196]`;
- the Appendix-A 33-code has `q=(73,70,81)` and the escape counts above (direct pair count).

## 5. Umbrella geometry

- **Convexity accepted.** Lead-U's direct-sum construction is algebraically correct:
  `alpha_i^2+beta_i^2=1`, forbidden inner products are `0`, `|<w_i,g>|^2=z_i`
  (checked to `2.2e-16`).
- **PSD membership accepted.** `W_ii=1-a_i`, `W_ij=-sqrt(a_i a_j)` for forbidden pairs,
  adjacent entries free; equivalences match the explicit vectors. Numerical SDP:
  `a_anchor`, `a_uniform`, `(1/2,0,1/2,0,0,0,0)` feasible; `(1,0,1,0,0,0,0)` infeasible.
- **Uniform total-weight accepted.** Uniform `c1` is feasible iff the circulant
  eigenvalues `mu_k(c,x)` are nonnegative; HiGHS LP gives `c_max=1/theta` (difference
  `5.6e-17`), active `k=0,3,4`, `x=0.25354152...`; B10's explicit representation gives
  `a*=(1/theta,...,1/theta)` (unit/orthogonality residuals `<2e-16`), and cyclic averaging
  plus convexity gives `sum_i a_i <= 7/theta=2.1099162641...` with equality at `a*`.
  `q_K` extreme-point argument is valid.
- **`W7` not a polytope: needs correction.** The displayed argument only shows `W7` is
  not the stable-set theta body (`7/theta<3`); it does not prove non-polyhedrality. Either
  supply a curved-boundary argument or drop “not a polytope.” No counterexample to the
  assertion itself was found.
- Other spot checks: `p_i<=2/3`, the profile proof, and all 210 weak compositions of
  `S_3=4` giving integer profiles with `3<=v_j<=7`, `sum v=33`, are consistent; `q_K`
  support and `U(A_0^n)=1` arguments accepted.

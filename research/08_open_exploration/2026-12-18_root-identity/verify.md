# Independent verification: root identity and pool root geometry

Verifier: root-verifier (task-7), 2026-12-18.

**Scope.** I read [README.md](README.md) (still the stub), [pool_root_separator.py](checks/pool_root_separator.py),
[root_identity_named.py](checks/root_identity_named.py), [root_identity_named.json](checks/root_identity_named.json),
[pool_root_summary.json](checks/pool_root_summary.json), the two pool files and the input files
[exact_marginals.json](../../2026-12-18_spc-proof-blackboard/checks/marginals/exact_marginals.json) and
[S57_below_T_point.json](../../2026-12-18_spc-proof-blackboard/checks/theory/S57_below_T_point.json).
I wrote independent Python code from the supports; I did not import any campaign module. Named-point arithmetic
was exact rational arithmetic (fraction-free integer solve, s = 3/5); pool arithmetic was float64.

## Verdict (short)

- The identity and its sign are **correct**. Degree/multiplicity/root-at-1 are not issues in either pool, but the
  general statement needs the degree/multiplicity qualifiers (below).
- All named-point numbers reproduce: q, roots, φ, ρ, pair contribution, |t_c|, D_o, residual, C1, R.
- The pool counts reproduce: 1 and 3 points with C1 ≤ 0, all inside the wedge; wedge fraction 3118/3301 = 94.456%
  (s = 0.6), 3085/3248 = 94.982% (s = 0.615), pooled 6203/6549 = 94.717%; all below/at-line points are in the wedge.
- **Correction.** D_o **does** have disjoint ranges across C1 signs in both pools and pooled. An unqualified
  "no single root statistic has disjoint ranges" is false if D_o is included. Among φ, ρ, pair, tmod, q3 only,
  none is disjoint in both pools; ρ, pair and q3 are disjoint in the 0.615 pool alone and fail at 0.6 only
  because of S65.
- The wedge implication is valid but needs **R ≥ 0** (supplied here by the prior proved theory-1, R ≥ 2V_h).
  It strictly extends the real-root criterion, but it covers only 346/6549 = 5.28% of the pool points (all with
  C1 > 0) and **no below-T point and no C1 ≤ 0 point**. It gives no below-line consequence.

## 1. Algebra

Let

    G(t) = E_q[t^a] = p^T (I + t s A)^{⊗3} p / m = Σ_{a=0}^3 q_a t^a,

so G(1) = 1. Then G'(1) = E_q[a] and G''(1) = E_q[a(a−1)], hence

    G''(1) − G'(1)^2 = E_q[a^2] − E − E^2 = Var_q(a) − E = D_o.

Write the factorization as G(t) = q_3 ∏_{j=1}^3 (t − t_j). Since G(1) = 1, q_3 ∏_j (1 − t_j) = 1, so

    G(t) = ∏_{j=1}^3 (t − t_j)/(1 − t_j).

The logarithmic derivatives are

    G'(t)/G(t) = Σ_j 1/(t − t_j),       (G'/G)' = −Σ_j 1/(t − t_j)^2.

At t = 1 (where G(1) = 1) this gives G'(1) = Σ_j u_j and G''(1) − G'(1)^2 = −Σ_j u_j^2 with u_j = 1/(1 − t_j).
Therefore

    D_o = G''(1) − G'(1)^2 = −Σ_j u_j^2 = −Σ_j (1 − t_j)^{-2}.

Sign: a real root has u_j^2 ≥ 0 and contributes ≤ 0 to D_o. A nonreal conjugate pair with u_j = ρ e^{±iφ}
contributes −(u_j^2 + conj) = −2ρ² cos(2φ) to D_o, which is positive exactly when φ = |arg(1−t_j)| lies in
(π/4, 3π/4). So D_o can have either sign.

**Edge cases.**

- **Degree.** If q_3 = 0, use d = deg G ≤ 2 roots in the same product formula (the identity is then over d roots,
  counted with multiplicity); a missing root is a root at infinity with u = 0 and contributes nothing. If G ≡ 1
  the empty sum is 0 = D_o. In the actual data q_3 > 0 at every point (min 0.008924 across both pools), so
  degree 3 always.
- **Root at 1.** Impossible when G(1) = 1 ≠ 0 (which requires m > 0; m > 0 at all points here). Numerically
  min_j |1 − t_j| = 2.110 across the pools, so there is no near-singularity.
- **Multiplicity.** The logarithmic derivative counts a repeated root with multiplicity, so the identity remains
  true. In fact no pool point has a repeated root: all cubics have discriminant < 0 (min |discriminant| =
  1.43e−5), hence one simple real root and one simple conjugate pair.
- q is real, so nonreal roots come in conjugate pairs; p > 0 and W = (I+sA)^{⊗3} ≥ 0 entrywise, so q_a ≥ 0
  and G is a probability generating function on {0,1,2,3}.

**Exact algebraic cross-check.** The numbers u_j are the roots of
H(u) = u^3 G(1 − 1/u) = u^3 − E u^2 + (q_2 + 3q_3) u − q_3, where E = G'(1). Newton's identity gives
Σ u_j^2 = E^2 − 2(q_2 + 3q_3) = −D_o. I checked this exact rational equality at all five named points.

## 2. Named points

p* = pool_s0600 point 0, S62 = point 752, S65 = point 1106; the S57 and BLK supports are those in
root_identity_named.py (BLK = p1 ⊗ p2 with p1 on [0,2,4,5,6], p2 = S20). Exact rational solves of the integer
system reproduce the published float values. Max |Δq| = 2.2e−16, max |Δφ| = 2.8e−14 degrees, max |ΔD_o| =
1.7e−16 vs [root_identity_named.json](checks/root_identity_named.json).

| point | \|S\| | q0 | q1 | q2 | q3 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| p* | 87 | 0.705606522590712 | 0.210023880794219 | 0.0742715637079105 | 0.0100980329071586 |
| S62 | 62 | 0.701090949492361 | 0.163008486451899 | 0.0660007518533463 | 0.0698998122023943 |
| S65 | 65 | 0.684669289771408 | 0.181097598834551 | 0.0582016105200194 | 0.0760315008740218 |
| S57 | 57 | 0.766763296289430 | 0.0677851869264406 | 0.109021291608911 | 0.0564302251752182 |
| BLK | 100 | 0.580074687232843 | 0.322296919716182 | 0.0854148649791409 | 0.0122135280718338 |

Pair contribution = −2 Re(u_c^2) to D_o; tmod = |t_c| the complex-root modulus.

| point | real root | complex pair | φ (deg) | ρ | pair | tmod | D_o | \|D_o+Σu²\| | C1 | R = C1+D_o |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| p* | −5.84226190182 | −0.756395374800 ± 3.37464674709i | 62.50446893 | 0.262856208 | 0.0792783331 | 3.458377456 | 0.0579183644 | 1.04e−16 | 0.395917720 | 0.453836084 |
| S62 | −2.10307279535 | 0.579426746918 ± 2.10557552551i | 78.70424571 | 0.465729756 | 0.400521060 | 2.183846068 | 0.296668771 | 3.33e−16 | −0.00204903981 | 0.294619732 |
| S65 | −1.93661799230 | 0.585562306611 ± 2.07533459292i | 78.70677199 | 0.472520342 | 0.412300951 | 2.156361957 | 0.296341783 | 7.22e−16 | 0.0199338770 | 0.316275660 |
| S57 | −3.02217761513 | 0.545105672905 ± 2.04912015352i | 77.48360181 | 0.476416193 | 0.411303806 | 2.120385248 | 0.349491135 | 3.89e−16 | 0.0696807863 | 0.419171921 |
| BLK | −3.34861111111 | −1.82242628461 ± 3.29576816544i | 49.42394819 | 0.230460157 | 0.0163384787 | 3.766075592 | −0.0365424237 | 1.46e−16 | 0.471444725 | 0.434902301 |

The C1 column is my independent formula C1 = 2V_h + E − Σ_{ij} Q_ij R_ij^2 (R_ij = A_ij − h_i − h_j + E);
it agrees with the stored/exact C1 to rounding (max |ΔC1| = 5.4e−15 at 0.6 and 6.9e−14 at 0.615 over the
pools). Exact rational m values also reproduce: p* = 2218112/77998197, BLK = 4436224/154985611 = T; S57
m = 54033586971796938176/1891912859867727656781.

**S62 vs S65.** S62 is the only C1 ≤ 0 point at s = 0.6; S65 is positive, and both have their complex pair
inside the wedge. Their values:

| | S62 | S65 |
| :--- | ---: | ---: |
| φ (deg) | 78.704245711 | 78.706771991 |
| ρ | 0.465729756 | 0.472520342 |
| pair | 0.400521060 | 0.412300951 |
| q3 | 0.0698998122 | 0.0760315009 |
| D_o | 0.296668771 | 0.296341783 |
| C1 | −0.0020490398 | +0.0199338770 |

S65 is positive yet has the **larger** angle (by 0.0025263°), the larger ρ, pair and q3, and the smaller D_o.
Hence no angle threshold separating C1 signs can exist (positive values occur on both sides of the negative
value), and the angle/ρ/pair/q3 order at 0.6 is actively reversed.

## 3. Pool replication

For every point I solved W_SS z = 1 (p = z/Σz, m = 1/Σz), formed Q_ij = p_i p_j W_ij/m and
q_a = Σ_{a(i,j)=a} Q_ij, then computed D_o, roots, u, angles and C1 from the definitions. All p > 0.
Max |m − m_stored| = 2.1e−17; max |C1 − C1_stored| = 5.4e−15 (0.6) and 6.9e−14 (0.615); no C1 sign changes.

| quantity | s = 0.6 | s = 0.615 |
| :--- | ---: | ---: |
| N | 3301 | 3248 |
| file header n_below_T (m ≤ T) | 138 | 143 |
| strict m < T / at-line | 138 / 3 at T+≈1e−17 | 143 (incl. 3 at T within float noise) |
| C1 ≤ 0 | 1 | 3 |
| in wedge 45° < φ < 135° | 3118 (94.456%) | 3085 (94.982%) |
| below/at-line in wedge | 138/138 (+ the 3 at-line) | 143/143 |
| outside wedge | 183 | 163 |
| C1 ≤ 0 outside wedge | 0 | 0 |
| min C1 outside wedge | 0.399624596 | 0.413037912 |
| all-real-root points | 0 | 0 |
| max \|D_o + Σu_j²\| | 8.05e−16 (index 2603) | 6.94e−16 (index 3034) |
| q3 range | 0.0100980–0.0760315 | 0.0089241–0.0774987 |
| min_j \|1 − t_j\| | 2.11631 | 2.11048 |
| min R = C1 + D_o | 0.294619732 | 0.264839545 |

The pooled totals are N = 6549, header below-T 281 (plus the 3 at-line copies at 0.6 = 284),
in wedge 6203/6549 = 94.717%, outside wedge 346, C1 ≤ 0 = 4. The authors' reported max identity residuals
are 9.71e−16 and 7.49e−16; my recomputation gives 8.05e−16 and 6.94e−16, differing only by float root
rounding. At s = 0.6, points 138–140 are the three BLK coordinate permutations at m = T + (1.0–1.4)e−17;
the header count excludes them, but they are all in the wedge (φ = 49.423948°, C1 = 0.4714447). If below-T
includes rounding, at 0.6 there are 141 such points and they are all in the wedge. No reading puts a
below-T point outside the wedge.

**The four C1 ≤ 0 points** (all above T; all in the wedge):

| s | idx | C1 | m | m − T | φ | ρ | pair | q3 | D_o | tmod |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.600 | 752 | −0.002049040 | 0.0287362156 | +1.12758e−4 | 78.7042457 | 0.465729756 | 0.400521060 | 0.0698998122 | 0.296668771 | 2.18384607 |
| 0.615 | 425 | −0.041476705 | 0.0290877486 | +9.77653e−5 | 80.1228796 | 0.467149560 | 0.410772340 | 0.0704923444 | 0.306430106 | 2.20180729 |
| 0.615 | 630 | −0.038148000 | 0.0291197661 | +1.29783e−4 | 80.1887973 | 0.472550580 | 0.420671872 | 0.0766047881 | 0.302987545 | 2.18105417 |
| 0.615 | 799 | −0.014072224 | 0.0291341810 | +1.44198e−4 | 80.0259830 | 0.473826349 | 0.422082544 | 0.0774987471 | 0.302927472 | 2.17325574 |

**Ranges by C1 sign.**

At s = 0.6 (negative singleton = index 752; 3300 positives):

| statistic | C1 ≤ 0 | C1 > 0 | disjoint? |
| :--- | ---: | ---: | :--- |
| φ | 78.7042457 | [24.5001847, 78.7067720] | no (only S65 above; 3299 below) |
| ρ | 0.465729756 | [0.230460157, 0.472520342] | no (S65) |
| pair | 0.400521060 | [−0.113965195, 0.412300951] | no (S65) |
| tmod | 2.18384607 | [1.90886352, 3.77813047] | no |
| q3 | 0.0698998122 | [0.0100980329, 0.0760315009] | no (S65) |
| D_o | 0.296668771 | [−0.137293486, 0.296341783] | **yes** (gap 3.27e−4) |

At s = 0.615 (negative range over indices 425, 630, 799; 3245 positives):

| statistic | C1 ≤ 0 | C1 > 0 | disjoint? |
| :--- | ---: | ---: | :--- |
| φ | [80.0259830, 80.1887973] | [26.8130981, 81.3690691] | no (index 53 at 81.369° is above; 3244 below; 0 inside) |
| ρ | [0.467149560, 0.473826349] | [0.213608662, 0.451718768] | yes |
| pair | [0.410772340, 0.422082544] | [−0.104221467, 0.351480605] | yes |
| tmod | [2.17325574, 2.20180729] | [1.91735051, 4.11819141] | no |
| q3 | [0.0704923444, 0.0774987471] | [0.0089240595, 0.0626337502] | yes |
| D_o | [0.302927472, 0.306430106] | [−0.127014212, 0.272870112] | yes |

Pooled over both s: only D_o is disjoint (negative values above positive values; combined negative minimum
0.296668771 > combined positive maximum 0.296341783). So:

- **φ** is not disjoint in either pool: the positive φ range strictly contains the negative range in both
  (positive values on both sides of the negatives); there is no monotone angle threshold. At 0.6 the positive
  maximum is S65 (78.706772° vs negative 78.704246°); at 0.615 it is index 53 (81.369069°, a below-T point,
  vs negatives 80.026–80.189°).
- **ρ, pair, q3** are disjoint in the 0.615 pool alone, but at 0.6 fail **only** because of S65 (index 1106):
  for each of the three S65 is the unique positive above the negative maximum. They are not global separators.
- **tmod** is never disjoint.
- **D_o** is disjoint in both pools, and pooled. A literal claim that no single root statistic has disjoint
  ranges across C1 signs is therefore false unless D_o is explicitly excluded. D_o is the target dispersion
  itself (D_o = −Σu²), so this is not a new independent separator.

We also checked the wedge implication numerically on the pools: all outside-wedge points have φ < 45°
(none above 135°), all have C1 > 0 and D_o < 0; all C1 ≤ 0 points are inside the wedge. In both pools the
discriminant is negative at every point, so the real-root criterion covers zero pool points.

## 4. The wedge theorem

**Statement and proof.** Let t_j be the roots of G (with multiplicity), u_j = 1/(1 − t_j), and
φ_j = |arg u_j| = |arg(1 − t_j)|. For a nonreal conjugate pair u, conj(u) with u = ρ e^{iφ},

    −(u^2 + conj(u)^2) = −2ρ^2 cos(2φ),

and for a real root u_j^2 ≥ 0. Hence if every nonreal pair has φ_j outside the open wedge (π/4, 3π/4),
then cos(2φ_j) ≥ 0, so Re(u_j^2) ≥ 0 for all j and

    D_o = −Σ_j Re(u_j^2) ≤ 0.

Since C1 = R − D_o (the prior theory-1 identity), this gives C1 ≥ R.

**Missing hypothesis.** To conclude C1 ≥ 0 (or > 0), one needs **R ≥ 0** (or R > 0 for strictness).
The wedge condition alone gives only D_o ≤ 0 and C1 ≥ R; it does not by itself lower-bound R. In the present
setting R ≥ 0 is available from the prior proved theory-1: R = 2⟨u,(2I−K)u⟩_p ≥ 2V_h ≥ 0 (see the blackboard
[README.md](../../2026-12-18_spc-proof-blackboard/README.md) notation and theory-1). Numerically the minimum
R is 0.294620 at 0.6 and 0.264840 at 0.615, so R > 0 everywhere in the pools. If the README states the
wedge lemma without citing this, it should carry "assuming R ≥ 0" explicitly. Boundary angles φ = π/4 or
3π/4 are allowed (cos 2φ = 0); strict C1 > 0 needs R > 0 or some strict term.

**Does it extend the real-root criterion?** Yes, strictly. If all roots are real then all u_j are real and
u_j^2 ≥ 0, so the real-root case is the special case with no nonreal pairs. The wedge condition additionally
allows nonreal conjugate pairs whose u-arguments lie in [0, π/4] ∪ [3π/4, π], where Re(u_j^2) ≥ 0. Example:
q = (0.1, 0.01, 0.01, 0.88) has nonreal roots 0.234468 ± 0.426168i (plus real −0.480301), φ = 29.10°,
D_o = −1.8289 < 0, so C1 ≥ R ≥ 0 despite the roots not being real. This is a genuine (non-vacuous)
sufficient condition. It is not necessary: p* (φ = 62.5°) and BLK (49.4°) are inside the wedge with C1 > 0,
and S62 is inside the wedge with C1 < 0. **Exactly what it adds:** it certifies points whose complex pair
has Re(u^2) ≥ 0, i.e. only outside-wedge pairs; it says nothing about inside-wedge pairs, where the pair
contributes positively to D_o and can beat R (as at S62).

**Relevance to the pools.** In these pools it covers only the 346 outside-wedge points (183 + 163), 5.283%
of 6549, all positive and none below T. Every below-T/at-line point, and all four C1 ≤ 0 points, are inside
the wedge. So the wedge theorem is a valid general sufficient condition but has **zero coverage of the
below-line pool** and does not separate the signs there.

## 5. Errors, overclaims, and recommended phrasing

No arithmetic error was found in [root_identity_named.json](checks/root_identity_named.json) or
[pool_root_summary.json](checks/pool_root_summary.json); all quoted named-point numbers and counts reproduce.
The points below need qualification:

1. **"No simple single root statistic has disjoint ranges across C1 signs".** False as stated because D_o is
   listed among the candidates and its ranges are disjoint at both s and pooled (negative side higher; gap
   3.27e−4 at 0.6, 0.0301 at 0.615). Qualify as: "no monotone angle threshold; among φ, ρ, pair, tmod, q3 no
   statistic is disjoint in both pools; ρ, pair and q3 are disjoint only at 0.615 alone and fail at 0.6 due
   to S65; D_o is the only listed statistic with disjoint ranges." Do not present D_o as a new geometric
   separator; it is the dispersion itself.
2. **Wedge theorem** is a **proved sufficient condition**, but only conditional on R ≥ 0 (already supplied by
   theory-1 here), and it is vacuous on all below-T points in both pools. Do not claim it extends the
   below-line proof or is a C1 separator for these points.
3. **"all below-T points lie in wedge"** is correct (strict counts 138/138 and 143/143), but note the header
   count at 0.6 excludes three BLK copies with m = T + ~1e−17 (all in the wedge); with tolerance there are
   141 at 0.6 and 143 at 0.615 below/at the line, all in the wedge.
4. A minor float detail: root_identity_named.py hardcodes S57's C1 as 0.06968078633092334 while the theory
   JSON float_stats says 0.06968078633092362 (difference 2.8e−16, immaterial; both round the same exact
   value). The published JSON's max residual (9.71e−16 / 7.49e−16) and mine (8.05e−16 / 6.94e−16) differ only
   by root-arithmetic rounding; the identity should be labelled proved by the algebra, not numerical.

**Recommended status/words for README.** The root identity should be **proved (written proof, elementary,
independent review)**, with hypotheses "G(1) = 1, degree d roots counted with multiplicity; if q3 = 0 use
d ≤ 2 roots". The wedge lemma should be **proved (written proof) conditional on R ≥ 0**, with R ≥ 0 cited
from theory-1; it is a strict extension of the real-root sufficient condition but covers only 346/6549 pool
points and no below-T point. The pool counts, range overlaps, and named-point numbers are **numerical**
(float64 from recorded supports; exact rational checks at the five named points). For the separator question
use: "No monotone φ threshold; ρ, pair, q3 separate only in the 0.615 pool and are blocked at 0.6 by S65;
tmod never; **D_o does have disjoint ranges** (negative side higher) in both pools, so it is the only listed
statistic that does, and it is not a new structural separator." If the intended claim was simply "no angle
threshold", that phrasing is safe; an unrestricted "no single root statistic separates" is not.

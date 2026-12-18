# Conflict-count root identity: exact proof, wedge lemma, and pool separator test

| Field | Value |
| :--- | :--- |
| Status | closed (2026-12-18) |
| Started | 2026-12-18 |
| Question | Does the conflict-count root identity D_o = -sum_j (1-t_j)^-2 give a usable sign or geometry separator for C1 on the blackboard pools? |
| Builds on | `../2026-12-18_lens-x-blackboard/README.md` (top unverified item); `../2026-12-18_spc-proof-blackboard/` (exact named points, pools, theory-1 R identity); `../2026-12-18_m3-low-branch-search/checks/c1_exact_check.py`; W6_C1/W6_B3 |
| Assumption it breaks | None of the closed families. It tests the new complex-root lens proposal: that a complex root pair position can organise the sign of C1. The test finds a valid general wedge criterion but no separator inside the below-product region. |

## Result in one screen

The identity is **true** and elementary: for G_p(t)=E_q[t^a] = p^T(I+t sA)^{⊗3}p/m and u_j=1/(1-t_j),

    D_o = Var_q(a) - E = -sum_j u_j^2,     C1 = R + sum_j u_j^2.

It is exact at the named exact points p*, S62, S65, S57, BLK (and L). All four C1<=0 points in the two blackboard pools lie in the complex-root wedge 45°<|arg(1−t)|<135°. But the wedge contains 94.7% of the pools, all 281 below-T points and all their below/at-line copies, so it does **not** separate the signs there.

The only positive corollary is a sufficient **wedge lemma**: if every nonreal root pair lies outside the wedge, then D_o<=0, hence C1>=R>=0 (R>=0 is the prior theory-1 identity). This strictly extends the blackboard's real-root criterion to nonreal-root pairs, but covers only 346/6549 pool points, all C1>0, and **no below-T point**. No corridor movement.

## The identity and its proof

At n=3, s=3/5, let p be a KKT point with support S, m=p^T W p and

    q(x,y)=p_x p_y W_xy/m,   a=a(x,y)=#{i: x_i~y_i},   W_xy=s^{a(x,y)} (0 if |d|∉{0,1}).

Then G_p(t)=p^T(I+t sA)^{⊗3}p/m = E_q[t^a] is a probability generating function, G_p(1)=1. Its ordinary derivatives at 1 are E_q[a]=E and E_q[a(a−1)]. Therefore

    G_p''(1) − G_p'(1)^2 = E_q[a^2] − E − E^2 = Var_q(a) − E = D_o.

Factor G_p(t)=∏_{j=1}^d (t−t_j)/(1−t_j) (G(1)=1; roots counted with multiplicity). Taking log derivatives gives

    G'/G = Σ_j 1/(t−t_j),    (G'/G)' = −Σ_j 1/(t−t_j)^2.

At t=1: G'(1)=Σ_j u_j and G''(1)−G'(1)^2 = −Σ_j u_j^2, where u_j=1/(1−t_j). This proves

    D_o = −Σ_j u_j^2,     C1 = R − D_o = R + Σ_j u_j^2.

Since G(1)=1≠0, no root equals 1. If q3=0 use d=deg G (a missing root at infinity has u=0); in both pools q3>0 and the discriminant is <0 at every point, so d=3 and there is one real root plus one conjugate pair. The proof also works with multiplicities. [PROVED; the verifier re-derived it independently and checked the Newton-identity cross-check Σu_j²=E²−2(q2+3q3)=−D_o.]

## Wedge lemma

Write u_j=ρ_j e^{iφ_j}, φ_j=|arg u_j|=|arg(1−t_j)|. A real root contributes u_j²≥0. A complex pair contributes 2ρ² cos(2φ), so its contribution to D_o is −2ρ² cos(2φ). Hence if every nonreal pair has φ outside the open wedge (π/4,3π/4), then Re(u_j²)>=0 for each j, so D_o<=0 and

    C1 = R − D_o >= R.

**Conditional use.** The conclusion C1>=0 uses R>=0, which is supplied by the prior identity R=2⟨u,(2I−K)u⟩_p >= 2V_h >= 0 (blackboard theory-1). Boundary angles π/4,3π/4 give zero pair contribution and are allowed; strict special cases need R>0. For C1<0 one must have a nonreal pair in the open wedge and enough negative real part to beat R. [PROVED (written) conditional on the cited R>=0 identity.]

It strictly extends the real-root sufficient condition: an outside-wedge nonreal pair can still have C1>=0. Example from the verifier: q=(0.1,0.01,0.01,0.88) has nonreal roots 0.234468±0.426168i, φ=29.10°, D_o=−1.8289<0. It is not necessary: p* has φ=62.5° and C1=+0.3959; BLK has φ=49.4°; S62 has φ=78.7° and C1<0. It covers only 346/6549 (5.28%) of the pool points, all C1>0 and none below T.

## Named point check (n=3, s=3/5)

All q coefficients are exact (rational KKT solves); root coordinates/angles are float64 evaluations. The last residual is |D_o+Σu²| (float root arithmetic).

| point | support | complex pair | φ (deg) | ρ | D_o | R | C1 | residual |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| p* | 87 | −0.756395375 ± 3.374646747i | 62.504469 | 0.262856 | 0.057918364 | 0.453836084 | 0.395917720 | 5.6e−17 |
| S62 | 62 | 0.579426747 ± 2.105575526i | 78.704246 | 0.465730 | 0.296668771 | 0.294619732 | −0.002049040 | 5.6e−17 |
| S65 | 65 | 0.585562307 ± 2.075334593i | 78.706772 | 0.472520 | 0.296341783 | 0.316275660 | +0.019933877 | 5.6e−17 |
| S57 | 57 | 0.545105673 ± 2.049120154i | 77.483602 | 0.476416 | 0.349491135 | 0.419171921 | +0.069680786 | 5.6e−17 |
| BLK | 100 | −1.822426285 ± 3.295768165i | 49.423948 | 0.230460 | −0.036542424 | 0.434902301 | +0.471444724 | 2.2e−16 |
| L | 49 | 0.661417105 ± 1.145608031i | 73.535027 | 0.837104 | 0.990980306 | 0 | −0.990980306 | 6.7e−16 |

L is the uniform plane z=2x+3y mod 7; R=0 (h constant), so C1=−D_o. It is another C1<0 point inside the wedge. For the three exact points from `exact_marginals.json` (S62, p*, BLK) and S57, the verifier's exact rational solve reproduces q to 2.2e−16 and D_o to 1.7e−16. Root data and residuals: `checks/root_identity_named.json`; re-run `checks/root_identity_named.py`.

## Pool separator test (numerical, float64)

Both pools were reconstructed from their recorded supports (solve W_SS z=1, normalize). Max |m−stored| = 2.1e−17 and max |C1−stored| = 6.9e−14 over 6,549 points; no sign changes. Across both pools the maximum root-identity residual is 9.71e−16 (author run) / 8.05e−16 (verifier run).

| quantity | s=0.600 | s=0.615 |
| :--- | ---: | ---: |
| N | 3301 | 3248 |
| header n_below_T | 138 | 143 |
| C1<=0 | 1 | 3 |
| in wedge 45°<φ<135° | 3118 (94.46%) | 3085 (94.98%) |
| C1<=0 in wedge | 1/1 | 3/3 |
| outside wedge | 183 | 163 |
| C1>0 outside wedge | 183/183 | 163/163 |
| all-real-root points | 0 | 0 |

At s=0.600 (S62 is the only C1<0 point):

* φ: negative 78.704246°, positives [24.500185°, 78.706772°]. The maximum positive is S65, which has φ slightly **larger** than S62. So no monotone angle threshold can separate.
* ρ: negative 0.465730, positives [0.230460,0.472520]; S65 again above. pair contribution: negative 0.400521, positives up to 0.412301; q3: negative 0.069900, positives up to 0.076032; tmod is never disjoint.
* These S65 values all move in the wrong direction: positive at larger φ,ρ,pair,q3 and smaller D_o than S62.

At s=0.615 (3 C1<0 points): ρ, pair and q3 ranges are disjoint from the positives in this pool alone, but this is blocked at 0.600 by S65. φ is not disjoint (positive index 53 has 81.369°, above the negative maximum 80.189°); tmod never. So there is **no robust single root-statistic separator** among φ,ρ,pair,q3,tmod.

D_o itself has disjoint ranges in both pools (negative points higher; at 0.600 negative 0.296668771 > positive max 0.296341783, gap 3.27e−4). That is not new information: D_o is the target dispersion and C1=R−D_o; it is not an independent geometric separator. (This correction came from the verifier; the ranges for φ, not D_o, are the geometry result.)

Wedge coverage is uninformative for the actual target: at 0.600 all 138 strictly-below-T points and the three BLK at-line perturbations lie in the wedge; at 0.615 all 143 below-T points do too. No reading puts a below-T point outside.

## What it means

* The conflict-count polynomial has a clean exact spectral expression: C1=R+Σu_j². This is a proof device, not a new inequality.
* Its one new sufficient criterion (outside-wedge roots ⇒ C1>=R>=0) is valid and strictly generalises the blackboard's real-root criterion, but the real-root set is empty in both pools (discriminant <0 everywhere), while the wedge contains 94.7% including every below-T point. It gives no below-line consequence and no sign separation inside the region SPC cares about.
* No monotone complex-angle separator exists. The only contrary-looking single-statistic separation is D_o itself, which is tautological.
* Therefore this closes top handoff item 1 as a proved identity and a negative separator result. **No corridor movement.** The next priority remains the window-aware search for below-line C1<=0 minimisers in (u₁,0.6] or a certified Argmin m₃(3/5).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| G_p(t)=E_q[t^a], G(1)=1, D_o=G''(1)−G'(1)^2=−Σ_j(1−t_j)^−2; equivalently C1=R+Σu_j² | proved (written proof, independently reviewed) | algebra in README; `checks/root_identity_named.py` | verifier re-derived; exact Newton cross-check | identity holds for arbitrary q from any KKT point; no C5-specific claim |
| Wedge lemma: outside-wedge nonreal roots imply D_o<=0 and C1>=R (≥0 because R≥0) | proved (written proof, conditional on prior R≥0) | proof in README; cited theory-1 | verifier accepted with explicit R hypothesis | pool: all 346 outside-wedge points C1>0; 0 below-T |
| Named points reproduce q, roots, φ, D_o, R, C1; residual ≤7.2e−16 | exact rational for q/D_o; numerical roots | `checks/root_identity_named.json`, `verify.md` | verifier exact solve from supports | p*, S62, S65, S57, BLK, L |
| Pools: C1≤0 count 1 (s=.6) and 3 (s=.615); all in wedge; wedge 3118/3301 and 3085/3248; all below-T in wedge | numerical | `checks/pool_root_separator.py`, `pool_root_summary.json` | verifier replicated | no below-T point outside wedge |
| No monotone φ threshold; among φ,ρ,pair,tmod,q3 none is disjoint in both pools; ρ/pair/q3 disjoint only at .615; D_o is disjoint (tautological) | numerical | same; S65 explicit counterexample | verifier confirmed | S65 has larger φ,ρ,pair,q3 and C1>0 vs S62 |
| Wedge criterion strictly extends real-root criterion; real-root points 0 in both pools | numerical + theorem | example q=(.1,.01,.01,.88) in verify.md; pool discriminants<0 everywhere | verifier | no below-line coverage |

Status vocabulary follows `CONTRIBUTING.md`. All computation is CPU only and no `__pycache__`/binaries were committed. The identity is proved; separator conclusions are numerical finite-pool statements and do not claim all-n impossibility.

## Reproduce

```
cd research/08_open_exploration/2026-12-18_root-identity/checks
PYTHONDONTWRITEBYTECODE=1 python3 -B root_identity_named.py
PYTHONDONTWRITEBYTECODE=1 python3 -B pool_root_separator.py
```

Dependencies: numpy; finite-pool scripts finish in about 1 s each. `verify.md` is the independent audit (task-7).

## Closing summary

The root identity and wedge lemma are correct. They do not give a usable sign separator on the blackboard pools: the complex-pair wedge contains every C1<0 point but also 94.7% of all points and all below-T points, and no monotone φ threshold exists (S65 and the 81.37° point at .615 interleave). The only single-statistic range separation is D_o, which is tautological. No corridor movement. Next: continue the below-line C1<=0 hunt (SPC) and the Argmin certification, not more root-angle classification.

# OPERATION C₇ CRASH — Phase 4 · seat `m1-lc-round2` (task-63): all-n LC / P1, round 2

**Seat:** m1-lc · 2026-12-16 · anchor origin/main `8600bba` · wick, CPU only, no commits.  
**Read:** PHASE4_BRIEF; PHASE3_SYNTHESIS; phase3/m1-sp5 README; phase3/m1-lc README; phase3/m1-global-cert README.  
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.  
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. Scripts in `/tmp/m1lc/p4_*.py` on wick (ephemeral); only this README written.

## 0. One screen

1. **T-LC-5 executed at n=5.** Besides the product point (Φ₅=5.178, 2.930 at u₁/.60), the two non-product **n=5 plateau stationary points** left by m1-sp5 at .60 (supports 1438, 1168; on-support residual ≤2e−15, full-state dual slack −7.1e−7 / −2.4e−6 ⇒ near-KKT, not exact KKT) also satisfy **Φ₅=2.715 and 3.623; Θ₅=.391 and .173** (both >0; CS margins 7.1× and 2.4×). No n=5 point with Φ₅<0 or Θ₅<0 exists in our data.
2. **n=7 search (new):** sparse matvec FISTA (np.roll form, 823543 states) from product, 10%-perturbed product, and 2 random Dirichlet starts, s∈{u₁,.60}: no value below the product m₇; at .60 random starts reach only plateaux +1.8e−5..+2.2e−5 above. n=6: no new evidence (Phase 3: 4 starts×3 s, none below). **No LC/P1 counterexample at n=5,6,7.**
3. **The simplest sufficient condition is false; Θ survives.** `E[Var(a|X)]≤E_q[a]` (which would imply Θ≥0 for free) holds at all n=2 KKT points and n=3 u₁ KKT points, but **fails at the n=5 sparse500 near-KKT plateau point** (E−cond=−.132). Θ₅=varh+E−cond is still .173 there. So Θ_n (or the CS form) is the correct reduced target — [Refuted] as a KKT-universal inequality.
4. **The '3 support components' are not a structure.** At u₁ the n=2 support has **2** components (13,8); at .58 the 20-point support has 3 (6,6,8) because dropping state 48=(6,6) splits the 13-component. eigenvalue-1 multiplicity = #components (2 at u₁, 3 at .58). Component-mean variance alone would suffice at n=2 (2Var(ū)/VE=2.87–4.06) but not at n=5 sparse500 (.06) or dir1 (connected). No proof route here.
5. **Still no proof** of Φ_n≥0/Θ_n≥0 for all KKT/local minimisers, or of P1. No corridor move.

## 1. T-LC-5: exact-Φ / Θ evaluation at n=5 (product KKT + 2 near-KKT plateau points)

Recall (Phase 3): with p a KKT point (support S; K_xy=p_yW_xy/m reversible stochastic; u=h−μ, h=E_q[a|X], a=d_H),
   `Ψ_n:=Var_q(a)−E_q(a)−2⟨u,K^{-1}u⟩_p = s²(log m_n)″`,  **Φ_n:=−Ψ_n≥0 ⇔ LC**,  **Θ_n:=2Var_p(h)−(Var−E) ≥ 0 ⇒ Φ_n≥0** (since K|_T∈(0,1] ⇒ ⟨u,K^{-1}u⟩≥Var_p(h)).
Φ also needs K invertible on T; checked below (min eigenvalue >0).

The two plateau points are `sp5_locmin_{dir1,sparse500}.npy` from phase3/m1-sp5. We rebuilt W^{⊗5}|_S densely from the support; on-support residual ≤2e−15, but full-state dual slack min is −7.1e−7 (dir1, 1 state) and −2.4e−6 (sparse500, 4 states) — they are near-KKT plateau points (as sp5 reported), not exact KKT. K's spectrum on the support has minimum eigenvalue 1.25e−5 (dir1) and 9.09e−5 (sparse500), all ≤1 (so K is invertible on T and Φ is defined).

| point | s | m₅ | E | VE=Var−E | Var_p(h) | ⟨u,Ku⟩ | ⟨u,K^{-1}u⟩ | Φ₅=2⟨u,K^{-1}u⟩−VE | Θ₅ | CS=2Var(h)²/(⟨u,Ku⟩·VE) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| product p₅ | u₁ | .0024879171 | 1.01025 | −.02237 | .24484 | .13415 | 2.57785 | 5.17807 | .51204 | VE<0 (trivial) |
| product p₅ | .60 | .0026693398 | .82958 | −.02020 | .24387 | .17127 | 1.45508 | 2.93036 | .50794 | VE<0 (trivial) |
| plateau dir1 | .60 | .0027158973 | 1.02051 | .13140 | .26108 | .14628 | 1.42326 | **2.71512** | **.39076** | 7.09 |
| plateau sparse500 | .60 | .0027192832 | .97540 | .43657 | .30458 | .17662 | 2.02963 | **3.62268** | **.17259** | 2.41 |

Product rows: block additivity (Φ₅=Φ₁+2Φ₂, Θ₅=Θ₁+2Θ₂) from the corrected Phase-3 n=1,2 values; at u₁ Φ₁=−.26735, Φ₂=−2.45536; at .60 Φ₁=−.30504, Φ₂=−1.31266. Plateau rows: direct dense computation.  
Both non-product plateau points have m₅ above the product (m₅−m_prod = 4.66e−5 and 4.99e−5), i.e. they are **not** minimisers — yet Φ₅,Θ₅>0 still.  
Thus the n=5 product KKT point and the two near-KKT plateau points all satisfy the reduced inequality; T-LC-5 finds no counterexample. (These two plateau points are the only non-product stationary candidates available to us at n=5.)

## 2. n=7 (and n=6) counterexample search

`applyW` was rewritten in sparse form (`q+s·(roll+roll)` per axis) — 7⁷=823543 states, ~0.03 s/matvec — and FISTA (120–150 iters, step 1/(2(1+2s)⁷)) run at s∈{u₁,.60}:

| start | u₁ best−m₇ | .60 best−m₇ |
|---|---:|---:|
| product p₇=p₁⊗p₂³ (m₇=.000226032172 / .000248934805) | 0 | 0 |
| p₇·(1+0.1·N(0,1)) (renormalised) | +4.39e−11 | +5.53e−9 |
| Dirichlet(.5) | +7.78e−11 | +2.19e−5 |
| Dirichlet(1) | +3.74e−11 | +1.79e−5 |

At u₁ the random starts reach the minimiser face (m₇=θ^{−7}); at .60 they land on strict plateaux above p₇. No value below product. n=6: Phase 3's 4-start×3-s search already found none; no new n=6 runs. **No counterexample; P1 retained [Numerical].**
At the product point VE₇=VE₁+3VE₂=−.00615 (u₁) and −.00386 (.60) **<0**, so LC is trivial there; for n=5 the product VE=−.02237<0, while the plateau points have VE>0 and still Φ₅>0.

## 3. Proof attempts (all negative this round)

- **[Refuted] `E[Var(a|X)] ≤ E_q[a]`** would give Θ_n=Var_p(h)+E−E[Var(a|X)]≥0 with no response bound. Verified for all n=2 KKT points (40/34/38 at u₁/.58/.60; min E−cond=.285/.078/.037) and 20 n=3-u₁ KKT points (min .494), but **fails at n=5 sparse500**: E=.97540, E[Var]=1.10739 ⇒ E−cond=−.1320. (dir1: +.1297; product .60: +.0773). So no free version of Θ.
- **Component-mean variance not enough.** At n=2, 2Var_p(ū) (ū = component means, Kū=ū) is 2.87–4.06×VE, which would prove Φ₂; at n=5 sparse500 it is .06×VE and dir1 is connected (single component). Dead as an all-n route.
- **'3 components' is a drop artefact** (see §0.4): u₁ support→2 comps (13,8); dropping 48=(6,6) splits the 13 into 6+6. eigenvalue 1 multiplicity = #components; the λ=1 eigenspace carries 24–35% of Var_p(h) at n=2 (consistent with the missing spectral gap). No three-fold block structure to exploit.
- **Spectral gap:** n=2 support at .58 has 3 comps; the largest eigenvalue <1 is .9898 ⇒ contraction bound cannot be improved by a gap. At the n=5 plateau points K has min eig 1.25e−5/9.09e−5>0 (so K invertible on T, Φ well-defined); no usable gap either.
- **CS criterion** `2Var_p(h)² ≥ VE·⟨u,Ku⟩` (⇒ Φ≥0, via ⟨u,K^{-1}u⟩≥Var(h)²/⟨u,Ku⟩) holds with margin 22–38× at n=2 and 7.09× / 2.41× at the n=5 plateau points; it is the most robust single inequality found, but no proof.
- **'W_S blocks' only on the product branch** (tensor of PD blocks); the two n=5 plateau supports are not product sets, so the block structure cannot be used for a general proof.
- No proof of Θ_n≥0, Φ_n≥0, or P1 was obtained. The exact reduced inequality is unchanged from Phase 3: `Φ_n(s)=2⟨u,(K|_T)^{-1}u⟩_p−(Var_q(a)−E_q(a))≥0 ⇔ LC`; sufficient targets: Θ_n≥0, or the CS inequality.

## 4. Updated first falsifiable tests

- **T-LC-5** (unchanged, now computed): evaluate Φ₅, Θ₅, CS on any n=5 point. We have 3 (product KKT + 2 near-KKT plateaux): all Φ₅ in [2.715,5.178], Θ₅ in [.173,.512], CS ≥2.41. Any n=5 KKT point with Φ₅<0 (or Θ₅<0) would reject LC (or the sufficient route).
- **T-LC-7**: same at n=7; product has VE<0 (trivial), random starts do not improve. Any n=7 KKT point with Φ₇<0 is the counterexample.
- **T-Θ-CS**: find any n=5/n=6 KKT point with 2Var_p(h)²<VE·⟨u,Ku⟩ (would refute only the CS route). None in our set (min 2.41).

## 5. Honest negatives / open / repro

- No proof of LC for all n, no proof of P1. All Φ,Θ,CS checks are on the n=5 product KKT point plus 2 near-KKT plateaux; no global optimality claim. P1 at n=5,6,7 remains [Numerical].
- The n=5 plateau points are near-KKT (on-support ≤2e−15; min dual slack −7e−7/−2.4e−6), m₅ above the product — they only test the inequality at non-minimiser stationary candidates; they are not P1 counterexamples.
- The n=7 search is FISTA only (no global certificate); random starts at .60 converge to plateaux, not to product — product basin is narrow, same as n=5.
- Scripts: `/tmp/m1lc/p4_probe1.py` (E[Var]≤E tests), `p4_probe3.py` (Φ₅,Θ₅ plateaux), `p4_probe5.py` (n=3 KKT), `p4_probe6.py`,`p4_probe7.py` (n=7 FISTA), `p4_probe8.py` (CS), `p4_probe9.py` (component means).

**Bottom line for the lead:** T-LC-5 is now actually evaluated at n=5 (incl. two non-product near-KKT plateau points): Φ₅>0, Θ₅>0 everywhere; no counterexample at n=5,6,7; the 'free' sufficient inequality E[Var]≤E and the component-mean route are refuted, and the '3 components' is a drop artefact. The clean all-n target remains Θ_n≥0 or the CS inequality; no proof obtained. No corridor move.

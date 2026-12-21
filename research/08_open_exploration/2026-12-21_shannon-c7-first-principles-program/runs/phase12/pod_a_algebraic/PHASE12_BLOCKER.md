# PHASE12_BLOCKER.md — Pod A Round 12

## A. Gibbs variational dual with local potentials — dead for lower bounds

**Direction (proved, w1/w5):** `D_f(p)=E_p[f]+logZ_f=H(p)+KL(p‖q_f)≥H(p)`,
equality f=−log p. Gibbs is an **upper** bound on entropy. `U_min(f)=
logZ_f+min_{p∈P_n}E_p[f]` upper-bounds min entropy; only `U_min(f)<ln49`
would be a counterexample (p with H≤D<ln49). `U_min≥ln49` does NOT certify
H≥ln49; maximizing over f/inner max only loose upper bounds. The wildcard
direction ("maximize ... compare ln49; if strict below") is misstated; w5
and w1 flag it.

**Numerical outcome (w1, n=3 u1, inner LP HiGHS):** best D found ti1
4.582913354, ti2 4.710718805, ti12 4.622709863, full12 4.573196464 — all
strictly above ln49=3.891820298; no D<ln49. n=2 best D 3.00189–3.47355 >
floor 2.594547. At hyperplane p_H every local class (including full
1+2-body) gives D=ln343=5.837730447, gap ln7; f=0 optimal. Full local
1+2-body tight on p2(.56) and p2⊗p1; TI tight on p1³; no local class tight
on p_H. **Conclusion: finite local-potential Gibbs certificate for H≥ln49 is
impossible in principle from this inequality**; nonlocal/global terms are
required. No counterexample found (no D<ln49). w4: dual
`U(φ)=logZ(φ)−max_{P_n}E_pφ`; non-invariant order-3 hyperplane indicator
`φ_α=α·1_{x0+2x1+3x2=0}` gives U=log(294+49e^α)−α → ln49 from above as
α→∞ (partial n=2 TI1 3.055276/noninv2 3.003438; n=3 TI1 4.582913>ln49).
Even a class whose inf U equals ln49 does not give a lower certificate: U is
still an upper bound; only U<ln49 refutes. A different lower-bound inequality
is needed.

## B. Fourier-width wildcard lemma — REFUTED at n=3

Explicit LP vertex p (support125) has R(p)<1 and H2(q)>ln7 (w3 stored
R=.424600, H2q=2.802518; w5 recompute from saved vector R=.3722, H2q=2.9342;
both violate; w3 notes inconsistently say no counterexample). 120/120 random
LP vertices R<1; hyperplane cosets R=1; uniform R=7. Strong collision
S2≤7^{-2n/3} and Rényi-2 uncertainty still hold on the vector
(H2(p)=4.395>3.8918). Direct entropy/collision floors remain open; the
Fourier-width proof route is dead, no finite quartic certificate possible
because the inequality is false.

## C. n=2 global certification — interval B&B too weak

Exact-rational box bound `p^T M p≥l^TMl+2 min_{0≤d≤u−l,Σd=1−Σl}(Ml)^Td`
(fractional knapsack; M=W_s⊗W_s) valid. 60-node budget per s: certified
global LB=1/16=.0625 all three; gaps to exact candidates
.028663/.029765/.030757; ~3.5 s. w5 reproduced LB=1/16, open boxes 12.
Closing ~1e−4 gap needs shrinking all 49 coordinates → exponential; symmetry
order392 still high-dimensional. **Finite certificate logically possible but
not practical with naive box B&B.** Stronger global bounds/status:
- K1 brackets widths 8.2635e−5(.56), 3.1079e−4(.58), 4.9190e−4(.60); K1
  numeric except exact rational at .60; w5 rigorous all-window LB
  .0908519569864053 far below candidates.
- Missing: αBB/interval-Hessian tighter bounds, exact rational K1/SOS
  certificate + K2/higher copositive level, or exhaustive support-orbit
  exclusion (2^49 supports, order392 symmetry, orbit98).
- Exact candidates (strict local minima, dual feasible): .56
  13190812676266797/144694809804295625=.0911629981345412; .58
  60526034141811/655999347571844=.092265387710896; .60
  143104/1534511=.09325707016763.

## D. Entropy gap / weak TRMI — still open

No proof of any positive uniform c/β or H≥(17/16)L_n; no counterexample
H≥L_n+c n. Positive linear gap reduces to exponential collision decay
q_x=‖p‖²/m_n≤e^{−c n} (open). CE bound refuted as uniform mechanism
(Phase11). u1 norm floor ‖p‖²≤7^{−2n/3}, all-n/s>u1 proof, n≥2 global
certification open. Corridor unchanged 3.2588407547461085..3.3176672073940954;
no finite-level Θ claim.

## E. Falsifiers / settled facts

- Gibbs D_f is upper bound on H; local potentials not tight on p_H; any claim
  that local Gibbs gives lower floor is invalid.
- Fourier-width R≥1 false at n=3 explicit vector; cannot certify floor.
- Naive box B&B LB=1/16 at 60 nodes; not a global certificate.
- w3 JSON notes/two scalar fields inconsistent with saved vector; w5
  recomputation R=.3722,H2q=2.9342 is authoritative for violation (w3 stored
  R=.4246,H2q=2.8025 also violates).

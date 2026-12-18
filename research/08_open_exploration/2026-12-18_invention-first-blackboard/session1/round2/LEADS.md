# Round 2 — selected leads (chair decision, 2026-12-18)

Chosen **by fertility**, not novelty: each already has an exact identity or proved
construction, a concrete next calculation, and a plausible route to a new structural
statement.  No prior-art checks have happened; nothing here is a route claim.

## Lead U — Umbrella / Bessel defect and nonuniform gain

**Objects:** A8 (umbrella polytope `U(C7)`, profile `U(C)`), B10 (explicit rank-5
representation, `delta(C)`), C1 (cube-packing efficiency).
**Immediate facts from Round 1:** the uniform vector `a*=(1/theta,...,1/theta)` lies in
`U(C7)` (A-I4 proved); `1-delta(C) <= U(C) <= 1`; exact deficit identity
`delta_n^B = 1 - rho_theta^{-n} delta_n^pk`; the nonuniform umbrella premium
`v_U(C)=U(C)-|C|/theta^n in [0,delta(C)]`.
**Owner:** Inventor B. **Sceptic:** Inventor A. **Calculator:** finite U(C) checks.
**Round-2 questions:**
1. Is `U(C)=1` for a maximum n=2 code? Compute/optimize `U(C)` for the explicit
   ten-point n=2 code and for the n=1 triple `{0,2,4}`; compare with `1-delta`.
2. Is the uniform vector an extreme point/maximizer of `L_C` for these codes, or is
   there a genuine nonuniform premium? What are candidate extreme points of `U(C7)`?
3. Any consequence for `delta(C)` / `Theta=theta` if `U(C)<1` vs `U(C)=1` on a maximum
   code? State the theorem schema (no all-n claim unless justified).
4. Make the definitions exact (theta body vs umbrella weights) and find the cleanest
   small computation.

## Lead P — Proximity–Fourier transform and separation density

**Objects:** A2 (proximity polynomial), C2/A7 (spectral measure and defect), A3
(witness load), B collision 2 / C5 (separation density bound).
**Immediate facts:** exact diagonal Fourier identity
`P_S(t) = (1/|S|) sum_k p_S(k) prod_i (7 1_{k_i=0}+(t-1)lambda_{k_i})`; the top
coefficient is `(1+D(S))/|S|`; `W(C)<=2n/3`, hence `P_C'(1)>=n/3` using the
single-coordinate separation bound; for the ten-point n=2 code `P_C(t)=(13+32t+5t^2)/50`.
**Owner:** Inventor C. **Sceptic:** Inventor B. **Calculator:** coefficient checks.
**Round-2 questions:**
1. Write the cleanest exact statement/derivation of the transform; verify all
   coefficients on the known n=1,2 codes and on a non-code.
2. Translate real-rootedness (A-I3) / Hankel inequalities into spectral-moment
   inequalities; test on all accessible small codes; try to prove or find a counterexample.
3. Use the p_i<=2/3 / separation-slack bound and its equality cases; do they combine with
   proximity conditions to constrain maximum codes?
4. State the best theorem schema and the next finite computation.

## Lead X — Critical-edge census and exact slicing constraints

**Objects:** A1 (escape hypergraph, witness number), A-I1 (critical coordinate), B4
(block-compatibility graph `X_n`, exact slicing), C9 (fibre-profile polytope), B
collision 3 (long-range close collision in max fibres).
**Immediate facts:** every maximum code has, for every coordinate i, a pair whose escape
set is exactly `{i}` (A-I1); for the explicit n=2 10-code the critical-edge counts are
`(16,16)`; max fibres in the one-coordinate slicing must include a long-range close
collision (`(C^{(j)}-C^{(k)}) cap D_{n-1} != empty`).
**Owner:** Inventor A. **Sceptic:** Inventor C. **Calculator:** census/enumeration.
**Round-2 questions:**
1. Is `q=(16,16)` universal among all maximum n=2 10-codes? (Exact enumeration or
   MILP; report counts; no prior-art.)
2. Can A-I1 plus the C9/B4 fibre constraints rule out profiles or force extra structure
   in maximum codes? State and test on n=2, then n=3.
3. Is there an exponential-rate quantity hidden in the critical-edge census or fibre
   overlap (e.g. a lower bound on total singleton-escape load)?
4. State the best theorem schema and next finite computation.

## Rules for Round 2 (same as plan)

No archive search, no web search, no prior-art claims, no final kill.  Own-lead work
is written to `round2/lead-U.md`, `round2/lead-P.md`, `round2/lead-X.md`; the cross
sceptic writes `round2/sceptic-U.md` (A), `sceptic-P.md` (B), `sceptic-X.md` (C).
Sceptic notes list concrete missing steps / counterexample attempts, not novelty verdicts.

# Round 4 — board decision, session 1

**Date:** 2026-12-18.  **Session:** invention-first blackboard, Rounds 0–4 complete.
**Chair:** lead.  **Seats:** Inventors A/B/C, calculator, librarian, examiner.

This session produced **real new mathematical statements** (small ones, plus one sharp
refutation), not a field audit.  It did **not** move the Θ(C7) corridor.  The
independent examiner accepted the main computations; the librarian found that several
pieces are prior or corollaries of prior results.  Nothing is promoted to a route.

## 1. What the checks settled

### Accepted (independent examiner; some also prior-art matched)

| statement | status |
|---|---|
| `U(C10)=1` for both explicit n=2 ten-point codes, via a nonuniform clique-edge umbrella; uniform value `10/theta^2 = 0.9085197228...`; uniform is not a maximizer of `L_C` | accepted; exact/numeric; independent |
| `U({(0,2)})=1/4`; hence `U(C)=1` is **not** automatic for every code | accepted; the U-sceptic's translation argument is **refuted** (`sceptic-U.md:41`: independent cyclic shifts do not preserve `U`; only simultaneous diagonal shifts/graph automorphisms do) |
| `U({0})=1`, `U({0,2,4})=1`, `U(A0^n)=1`; localization: any code containing a word in `K^n` for a clique K has U=1 | accepted; localization not found verbatim prior; follows from prior theta-body tensor multiplicativity |
| convexity of `W7`; PSD membership criterion; uniform vector maximizes total weight `sum a=7/theta` | accepted (uniform total-weight is a special case of prior vertex-transitive averaging) |
| proximity–Fourier identity `P_S(t)=(1/|S|) sum_k p_S(k) prod_i(7 1_{k_i=0}+(t-1)lambda_{k_i})` | accepted; exact; no normalization error |
| **A-I3 false:** `{(0,0),(2,2)}` has `P=(1+t^2)/2` (roots ±i); explicit max 33-code has `P=(216+392t+448t^2+33t^3)/1089`, discriminant `-33,636,700,352` | accepted; independent |
| n=2 threshold: for every code `C` in G2, `P_C` is real-rooted iff `P_C'(1)^2 >= 4/|C|`; sharp at size 9 | accepted; 5,777 random + full exhaustive counts |
| separation density: `p_i(C)<=2/3`, `W(C)<=2n/3`, `P_C'(1)>=n/3`; equality rigidity; strict slack for max codes | accepted |
| 980 labelled maximum n=2 10-codes; 20 translation orbits; Aut orbits 392/392/196; `q=(16,16)` for all 980 | accepted; independently re-enumerated (1,796,859 codes) |
| explicit 33-code has `q=(73,70,81)`; 33-code `P=(216+392t+448t^2+33t^3)/1089` | accepted (maximality uses prior `alpha_3=33`) |
| Lead-X profile/gluing counts: `S_3=4`, 210 profiles | accepted |
| all 1,016 archived 33-code orbits: 179 distinct P vectors, 420 distinct q vectors; min `q_i=69`, max 82; all `q_i>=33`; q=(73,70,81) occurs in 4 orbits | **new descendant check** (`orbit_check.py/json`) |

### Corrections and prior-art facts

- **`W7 = TH(C7^c)`, not `TH(C7)`** (normalization/complement convention).  The 5D
  umbrella and `a*=(1/theta)1` are prior; uniform total-weight maximality is the
  vertex-transitive special case of prior T-01; `7/theta` is the `C7^c` theta value.
  The premium `v_U`/decomposition and localization lemma were not found verbatim.
- **The 980/20/3-orbit census and the 33-code/1,016-orbit census are prior.**  The
  row/column phase profile `(1,1,2,1,2,1,2)` and B4/slicing (`X_1` on 29 states,
  box-gluing) are prior.  The explicit `q=(16,16)` and `q=(73,70,81)` vectors and the
  explicit proximity polynomials were **not found** in the archive.
- **A-I1 is weaker than prior work:** the archive has `q_i(C) >= alpha_n` for every
  exact maximum code (private-pair/Caro–Wei theorem), not merely `q_i>=1`.
  `q_i>=1` itself follows immediately from `alpha_n>alpha_{n-1}`.
- `P_C` is a coarse two-class version of Delsarte's inner distribution; the Fourier
  identity is Parseval/MacWilliams in a new normalization; `p_i<=2/3` is a
  Motzkin–Straus consequence.  They were not found in this exact form, but they are not
  new abstract mechanisms.
- `W7` “is not a polytope” is **unproved** by the given argument; only convexity and the
  SDP criterion were verified.  Drop the non-polytope assertion unless a proof is made.

## 2. What is genuinely new (archive not found)

- The normalized proximity polynomial `P_C(t)` and its exact diagonal Fourier display.
- The refutation of literal real-rootedness (A-I3), including the sharp maximum-code
  counterexample at n=3 and the n=2 threshold theorem.
- The separation-density inequality `p_i<=2/3` and its equality rigidity.
- The explicit critical-edge vectors `q=(16,16)` (all 980 codes at n=2) and
  `q=(73,70,81)` (one 33-code); the 1,016-orbit variability of P and q.
- The nonuniform umbrella premium `v_U(C)` and the localization observation, with
  `U({(0,2)})=1/4`.
- The tight-fibre / `w_j=0` equality case of box gluing (not found verbatim).

These are small structural/computational facts, not a route to `Theta(C7)<theta(C7)`.

## 3. Board decisions

- **Lead U (umbrella/Bessel) — retire as a θ-lead.**  `W7` is the prior theta body for
  `C7^c`; `U(C)=1` can be carried by a single clique-supported word, so the profile has
  no size implication (`U({(0,2)})=1/4` vs `U({0})=1`).  The exact small values and
  localization lemma stay in the record.  Re-open only with a localization-resistant or
  size-restricted profile, not this `U`.
- **Lead P (proximity–Fourier) — retire as a θ-route; keep the object.**  The exact
  transform, threshold theorem, separation density, and counterexamples are real
  contributions.  But `P_C` is coarser than Delsarte's inner distribution, and the
  owner's honest obstruction shows moment/real-rootedness inequalities alone do not
  bound `|C|`.  Keep `P_C` as a diagnostic/structural object; do not promote it.
- **Lead X (critical-edge census/slicing) — retire as a θ-route.**  `q=(16,16)` is a
  new corollary of a prior profile; `q_i=1` is weaker than the prior
  `q_i>=alpha_n`; no exponential-rate quantity emerged.  The 1,016-orbit P/q
  variability is a concrete structural fact and the best remaining leaf.
- **No lead is promoted to a proof attempt.**  This ends Session 1; the loop can be
  restarted from Round 0 with fresh clean-room inventors, or from the best surviving
  leaf below.

## 4. Best remaining leaves for the next loop

1. **Orbit variability:** the 1,016 33-code orbits have 179 proximity vectors and 420
   singleton-escape vectors.  Is there a structural invariant (beyond P and q) that
   separates them, and does any inequality on these invariants constrain all maximum
   codes at n=3/4?  (Finite; no all-n route claimed.)
2. **Localization-resistant umbrella profiles:** define `U_r(C)` (umbrella value
   restricted to weights whose product support covers at least r codewords) and test
   whether maximum codes have `U_r<1`.  This is the repaired Lead-U question; not
   started.
3. **Proximity polynomials as a dataset:** use the 179 P vectors to test candidate
   coefficient inequalities/identify all maximum 33-code proximity profiles.

None has a known connection to improving the θ ceiling; they are recorded as honest
next steps, not promises.  The session boundary is: we generated new objects and
refutations, checked them, and learned that none of the three first leads changes the
corridor.

## 5. Reproducibility files

- Round 0: `../round0/inventor-a.md`, `-b.md`, `-c.md`, `../ROUND0_CLEAN_ROOM.md`.
- Round 1: `../round1/collisions-*.md`, `calculator.md`.
- Round 2: `../round2/lead-U.md`, `lead-P.md`, `lead-X.md`, `calculator.md`,
  `sceptic-*.md`, `RESULTS.md`.
- Round 3: `../round3/examiner.md` (+ `examiner_checks.py`, `examiner_enum.py`),
  `librarian.md`.
- Round 4: this file, `orbit_check.py`, `orbit_check.json`.

# 00 — Step-back re-examination of the Θ(C₇) project (2026-12-18)

**Purpose.** W-01 ended in a logical kill of one relaxation (type-refined fractional
Haemers failed the exact uniform-C₅ calibration). This is not a failure of the whole
project: it falsified a candidate, not the weighted-pentagon field or Θ(C₇).  This note
fixes what the record actually says, what kind of wall the project is against, and what
a new pan-mathematics session must do differently.

## 1. What is actually established

- **Corridor (unchanged, both branches open):**
  `3.258840066218353 <= Theta(C7)` (Lean), independently audited `d=700` C23 lower
  `3.2588407547461085`, and `Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
  No proof of `Theta < vartheta` or `Theta = vartheta`.
- **Finite facts:** `alpha(C7)=3`, `alpha(C7^2)=10`, `alpha(C7^3)=33` exact;
  `alpha(C7^4) in [108,112]`, `alpha(C7^5) in [367,392]`; `theta` is cubic
  (`theta^3 + 7 theta^2 - 49 theta + 49 = 0`), so α_n < θ^n for every finite n and
  `Theta = theta` can never be attained at a finite n.
- **Two-face reduction (Zuiddam), the organising principle:**
  `Theta < theta` iff there is either (Face I) a new point `f` in the asymptotic
  spectrum with `f(C7) < theta`, or (Face II) an n-uniform level-≥2 SDP/analysis
  beating the LP rate.  `Theta = theta` needs a non-convex realizability condition:
  every fixed-level conic relaxation is θ-tight.
- **No-go map:** all known spectral points (Lovász/Schrijver theta, fractional
  Haemers/projective rank all characteristics, fractional clique cover, Vrana/Rényi
  theta-alpha, Li O/O_p, tracial/NPA levels) have value ≥θ on C7.  All fixed-level
  Lasserre/SOS/DNN, Delsarte type-LP, Q-ψ, scalar-profile, Fourier/bias, arithmetic,
  rank/partition-rank, topology and entropy-only candidates tried so far are θ-tight
  (or ≥3.2721) or finite-level only.  This is the project's real achievement: a thick,
  reliable obstruction map.
- **What remains alive** (after the 2026-12-17 reassessment, the discovery lab, and the
  2026-12-18 campaigns): the all-n C1/SP/G2 architecture (finite m₃ engine), the
  weighted-pentagon fixed-type route (open, W-01 killed only one relaxation), mixed
  Lovász–Motzkin (L_int) at proportional rank, a true sub-partition-rank tensor invariant
  (undefined), PSD sign-rank (optional swing), and the equality-side open questions.
  No named route has a proof.

## 2. Failure taxonomy — what kind of wall this is

The record repeats the same pattern in different vocabularies:

1. **Theta-tightness.** Every standard relaxation (convex, conic, spectral, entropy,
   arithmetic, quantum, topological) evaluates at `vartheta` on C7.  The optimisation
   bound is not the problem; the *object* is too weak.
2. **Finite-level illusion.** Finite-n extras below θ (VSC, Lasserre, mixed-LM finite d,
   weighted-pentagon finite m) shrink with n; without a product/multiplicativity theorem
   they say nothing about Θ.  The project has repeatedly paid for this lesson.
3. **No all-n amplification.** An inequality proved at one type/level can be true and
   useless for the capacity limit; C5 is the standing counterexample to naive rooting.
4. **Fixed-level conic ceilings.** `Theta=theta` is compatible with every fixed-level
   relaxation being tight.  Progress requires objects with unbounded degree, genuinely
   non-conic/non-tracial structure, or new constructions.
5. **The search is inward-facing.** Most recent campaigns refine an object the project
   itself defined.  Broad re-imports from other fields are rare (nine scouts in the
   discovery lab, mostly to confirm the same no-go map).  That is the gap this session
   targets.

**What "failed" means here.** The project has not failed; it has produced a negative
theorem of remarkable breadth and has no positive proof.  W-01 added one more precise
negative (fractional-Haemers is not a calibrated spectral candidate).  What failed is the
*repetition of local relaxations*, not the program.

## 3. What an outside field can actually supply

A field is useful only if it produces a **transfer object**, not an analogy.  We classify
the acceptable imports:

| type | object | what it must satisfy | why it could move Θ |
|---|---|---|---|
| T1 | new multiplicative upper-bound invariant (spectral point candidate) | monotone, strong-product multiplicative, `f(K_n)=n`; `f(C5)=sqrt(5)` calibration; gives `f(C7)<theta` | Face I |
| T2 | all-n inequality for a defined functional | uniform in n, not a fixed-level relaxation; a clear implication to Θ | Face II |
| T3 | new construction / algebraic family | explicit codes with a proven all-n rate, or a construction scheme reaching θ | equality branch |
| T4 | rigorous reduction/equivalence | map a missing lemma to an existing open problem, or prove two formulations equivalent | progress by conceptual simplification |
| T5 | sharp obstruction | a no-go theorem that rules out a whole class, with a clean proof | narrows search and prevents cycles |

For every import the sending field must state: **formal object**, **theorem schema with
quantifiers**, **the exact hypothesis it breaks in the record**, **the minimal falsifier**
and **a calibration test** (C5 never over-killed; G27 positive control; W32.3 window for a
multiplicative spectral point; ghost/null controls where relevant).

## 4. What prior multi-agent sessions did and missed

The prior Grand Blackboard (Waves 1–6) produced a large claim ledger and many finite
leaves, but no all-n theorem.  The discovery lab ran nine field scouts and a tournament:
it killed its own best fresh finite test (MH-1), sharpened five lanes, and again produced
no proof.  Lessons for this session:

- **Too much prose, too few forced collisions.** Fields spoke in parallel; fusion
  happened late.  The new architecture makes cross-field pairing a required layer, not
  an appendix.
- **Repetition of known dead families.** Every card needs an explicit "closest dead
  ancestor" and a new hidden assumption.
- **Analogy without a theorem schema.** "Field X has an entropy" is not an import;
  "define the X-functional, prove this inequality, derive this bound" is.
- **No feedback loop.** Red-team verdicts arrived after the fact.  Here they feed a
  revision queue back to the experts.
- **No inverse questions.** A powerful generator is: "What would Θ(C7)=theta imply about
  this field?  Which of its standard theorems would have to fail?"  and "What is the
  standard theorem in this field that the capacity literature has never translated?"

## 5. Design consequences for the new session

1. **Every field gets two different agents:** a *research gatherer* (source archaeology,
   outside references, prior-art query log) and a *field expert* (formal objects,
   theorem schemas, mechanism cards).  They are separated so that no expert can invent
   history and no gatherer can hide behind "interesting".
2. **Cross-pollination is a mandatory layer:** pair agents must combine two fields and
   state what neither can do alone.
3. **Adversarial layer with veto:** a red-team agent must name the closest dead ancestor
   and the hidden assumption; verdicts are KILLED / WEAKENED / SURVIVES /
   NEEDS_COMPUTATION.
4. **Integration layer:** clusters cards into a small portfolio and names the single
   missing lemma (or the fact that none is yet defined).
5. **A "neural network" message graph:** field dossiers → mechanism cards → fusion cards
   → red-team verdicts → integration readout → revision requests.  Layer 0 gatherers
   are sensors, Layer 1 experts are feature extractors, Layer 2 fusions are mixing,
   Layer 3 red-team is inhibition, Layer 4 integration is the readout.  The forward pass
   is explicit and logged; a backward pass sends verdicts back to the field experts.
6. **No claim inflation:** all outputs are tagged definition / conjecture / test /
   obstruction / numerical / proved; no finite-level number is quoted as a Θ bound.

## 6. The first-wave questions

- Which of the 24 mathematical fields has a concrete object that has never been mapped
  to capacity and does not collapse to θ?
- Which hidden assumption (convexity, conic, fixed level, abelian, symmetry-lossless,
  product structure, two-point sufficiency, marginal realizability, finite state) can a
  field break in a way that is *still sound*?
- Is there a field whose standard theorems would be *falsified* by Θ(C7)=theta (an
  inverse implication to exploit)?
- Can two fields be composed into a genuinely new object rather than a known relaxation?
- What single missing lemma, if proved, would change the frontier?

This file is the diagnosis.  The session itself is in `CHARTER.md`, `FIELD_MAP.md`,
`MESSAGE_SCHEMA.md`, `BRIEFS.md`, and `wave1/` (the actual agent outputs and synthesis).
